"""Measure Dataset Q colors using a neighbor-subtracted native aperture."""
from itertools import combinations
import json

import numpy as np

from roman_lmc_discovery_archive import BANDS
from roman_lmc_discovery_sed import fit_scene, measure_band
from roman_visit_precision import aperture, aperture_geometry, aperture_weights
from validate_source import csv_output


def profile(model, xx, yy, center):
    image = np.maximum(model.evaluate(xx,yy,1.,*center),0.)
    return image/max(image.sum(),1e-15)


def core_floor(frame, xy, model, held_out):
    """Held-out reference difference between core aperture and wing-only PSF."""
    ratios = []
    for j in held_out[:30]:
        center = xy[j]
        operator = aperture_weights(frame,center,3.)
        if operator is None:
            continue
        region,xx,yy,_,weights,_ = operator
        im,err = frame[0][region],frame[1][region]
        dx,dy = xx-center[0],yy-center[1]
        psf = profile(model,xx,yy,center)
        wings = (~frame[3][region]) & (np.hypot(dx,dy)>1.7) & (np.hypot(dx,dy)<=6.)
        if wings.sum()<30:
            continue
        basis = np.stack((psf,np.ones_like(psf),dx/10,dy/10),axis=-1)[wings]
        scale = err[wings]
        design = basis/scale[:,None]
        fit = np.linalg.lstsq(design,im[wings]/scale,rcond=None)[0][0]
        value,noise,_ = aperture(frame,center,model,3.)
        if np.isfinite(value) and fit>0 and value>10*noise:
            expected = fit*np.sum(psf*weights)
            if expected>0:
                ratios.append(abs(value-expected)/max(value,expected))
    if len(ratios)<4:
        raise ValueError('Fewer than four held-out PSF-core calibrators')
    return float(np.quantile(ratios,.68)),len(ratios)


def corrected_aperture(frame, centers, model, *, refit_center=True):
    # Locate the scene once, then treat the centers as fixed for error propagation.
    if refit_center:
        _,_,chi2,shift,_ = fit_scene(frame,centers,model)
        centers = centers+shift
    else:
        shift = (0., 0.)
    operator = aperture_weights(frame,centers[0],3.,allow_masked_wings=True)
    if operator is None:
        geometry=aperture_geometry(frame[0].shape,centers[0],3.)
        if geometry is None:
            raise ValueError('Aperture falls outside the native stamp')
        area_flags=frame[3][geometry[0]]&(geometry[-1]>0)
        if area_flags.any():
            fraction=geometry[-1][area_flags].sum()/geometry[-1].sum()
            core=int(np.sum(geometry[3][area_flags]<=1.75))
            raise ValueError(f'Aperture DQ failed: {core} flagged core pixels, {fraction:.3f} weighted area lost')
        raise ValueError('Insufficient usable local sky pixels')
    region,xx,yy,_,weights,_ = operator
    image,err = frame[0][region],frame[1][region]
    dx,dy = xx-centers[0,0],yy-centers[0,1]
    mask = ~frame[3][region]
    profiles = [profile(model,xx,yy,p) for p in centers]
    basis = np.stack((*profiles,np.ones_like(dx),dx/10,dy/10),axis=-1)
    e = err[mask]
    design = basis[mask]/e[:,None]
    if np.linalg.matrix_rank(design)!=design.shape[1]:
        raise ValueError('Neighbor subtraction is singular')
    operator = np.linalg.pinv(design)/e
    coefficients = operator@image[mask]
    raw = weights[mask]@image[mask]
    neighbors = basis[...,1:len(centers)]
    coupling = weights[mask]@neighbors[mask]
    correction = coupling@coefficients[1:len(centers)]
    corrected_weights = weights[mask]-coupling@operator[1:len(centers)]
    throughput = np.sum(weights*profiles[0])
    if throughput<.3 or max(abs(np.array(shift)))>=1.08:
        raise ValueError('Aperture response or astrometric bound failed')
    residual = image[mask]-basis[mask]@coefficients
    if not refit_center:
        chi2 = np.sum((residual/e)**2)/max(1, len(e)-design.shape[1])
    inside = (np.hypot(dx,dy)<=3.)[mask]
    local = np.sqrt(np.mean((residual[inside]/e[inside])**2))
    formal = float(np.linalg.norm(corrected_weights*e)/throughput)
    return dict(rate=float((raw-correction)/throughput),formal=formal,
                contamination=float(correction/throughput),throughput=float(throughput),
                core_inflation=float(max(1.,local)),full_scene_chi2=float(chi2),shift=shift)


def band_aperture(frame,centers,fit,alternate,xy,groups,row):
    primary = corrected_aperture(frame,centers,fit)
    other = corrected_aperture(frame,centers,alternate)
    frac,n = core_floor(frame,xy,fit,groups[1])
    conversion = row['conversion_megajanskys']*row['pixelarea_steradians']*1e12
    calibration = row['conversion_uncertainty']/row['conversion_megajanskys']
    flux = primary['rate']*conversion
    # Core reference mismatches also scale the uncertainty in subtracted light.
    floor = frac*(abs(primary['rate'])+abs(primary['contamination']))*conversion
    split = abs(primary['rate']-other['rate'])*conversion
    noise = float(np.linalg.norm([primary['formal']*primary['core_inflation']*conversion,
                                   max(floor,split),flux*calibration]))
    detected = flux>3*noise
    return dict(filter=row['filter'],product=row['product'],utc=row['utc'],
                status='measured' if detected else 'nondetection',flux_microjy=float(flux),error_microjy=noise,
                upper_3sigma_microjy=None if detected else float(max(0.,flux)+3*noise),
                ab_mag=float(23.9-2.5*np.log10(flux)) if detected else None,
                ab_mag_error=float(2.5/np.log(10)*noise/flux) if detected else None,
                heldout_core_floor_fraction=frac,core_calibrators=n,core_floor_microjy=float(floor),
                psf_split_microjy=float(split),**primary)


def run(work,analysis,archive,record):
    baseline = json.loads((archive/'q_1272_sed.json').read_text())['bands']
    rows = []
    for sub, name in [('q-1272','q_1272_manifest.json'),('q-1272-retry','q_1272_retry_manifest.json')]:
        manifest = json.loads((archive/name).read_text())
        for band,entry in manifest.items():
            if entry['status']!='verified':
                continue
            try:
                row = measure_band(work/sub/f'{band}.asdf',entry,record,aperture_mode=True)
            except ValueError as exc:
                row = dict(filter=band,product=entry['product'],status='fit_requires_review',reason=str(exc))
            row['dither'] = sub
            rows.append(row)
            record('q_neighbor_subtracted_aperture','succeeded',result=row)
    bands = {}
    for band in BANDS:
        trials = [r for r in rows if r['filter']==band]
        detections = [r for r in trials if r['status']=='measured']
        if not detections:
            bands[band] = dict(status='no_qualified_detection',baseline_status=baseline[band]['status'])
            continue
        value = dict(detections[0],baseline_status=baseline[band]['status'])
        other = [r for r in trials if r is not detections[0] and 'flux_microjy' in r]
        value['dither_checks'] = []
        for row in other:
            significance = abs(value['flux_microjy']-row['flux_microjy'])/np.hypot(value['error_microjy'],row['error_microjy'])
            value['dither_checks'].append(dict(product=row['product'],discrepancy_sigma=float(significance)))
            if significance>3:
                value['status']='dither_disagreement'
        bands[band] = value
    colors = {}
    for left,right in combinations((b for b in BANDS if bands[b]['status']=='measured'),2):
        a,b = bands[left],bands[right]
        colors[left+'-'+right] = dict(color_ab=a['ab_mag']-b['ab_mag'],
                                      error=float(np.hypot(a['ab_mag_error'],b['ab_mag_error'])),utc=[a['utc'],b['utc']])
    csv_output(analysis/'q1272_aperture_exposures.csv',rows,fields=sorted({k for row in rows for k in row}))
    return dict(bands=bands,colors=colors,exposures=rows,
                method='neighbor_subtracted_weighted_3px',color_caveat='Individual exposures are not simultaneous.')
