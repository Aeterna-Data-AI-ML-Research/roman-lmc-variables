"""Measure source 1272 and neighbor 1252 in verified Dataset Q cutouts."""
import json
from itertools import combinations
from pathlib import Path
import signal

from astropy.stats import sigma_clipped_stats
from astropy.nddata import NDData, StdDevUncertainty
from astropy.table import Table
import asdf
import numpy as np
from photutils.psf import EPSFBuilder, ImagePSF, extract_stars
from scipy.optimize import least_squares, minimize
from scipy.spatial import cKDTree

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_discovery_archive import BANDS, PAIR
from validate_source import csv_output


def smooth_local_psf(frame,coordinates):
    samples=[psf_samples(frame,center) for center in coordinates]
    samples=[sample for sample in samples if sample is not None]
    if len(samples)<5:
        raise ValueError('Too few clean stars for an independent smooth ePSF')
    y,x,value=np.concatenate(samples).T

    def profile(parameters, x, y):
        ax,ay,skew,beta,peak,halo=parameters
        r=(x/ax)**2+((y+skew*x)/ay)**2
        return peak*(1+r)**(-beta)+halo*np.exp(-(x*x+y*y)/16.)

    best=least_squares(lambda params: profile(params,x,y)-value,[1.2,1.2,0.,2.,.35,.003],
                      bounds=([.45,.45,-.5,1.05,.02,0.],[3.,3.,.5,6.,1.,.08]),
                      loss='soft_l1',f_scale=.004,max_nfev=150)
    if not best.success:
        raise ValueError('Smooth local ePSF optimizer did not converge')
    yy,xx=(np.indices((69,69))-34)/4
    sampled=profile(best.x,xx,yy)
    return ImagePSF(16*sampled/sampled.sum(),oversampling=4)


def reference_residuals(frame,xy,ids,psf):
    data,err,_,bad,_=frame
    checks=[]
    for j in ids[:16]:
        x,y=xy[j]
        ix,iy=np.rint([x,y]).astype(int)
        yy,xx=np.mgrid[iy-4:iy+5,ix-4:ix+5]
        keep=(((xx-x)**2+(yy-y)**2)<=12)&~bad[yy,xx]
        model=psf.evaluate(xx,yy,1.,x,y)
        design=np.column_stack((model[keep],np.ones(keep.sum())))/err[yy[keep],xx[keep],None]
        b=data[yy[keep],xx[keep]]/err[yy[keep],xx[keep]]
        checks.append(float(np.sum((b-design@np.linalg.lstsq(design,b,rcond=None)[0])**2)/max(1,len(b)-2)))
    return float(np.median(checks))


def fit_scene(frame, centers, model, radius=12):
    image, error, _, mask, _ = frame
    x0,y0 = centers[0]
    y,x = np.mgrid[round(y0)-radius:round(y0)+radius+1, round(x0)-radius:round(x0)+radius+1]
    valid = ~mask[y,x]
    core = (np.hypot(x-x0,y-y0)<=2.5) | (np.hypot(x-centers[1,0],y-centers[1,1])<=2.5)
    if valid.sum() < 70 or (~valid & core).sum() > 3:
        raise ValueError('too many flagged scene pixels')
    sky = np.column_stack([np.ones(valid.sum()),(x[valid]-x0)/radius,(y[valid]-y0)/radius])
    values, sig = image[y[valid],x[valid]], error[y[valid],x[valid]]

    def linear(offset):
        psfs = []
        for a,b in centers + offset:
            plane = np.maximum(model.evaluate(x,y,1.,a,b),0.)
            psfs.append(plane[valid]/max(1e-15,plane.sum()))
        matrix = np.column_stack((*psfs,sky))/sig[:,None]
        result, _, rank, _ = np.linalg.lstsq(matrix,values/sig,rcond=None)
        if rank != matrix.shape[1]:
            raise ValueError('singular scene fit')
        residual = values/sig-matrix@result
        return float(residual@residual),result,np.linalg.pinv(matrix.T@matrix)

    best = minimize(lambda shift: linear(shift)[0],[0.,0.],method='Powell',
                    bounds=[(-1.1,1.1)]*2,options={'xtol':.005,'maxiter':45})
    statistic, rate, covariance = linear(best.x)
    return (rate[:len(centers)],np.sqrt(np.diag(covariance)[:len(centers)]),statistic/(valid.sum()-len(rate)-2),
            best.x.tolist(),float(covariance[0,1]))


def measure_band(path, row, record, *, aperture_mode=False):
    if sha(path) != row['cutout_sha256']:
        raise ValueError('Dataset Q cutout checksum mismatch')
    with asdf.open(path) as item:
        image,err,dq = (np.array(item[k]) for k in ('data','err','dq'))
        positions = np.array(item['wcs'].invert(*np.asarray(row.get('scene_positions_deg',PAIR)).T)).T - row['bounds']
    bad = (dq!=0) | ~np.isfinite(image) | ~np.isfinite(err) | (err<=0)
    _, background, scatter = sigma_clipped_stats(image,mask=bad)
    frame = (np.where(bad,0.,image-background),err,dq,bad,float(scatter))
    detection, xy = sources(frame[0],bad,scatter)
    nearest,_ = cKDTree(xy).query(xy,k=2)
    nearby_flux = np.maximum(np.asarray(detection['flux'],dtype=float),0.)
    # Estimate the band-specific PSF on stars outside the target and neighbor scene.
    neighbors = cKDTree(xy).query_ball_point(xy,9)
    ratio = np.array([nearby_flux[ids].sum() for ids in neighbors])/np.maximum(nearby_flux,1e-10)-1
    eligible = (np.linalg.norm(xy-positions[0],axis=1)>16)&(nearest[:,1]>4)&(ratio<.25)
    ordered = np.flatnonzero(eligible)
    ordered = ordered[np.argsort(-nearby_flux[ordered])]
    samples = [(int(j),sample) for j in ordered[:180] if (sample := psf_samples(frame,xy[j])) is not None]
    model_name='native_median_epsf'
    if len(samples) >= 50:
        groups = [[j for j,_ in samples[i::2]] for i in range(2)]
        fit, alternate = [median_epsf([sample for _,sample in samples[i::2]],set(groups[i]),record,
                                      row['filter']+f'_q_local_{i}') for i in range(2)]
    else:
        model_name='iterative_local_epsf'
        trainers = []
        for j in ordered[:160]:
            x,y=np.rint(xy[j]).astype(int)
            if not (9<=x<image.shape[1]-9 and 9<=y<image.shape[0]-9):
                continue
            if bad[y-3:y+4,x-3:x+4].any() or frame[0][y-2:y+3,x-2:x+3].sum()<10*np.linalg.norm(err[y-2:y+3,x-2:x+3]):
                continue
            trainers.append(j)
        groups=[trainers[i::2] for i in range(2)]
        if min(map(len,groups))<5:
            raise ValueError(f'Only {len(trainers)} suitable isolated training stars in the retained Q patch')
        plane=NDData(frame[0],mask=bad,uncertainty=StdDevUncertainty(np.where(bad,1.,err)))
        models=[]
        for ids in groups:
            points=Table({'x':xy[ids,0],'y':xy[ids,1]})
            stamps=extract_stars(plane,points,size=15)
            try:
                models.append(EPSFBuilder(oversampling=4,maxiters=7,progress_bar=False)(stamps)[0])
            except (ValueError,TypeError):
                models.append(None)
        fit,alternate=models
    check_models = []
    if fit is not None and alternate is not None:
        check_models.append((reference_residuals(frame,xy,groups[1],fit),model_name,fit,alternate))
    try:
        smooth = [smooth_local_psf(frame,xy[group]) for group in groups]
        check_models.append((reference_residuals(frame,xy,groups[1],smooth[0]),'smooth_local_epsf',*smooth))
    except ValueError as error:
        record('q_smooth_psf_training','succeeded',filter=row['filter'],outcome=str(error))
    if not check_models:
        raise ValueError('Both local ePSF families failed their independent training requirements')
    validation_chi,model_name,fit,alternate = min(check_models,key=lambda row: row[0])
    # Account explicitly for additional catalog detections whose cores overlap the fitted scene.
    distinct = cKDTree(positions).query(xy)[0] > 1.6
    nuisance = np.flatnonzero(distinct & (np.linalg.norm(xy-positions[0],axis=1)<10))
    extra = nuisance[np.argsort(-nearby_flux[nuisance])][:5]
    centers = np.vstack((positions,xy[extra]))
    if aperture_mode:
        from roman_lmc_offline_colors import band_aperture
        return band_aperture(frame,centers,fit,alternate,xy,groups,row)
    rate,error,chi2,shift,cov = fit_scene(frame,centers,fit)
    alt,_,alt_chi,_,_ = fit_scene(frame,centers,alternate)
    factor = row['conversion_megajanskys']*row['pixelarea_steradians']*1e12
    if not np.isfinite(factor) or factor<=0:
        raise ValueError('missing Level 2 photometric calibration')
    systematic = abs(rate[0]-alt[0])
    sigma = float(np.hypot(error[0] * np.sqrt(max(1.,chi2)),systematic))
    flux = float(rate[0]*factor)
    calibration_fraction = row['conversion_uncertainty']/row['conversion_megajanskys']
    noise = float(np.hypot(sigma*factor,flux*calibration_fraction))
    detected = flux > 3*noise
    residual_status = 'usable' if chi2 <= 5 and max(abs(np.array(shift))) < 1.08 else 'high_residual'
    result = dict(status= 'measured' if detected and residual_status=='usable'
                  else 'nondetection' if residual_status=='usable' else 'fit_requires_review',
                  filter=row['filter'], product=row['product'], utc=row['utc'], cutout_sha256=row['cutout_sha256'],
                  native_rate_dn_s=float(rate[0]), native_formal_error_dn_s=float(error[0]),
                  flux_microjy=flux, error_microjy=noise, neighbor_flux_microjy=float(rate[1]*factor),
                  target_neighbor_covariance_dn2_s2=cov, local_psf_training_stars=sum(map(len,groups)),
                  psf_method=model_name,
                  ab_mag=float(23.9-2.5*np.log10(flux)) if detected else None,
                  ab_mag_error=float(2.5/np.log(10)*noise/flux) if detected else None,
                  upper_3sigma_microjy=max(0.,flux)+3*noise if not detected and residual_status=='usable' else None,
                  chi2=chi2, alternate_psf_chi2=alt_chi, astrometric_shift_px=shift,
                  additional_sources=len(extra), heldout_psf_median_chi2=validation_chi,
                  comparison_psf_scores={name:value for value,name,_,_ in check_models},
                  psf_split_difference_microjy=float(systematic*factor))
    return result


def run(output, record):
    manifest = output / 'q_1272_manifest.json'
    rows = json.loads(manifest.read_text())
    repeat_file=output/'q_1272_retry_manifest.json'
    alternatives=json.loads(repeat_file.read_text()) if repeat_file.is_file() else {}
    results = {}
    attempts={}
    for band in BANDS:
        row = rows[band]
        tried=[]
        choices=[('q-1272',row)]
        if band in alternatives:
            choices.append(('q-1272-retry',alternatives[band]))
        for source,entry in choices:
            if entry['status']!='verified':
                tried.append(dict(status=entry['status'],filter=band))
            else:
                try:
                    tried.append(measure_band(output/source/f'{band}.asdf',entry,record))
                except (ValueError,IndexError,TypeError) as error:
                    tried.append(dict(status='fit_unavailable',filter=band,error=str(error),product=entry['product']))
        attempts[band]=tried
        result=min(tried,key=lambda r:(r['status']!='measured',r.get('chi2',np.inf)))
        results[band]=result
        record('fit_q_1272_native_scene','succeeded',result=result)
    colors = {}
    for blue,red in combinations((band for band in BANDS if results[band]['status']=='measured'),2):
        a,b = results[blue],results[red]
        colors[blue+'-'+red] = dict(ab_color=a['ab_mag']-b['ab_mag'],
                                    error=float(np.hypot(a['ab_mag_error'],b['ab_mag_error'])),
                                    utc=[a['utc'],b['utc']])
    fields = sorted({key for row in results.values() for key in row})
    csv_output(output/'q_1272_photometry.csv',list(results.values()),fields=fields)
    write_json(output/'q_1272_sed.json',dict(manifest_sha256=sha(manifest),
                                           retry_manifest_sha256=sha(repeat_file) if alternatives else None,
                                           bands=results, attempts=attempts, colors=colors,
                                           classification='unclassified',
                                           uncertainty='ERR, fit residual inflation, alternate local PSF, and '
                                           'the delivered flux conversion uncertainty. Inter-band variability remains open.'))


if __name__=='__main__':
    signal.signal(signal.SIGTERM,stop)
    output=Path('/output')
    with progress_run(output/'progress.sqlite3','lmc_q_native_scene') as record:
        with resource_log(output/'q_sed_resources.csv',working_set_guard=True) as metrics:
            run(output,record)
        record('resource_monitor','succeeded',**metrics)
