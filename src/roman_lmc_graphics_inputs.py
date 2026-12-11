"""Verify the native Roman data and prepare the arrays used by the discovery figures."""
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import asdf
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np

from expanded_sample import write_json
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_secondary import centered
from roman_lmc_studentized_holdout import DISCOVERY_SHA
from roman_lmc_two_lead_periods import dataset, paired_fit, sincos, timestamps

ROOT = Path('/archive')
WORK = Path('/night')
EVIDENCE = ROOT/'roman-lmc-discovery'
LEADS = ROOT/'roman-lmc-phase/20261211T054459Z'
HOLDOUT = ROOT/'roman-lmc-holdout/20261211T044638Z'
BASELINE = ROOT/'roman-lmc-two-leads/20261211T065959Z'
AUDIT = ROOT/'roman-lmc-two-leads/20261211T072713Z'
RELEASE = Path('/release-pixels')
LEAD_PIXELS = Path('/lead-pixels')
CADENCE = Path('/science/roman-lmc-cadence')
DISCOVERY = Path('/science/lmc-sample/r0101802001001001001_0001_wfi09_f146_cal.asdf')
VISIT_01 = '0101802001001001001'
BANDS = ('F062','F087','F106','F129','F146','F158','F184','F213')
SOURCES = (184508,212287,1272)


def manifest_checks(lines):
    return {name:checksum for checksum,name in (line.split('  ',1) for line in lines.splitlines() if line)}


class Checks:
    def __init__(self):
        self.digests = {}
        self.manifests = {}
        self.wcs_residual_px = {}

    def file(self,path,expected):
        if path not in self.digests:
            with path.open('rb') as stream:
                self.digests[path] = hashlib.file_digest(stream,'sha256').hexdigest()
        if self.digests[path]!=expected:
            raise ValueError(f'Checksum mismatch: {path}; expected {expected}; got {self.digests[path]}')
        return path

    def sealed(self,path):
        parent = path.parent
        if parent not in self.manifests:
            self.manifests[parent] = manifest_checks((parent/'SHA256SUMS').read_text())
        return self.file(path,self.manifests[parent][path.name])

    def json(self,path):
        return json.loads(self.sealed(path).read_text())

    def round_trip(self,label,wcs,origin,shape):
        ny,nx = shape
        x,y = np.meshgrid([1.,(nx-1)*.5,nx-2.],[1.,(ny-1)*.5,ny-2.])
        original = np.asarray([x.ravel(),y.ravel()])+np.asarray(origin)[:,None]
        result = inverse(wcs,world(wcs,*original))
        error = float(np.max(np.linalg.norm(result-original,axis=0)))
        if not np.isfinite(error) or error>1e-4:
            raise ValueError(f'WCS round-trip failed for {label}: {error:.9g} px')
        self.wcs_residual_px[label] = error


def world(wcs,x,y):
    if isinstance(wcs,WCS):
        return np.asarray(wcs.pixel_to_world_values(x,y))
    return np.asarray(wcs(x,y,with_bounding_box=False))


def inverse(wcs,sky):
    if isinstance(wcs,WCS):
        return np.asarray(wcs.world_to_pixel_values(*sky))
    # The serialized polynomial inverse is only an approximation. Refine it
    # against the original calibrated forward transform on every GWCS call.
    x,y = np.asarray(wcs.invert(*sky,with_bounding_box=False),dtype=float)

    def delta(right,left):
        ra,dec = right-left
        return (ra+180.)%360.-180.,dec

    for _ in range(2):
        current = world(wcs,x,y)
        er,ed = delta(sky,current)
        xr,xd = delta(world(wcs,x+.25,y),current)
        yr,yd = delta(world(wcs,x,y+.25),current)
        det = xr*yd-yr*xd
        if np.any(~np.isfinite(det)) or np.any(abs(det)<1e-16):
            raise ValueError('Calibrated forward WCS has a singular local Jacobian')
        x = x+.25*(er*yd-ed*yr)/det
        y = y+.25*(ed*xr-er*xd)/det
    return np.asarray([x,y])


def compass(wcs,sky):
    center = SkyCoord(*sky,unit='deg',frame='icrs')
    result = {}
    for label,angle in (('N',0.),('E',90.)):
        ends = center.directional_offset_by(np.array([angle,angle+180])*u.deg,.25*u.arcsec)
        points = inverse(wcs,np.array([ends.ra.deg,ends.dec.deg]))
        slope = (points[:,0]-points[:,1])/.5
        scale = float(np.linalg.norm(slope))
        if not np.isfinite(scale) or scale<=0:
            raise ValueError('Invalid local WCS Jacobian')
        result[label] = (slope/scale).tolist()
        result[f'{label}_px_per_arcsec'] = scale
    return result


def footprint(wcs):
    edge = np.linspace(0,4087,20)
    z,o = np.zeros_like(edge),np.full_like(edge,4087)
    x = np.r_[edge,o,edge[::-1],z,0]
    y = np.r_[z,edge,o,edge[::-1],0]
    result = world(wcs,x,y)
    if not np.isfinite(result).all():
        raise ValueError('Non-finite detector outline')
    return result.T.tolist()


@dataclass
class Pixels:
    image: np.ndarray
    error: np.ndarray
    dq: np.ndarray
    wcs: object
    origin: np.ndarray

    def valid(self):
        return (self.dq==0)&np.isfinite(self.image)&np.isfinite(self.error)&(self.error>0)


def pixels(checks,path,checksum,origin,*,schema):
    checks.file(path,checksum)
    with asdf.open(path,lazy_load=True) as document:
        if schema=='roman':
            row = document['roman']
            wcs = row['meta']['wcs']
        else:
            row = document
            wcs = row[schema]
        data,error,dq = (np.asarray(row[key]) for key in ('data','err','dq'))
    if data.ndim!=2 or data.shape!=error.shape or data.shape!=dq.shape or dq.dtype.kind not in 'ui':
        raise ValueError(f'Inconsistent native SCI/ERR/DQ arrays in {path}')
    checks.round_trip(str(path),wcs,origin,data.shape)
    return Pixels(data,error,dq,wcs,np.asarray(origin))


def reference_grid(stamp,sky,side=33):
    native = inverse(stamp.wcs,np.asarray(sky))
    center = np.rint(native).astype(int)
    y,x = np.mgrid[:side,:side]-side//2
    corner = center-side//2
    grid = world(stamp.wcs,x+center[0],y+center[1])
    return grid,native-corner,corner


def north_grid(checks,sky,source):
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ['RA---TAN','DEC--TAN']
    wcs.wcs.radesys = 'ICRS'
    wcs.wcs.crval = sky
    wcs.wcs.crpix = [17,17]
    wcs.wcs.cdelt = [-.11/3600,.11/3600]
    checks.round_trip(f'{source} north-up grid',wcs,[0,0],(33,33))
    y,x = np.mgrid[:33,:33]
    return world(wcs,x,y)


def sample(stamp,grid,shift,*,nearest):
    coordinates = inverse(stamp.wcs,grid)-stamp.origin[:,None,None]+np.asarray(shift)[:,None,None]
    if not np.isfinite(coordinates).all():
        raise ValueError('Non-finite coordinate in registration')
    x,y = coordinates
    ny,nx = stamp.image.shape
    valid = stamp.valid()
    if nearest:
        xx,yy = np.rint(coordinates).astype(int)
        inside = (xx>=0)&(xx<nx)&(yy>=0)&(yy<ny)
        xx,yy = xx.clip(0,nx-1),yy.clip(0,ny-1)
        good = inside&valid[yy,xx]
        return np.where(good,stamp.image[yy,xx],np.nan),np.where(good,stamp.error[yy,xx]**2,np.inf)

    # Use the WCS grid for display only. Every nonzero bilinear contributor must be clean.
    ix,iy = np.floor(coordinates).astype(int)
    fx,fy = x-ix,y-iy
    counts = np.zeros_like(x)
    variance = np.zeros_like(x)
    good = np.ones(x.shape,dtype=bool)
    for dx,dy,weights in ((0,0,(1-fx)*(1-fy)),(1,0,fx*(1-fy)),(0,1,(1-fx)*fy),(1,1,fx*fy)):
        xx,yy = ix+dx,iy+dy
        inside = (xx>=0)&(xx<nx)&(yy>=0)&(yy<ny)
        xx,yy = xx.clip(0,nx-1),yy.clip(0,ny-1)
        use = inside&valid[yy,xx]
        good &= use|(weights<1e-10)
        counts += weights*np.where(use,stamp.image[yy,xx],0.)
        variance += weights**2*np.where(use,stamp.error[yy,xx],0.)**2
    return np.where(good,counts,np.nan),np.where(good,variance,np.inf)


def subtract_sky(image,center):
    y,x = np.indices(image.shape)
    annulus = np.hypot(x-center[0],y-center[1])>11
    values = image[annulus&np.isfinite(image)]
    if len(values)<30:
        raise ValueError('Insufficient clean sky pixels for display registration')
    return image-np.median(values)


def stack_median(science,variance):
    weights = np.where(np.isfinite(science),1/variance,0.)
    order = np.argsort(np.where(weights>0,science,np.inf),axis=0)
    sorted_weights = np.take_along_axis(weights,order,axis=0)
    cumulative = sorted_weights.cumsum(axis=0)
    selected = (cumulative>=cumulative[-1]/2).argmax(axis=0)
    index = np.take_along_axis(order,selected[None],axis=0)
    image = np.take_along_axis(science,index,axis=0)[0]
    return np.where(cumulative[-1]>0,image,np.nan)


def stack_mean(science,variance):
    valid = np.isfinite(science)&np.isfinite(variance)&(variance>0)
    weights = np.divide(1.,variance,out=np.zeros_like(variance),where=valid)
    total = weights.sum(axis=0)
    numerator = (np.where(valid,science,0.)*weights).sum(axis=0)
    return (np.divide(numerator,total,out=np.full_like(total,np.nan),where=total>0),
            np.divide(1.,total,out=np.full_like(total,np.inf),where=total>0))


def read_release(checks):
    folder = ROOT/'roman-1272-release'
    package = folder/'roman-lmc-source-1272-v1.0.zip'
    manifest = (folder/'SHA256SUMS').read_bytes()
    with ZipFile(package) as zip_file:
        if zip_file.read('SHA256SUMS')!=manifest:
            raise ValueError('Packed and archived 1272 release manifests disagree')
    checks.manifests[RELEASE] = manifest_checks(manifest.decode())
    scene = checks.json(RELEASE/'scene_manifest.json')
    with checks.sealed(RELEASE/'light_curves.csv').open(newline='') as stream:
        rows = [r for r in csv.DictReader(stream) if r['source_id']=='1272' and r['model']=='components_3']
    if len(rows)!=45 or scene['detector']!='WFI09' or scene['filter']!='F146':
        raise ValueError('Unexpected 1272 release sample')
    meta = dict(sky=scene['target_icrs_deg'],components=[dict(label='1252',sky=scene['neighbor_icrs_deg'])])
    return scene,rows,meta


def phase_curves(checks,source,arrays):
    index = checks.json(BASELINE/f'{source}_scene_index.json')
    with np.load(checks.sealed(BASELINE/f'{source}_scenes.npz')) as archive:
        rates,shifts = (archive[key] for key in ('rates','offset'))
    events = index['events']
    time,late = timestamps(events)
    groups = np.array([r['origin']!='original' for r in events],dtype=int)
    fit_result = checks.json(BASELINE/'two_lead_results.json')[str(source)]
    if source==184508:
        periods = checks.json(BASELINE/'mode_diagnostics.json')[str(source)]['periods_hours']
    else:
        periods = [fit_result['aliases'][0]['period_hours']]
    frequencies = 1/np.asarray(periods)
    series,good = dataset(time,rates[:,1,:,0].T,groups,late)
    coeff,_,_ = paired_fit(series,frequencies)
    time_good,signal,error,cohort = series
    models = np.asarray([sincos(time_good,f)@c for f,c in zip(frequencies,coeff.reshape(-1,2),strict=True)])
    models = np.array([centered(model,cohort,error**-2) for model in models])
    for k,model in enumerate(models):
        arrays[f'{source}_fold_{k}'] = np.stack([(time_good/periods[k])%1,100*(signal*error-models.sum(axis=0)+model),100*error])
    usable = np.flatnonzero(good)
    visits = {events[j]['visit']:dict(group=int(groups[j]),score=float(models[:,i].sum()),shift=shifts[j].tolist())
              for i,j in enumerate(usable)}
    return dict(sky=index['components'][0]['sky'],components=index['components'][1:],
                periods_hours=periods,coefficients=coeff.reshape(-1,2).tolist(),
                usable_light_curve_visits=len(usable)),visits


def registration(stamp,grid,center,shift):
    native,native_variance = sample(stamp,grid,shift,nearest=True)
    aligned,variance = sample(stamp,grid,shift,nearest=False)
    return (subtract_sky(native,center),native_variance,subtract_sky(aligned,center),variance)


def build_stack(source,registered,visits,arrays,info):
    order = [name for name in visits if name in registered]
    groups = np.array([visits[name]['group'] for name in order])
    scores = np.array([visits[name]['score'] for name in order])
    deep,deep_variance,aligned,variance = np.moveaxis(np.array([registered[name] for name in order]),1,0)
    arrays[f'{source}_finder'] = stack_median(deep,deep_variance)
    # Build a balanced high/low contrast within each acquisition or observing block.
    contrasts,noise = [],[]
    extrema = []
    for group in np.unique(groups):
        same = np.flatnonzero(groups==group)
        ranking = same[np.argsort(scores[same])]
        size = len(ranking)//4
        if size<3:
            raise ValueError(f'Insufficient peak/trough visits for {source} group {group}')
        low,high = ranking[:size],ranking[-size:]
        hi,hi_var = stack_mean(aligned[high],variance[high])
        lo,lo_var = stack_mean(aligned[low],variance[low])
        contrasts.append(hi-lo)
        noise.append(hi_var+lo_var)
        extrema.append(dict(group=int(group),high=[order[k] for k in high],low=[order[k] for k in low]))
    difference,var = stack_mean(np.array(contrasts),np.array(noise))
    snr = difference/np.sqrt(var)
    if not np.isfinite(snr).any():
        raise ValueError(f'Blank high-minus-low map for {source}')
    arrays[f'{source}_difference'] = snr
    yy,xx = np.indices(snr.shape)

    def extrema_near(center):
        use = np.isfinite(snr)&(np.hypot(xx-center[0],yy-center[1])<=1.5)
        return float(np.max(snr[use])) if use.any() else None

    info.update(finder_visit_count=len(order),finder_visit_ids=order,difference_extrema=extrema,
                target_max_pixel_snr=extrema_near(info['finder_target_xy']),
                neighbor_max_pixel_snr={r['label']:extrema_near(r['finder_xy']) for r in info['components']})


def add_grid(info,wcs,side=51):
    grid,target,corner = reference_grid(Pixels(None,None,None,wcs,np.zeros(2)),info['sky'],side)
    info.update(finder_target_xy=target.tolist(),finder_origin_xy=corner.tolist(),
                finder_compass=compass(wcs,info['sky']),finder_side_px=side)
    for c in info['components']:
        c['finder_xy'] = (inverse(wcs,np.array(c['sky']))-corner).tolist()
        c['separation_arcsec'] = float(SkyCoord(*info['sky'],unit='deg').separation(SkyCoord(*c['sky'],unit='deg')).arcsec)
    return grid


def lead_stacks(checks,raw_wcs,arrays,record,metadata,freeze,m_rows):
    visits,grids,registered = {},{},{}
    for source in (184508,212287):
        curve,visits[source] = phase_curves(checks,source,arrays)
        metadata[source].update(curve)
        grids[source] = add_grid(metadata[source],raw_wcs)
        registered[source] = {}
    seal = checks.json(HOLDOUT/'holdout_acquisition.json')
    indices = {r['source']:k for k,r in enumerate(freeze['stars']) if r['source'] in metadata}
    for i,(row,receipt) in enumerate(zip(freeze['visits'],seal['results'],strict=True),1):
        visit = row['visit']
        if visit!=receipt['visit']:
            raise ValueError(f'Native receipt order mismatch at {visit}')
        sources = [s for s in metadata if visit in visits[s]]
        if not sources:
            continue
        path = checks.file(Path('/native')/f'{visit}.npz',receipt['sha256'])
        header = checks.file(Path('/discovery-work/repeat-audit/micro-headers')/f'{visit}.asdf',row['header_sha256'])
        with asdf.open(header,lazy_load=True) as item:
            wcs = item['roman']['meta']['wcs']
        with np.load(path) as data:
            science,error,dq,origins = (data[k][[indices[s] for s in sources]] for k in ('data','err','dq','origins'))
        for k,s in enumerate(sources):
            checks.round_trip(f'{path} source {s}',wcs,origins[k],science[k].shape)
            stamp = Pixels(science[k],error[k],dq[k],wcs,origins[k])
            registered[s][visit] = registration(stamp,grids[s],metadata[s]['finder_target_xy'],visits[s][visit]['shift'])
        if i%75==0:
            record('verified_original_native_stamps','succeeded',visits_seen=i)
    for product in m_rows:
        for row in product['results']:
            s,visit = row['source'],row['visit']
            if s not in metadata or visit not in visits[s]:
                continue
            if visit in registered[s]:
                raise ValueError(f'Overlapping Dataset M receipt for {s} {visit}')
            stamp = pixels(checks,LEAD_PIXELS/row['path'],row['sha256'],row['bounds'],schema='wcs')
            registered[s][visit] = registration(stamp,grids[s],metadata[s]['finder_target_xy'],visits[s][visit]['shift'])
    for s in metadata:
        if set(registered[s])!=set(visits[s]):
            raise ValueError(f'Missing native science stamp for phase curve of {s}')
        build_stack(s,registered[s],visits[s],arrays,metadata[s])
        record('verified_lead_finder_and_difference','succeeded',source=s,visits=len(visits[s]))


def stack_release(checks,scene,curve,metadata,arrays,record):
    index = {r['visit']:r for r in scene['visits']}
    ref = index[VISIT_01]
    reference = pixels(checks,RELEASE/ref['cutout'],ref['cutout_sha256'],[ref['x0'],ref['y0']],schema='source_wcs')
    grid = add_grid(metadata,reference.wcs)
    curve = sorted((r for r in curve if r['usable']=='True'),key=lambda r:float(r['mjd_start_utc']))
    blocks = np.array([int(r['block']) for r in curve])
    delta = np.array([float(r['flux']) for r in curve])
    errors = np.array([float(r['effective_error']) for r in curve])
    time = np.array([float(r['mjd_start_utc']) for r in curve])
    for block in np.unique(blocks):
        same = blocks==block
        level = np.median(delta[same])
        delta[same] = delta[same]/level-1
        errors[same] /= level
    arrays['1272_light_curve'] = np.stack([time,100*delta,100*errors,blocks])
    visits = {r['visit']:dict(group=int(block),score=float(value)) for r,block,value in zip(curve,blocks,delta,strict=True)}
    registered = {}
    for visit,row in index.items():
        stamp = pixels(checks,RELEASE/row['cutout'],row['cutout_sha256'],[row['x0'],row['y0']],schema='source_wcs')
        if visit in visits:
            registered[visit] = registration(stamp,grid,metadata['finder_target_xy'],[0.,0.])
    metadata.update(periods_hours=[],usable_light_curve_visits=len(curve),release_reference_visit=VISIT_01)
    build_stack(1272,registered,visits,arrays,metadata)
    record('verified_release_finder_and_difference','succeeded',source=1272,visits=len(visits))
    return ref


def bands_and_footprints(checks,metadata,arrays,record):
    # Every displayed band is matched to the aperture measurement's exact calibrated visit.
    lead_products = [*checks.json(LEADS/'lead_q_products.json'),*checks.json(LEADS/'lead_q_retries.json')]
    lead_paths = {(r['source'],r['product']):r for p in lead_products for r in p['results']}
    measurements = checks.json(LEADS/'lead_q_apertures.json')
    offline = EVIDENCE/'offline-refinement'
    selected = checks.json(offline/'colors_report.json')['bands']
    with checks.sealed(offline/'q1272_aperture_exposures.csv').open() as stream:
        aperture_rows = list(csv.DictReader(stream))
    receipts = {name:checks.json(EVIDENCE/filename) for name,filename in (
        ('q-1272','q_1272_manifest.json'),('q-1272-retry','q_1272_retry_manifest.json'))}
    outlines = {}
    for s,info in metadata.items():
        grid = north_grid(checks,info['sky'],s)
        info['bands'] = {}
        for band in BANDS:
            if s!=1272:
                measurement = next(r for r in measurements if r['filter']==band and r['source']==s)
                saved = lead_paths[(s,measurement['product'])]
                stamp = pixels(checks,LEAD_PIXELS/saved['path'],saved['sha256'],saved['bounds'],schema='wcs')
            else:
                band_rows = [r for r in aperture_rows if r['filter']==band]
                if 'product' in selected[band]:
                    chosen = next(r for r in band_rows if r['product']==selected[band]['product'])
                else:
                    # The nondetection is displayed with the most constraining documented upper limit.
                    chosen = min((r for r in band_rows if r['upper_3sigma_microjy']),key=lambda r:float(r['upper_3sigma_microjy']))
                measurement = {k:(float(chosen[k]) if chosen[k] else None)
                               for k in ('flux_microjy','error_microjy','ab_mag','ab_mag_error','upper_3sigma_microjy')}
                measurement.update({k:chosen[k] for k in ('filter','product','status','reason')})
                saved = receipts[chosen['dither']][band]
                if saved['product']!=chosen['product']:
                    raise ValueError(f'1272 aperture refers to a different Dataset Q receipt in {band}')
                stamp = pixels(checks,Path('/discovery-work')/chosen['dither']/f'{band}.asdf',
                               saved['cutout_sha256'],saved['bounds'],schema='wcs')
            image,_ = sample(stamp,grid,[0.,0.],nearest=False)
            if not np.isfinite(image).any():
                raise ValueError(f'No clean real Dataset Q pixels for {s} {band}')
            arrays[f'{s}_{band}'] = subtract_sky(image,[16,16])
            local = inverse(stamp.wcs,np.asarray(info['sky']))-stamp.origin
            xx,yy = np.rint(local).astype(int)
            yp,xp = np.mgrid[yy-2:yy+3,xx-2:xx+3]
            core = np.hypot(xp-local[0],yp-local[1])<=1.75
            flags = int(np.count_nonzero(stamp.dq[yp[core],xp[core]]))
            info['bands'][band] = dict(measurement,utc=saved['utc'],detector=saved['detector'],flagged_core_pixels=flags,
                                       native_target_xy=(local+stamp.origin).tolist(),
                                       native_compass=compass(stamp.wcs,info['sky']))
            if saved['product'] not in outlines:
                outlines[saved['product']] = dict(detector=saved['detector'],filter=band,sky=footprint(stamp.wcs))
        record('verified_dataset_q_bands','succeeded',source=s,bands=len(info['bands']))
    return outlines


def prepare(record):
    checks = Checks()
    for name in ('phase_transfer_results.json','field_control_summary.json','catalog_luminosity.json'):
        checks.sealed(AUDIT/name)
    raw = pixels(checks,DISCOVERY,DISCOVERY_SHA,[0,0],schema='roman')
    if raw.image.shape!=(4088,4088):
        raise ValueError('Full-frame discovery exposure is not a 4088 × 4088 science plane')
    with asdf.open(DISCOVERY,lazy_load=True) as item:
        meta = item['roman']['meta']
        if (str(meta['observation']['visit_id']),str(meta['instrument']['detector']),str(meta['instrument']['optical_element'])) != (VISIT_01,'WFI09','F146'):
            raise ValueError('Incorrect full-frame product identity')
        unit = str(meta.get('bunit_data','calibrated science units'))
    full_wcs = raw.wcs
    full = np.where(raw.valid(),raw.image,np.float32(np.nan))
    valid = full[::4,::4]
    levels = np.nanpercentile(valid,[20.,99.85]).tolist()
    if not levels[1]>levels[0]:
        raise ValueError('Full-frame science contrast is degenerate')
    save_npz(WORK/'full_frame.npz',image=full)
    del raw,full,valid
    record('verified_full_discovery_exposure','succeeded',visit=VISIT_01,pixels=4088**2)
    arrays = {}
    metadata = {s:dict(sky=checks.json(BASELINE/f'{s}_scene_index.json')['components'][0]['sky']) for s in (184508,212287)}
    scene,curves,metadata[1272] = read_release(checks)
    patch = stack_release(checks,scene,curves,metadata[1272],arrays,record)
    if patch['source_sha256']!=DISCOVERY_SHA:
        raise ValueError('The archived 1272 finder footprint refers to a different parent image')
    q_outlines = bands_and_footprints(checks,metadata,arrays,record)

    freeze = checks.json(HOLDOUT/'holdout_freeze.json')
    m_rows = checks.json(LEADS/'lead_m_products.json')
    early = next(r for p in m_rows if p['detector']=='WFI08' for r in p['results'] if r['source']==212287)
    wfi08 = pixels(checks,LEAD_PIXELS/early['path'],early['sha256'],early['bounds'],schema='wcs')
    lock = checks.json(EVIDENCE/'wfi01-cadence_extraction.json')
    manifest_path = checks.file(CADENCE/'manifest.json',lock['manifest_sha256'])
    verified = json.loads(manifest_path.read_text())['verified']
    cadence = next(r for r in verified if r['visit']==VISIT_01 and r['detector']=='WFI01')
    wfi01 = pixels(checks,CADENCE/cadence['product'],cadence['cutout_sha256'],cadence['bounds'],schema='wcs')
    sky_m = {detector:dict(sky=footprint(wcs),visit=visit) for detector,wcs,visit in (
        ('WFI08',wfi08.wcs,early['visit']),('WFI09',full_wcs,VISIT_01),('WFI01',wfi01.wcs,VISIT_01))}
    references = checks.json(AUDIT/'field_control_summary.json')
    rr_ids = set().union(*(references[label]['score_at_least_target_source_ids'] for label in (
        '184508_primary','184508_secondary','212287_primary')))
    if rr_ids!={198770,216152,221094,223189}:
        raise ValueError('RR Lyrae reference set changed in the sealed audit')
    followup = ROOT/'roman-lmc-followup/20261211T052729Z'
    with checks.sealed(followup/'alert_audit.csv').open() as stream:
        ids = {int(r['source']):r['known_catalog_id'] for r in csv.DictReader(stream) if int(r['source']) in rr_ids}
    rr = {row['source']:dict(sky=row['sky_deg'][0],ogle=ids[row['source']]) for row in freeze['stars'] if row['source'] in rr_ids}
    if len(rr)!=4 or not all(r['ogle'].startswith('OGLE-LMC-RRLYR-') for r in rr.values()):
        raise ValueError('Missing identifier or ICRS position for an RR Lyrae reference')
    record('verified_small_graphics_inputs','succeeded',dataset_q_footprints=len(q_outlines),rr_lyrae=len(rr))
    lead_stacks(checks,full_wcs,arrays,record,{s:metadata[s] for s in (184508,212287)},freeze,m_rows)
    for s,info in metadata.items():
        xy = inverse(full_wcs,np.asarray(info['sky']))
        info.update(discovery_pixel_xy=xy.tolist(),in_discovery_frame=bool(np.all((xy>=0)&(xy<4088))))
        if s==1272:
            info['discovery_patch_xywh'] = [patch['x0']-.5,patch['y0']-.5,64,64]
    sky_center = world(full_wcs,2043.5,2043.5).tolist()
    result = dict(telescope='Nancy Grace Roman Space Telescope',dataset_m=sky_m,dataset_q=q_outlines,
                  rr_lyrae=rr,sources=metadata,stretch_levels=levels,full_frame_unit=unit,
                  wfi09_compass=compass(full_wcs,sky_center),wfi09_center_icrs=sky_center,
                  wcs_checks=len(checks.wcs_residual_px),max_wcs_roundtrip_px=max(checks.wcs_residual_px.values()),
                  wcs_roundtrip_px=checks.wcs_residual_px,input_sha256={str(k):v for k,v in checks.digests.items()})
    save_npz(WORK/'figure_panels.npz',**arrays)
    write_json(WORK/'figure_inputs.json',result)
    write_json(WORK/'checkpoints.json',{name:hashlib.sha256((WORK/name).read_bytes()).hexdigest()
                                      for name in ('full_frame.npz','figure_panels.npz','figure_inputs.json')})
    record('graphics_inputs_sealed','succeeded',verified_inputs=len(checks.digests),
           wcs_checks=result['wcs_checks'],max_wcs_roundtrip_px=result['max_wcs_roundtrip_px'])
