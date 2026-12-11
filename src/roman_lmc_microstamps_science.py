"""Durably acquire Roman native stamps and run the predeclared periodicity test."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import asdf
import numpy as np
from photutils.centroids import centroid_quadratic
from photutils.psf import ImagePSF
import requests
from scipy.stats import f as fisher_f

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, normalize
from roman_lmc_confirmation_stats import good_flux,period_scan
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps import HALF,PRIMARY,load_frozen,source_key,transport_failure
from roman_lmc_microstamps import RemoteObject
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_offline_colors import corrected_aperture, profile
from roman_pilot import DownloadError, cloud_download
from roman_visit_precision import differential
from validate_source import csv_output


def selection(analysis,plan):
    jack = json.loads((analysis/'repeat-jackknife_report.json').read_text())
    keys = {(r['patch'],r['source']) for r in jack['results'] if r['robust'] and not r['correlated']}|{PRIMARY}
    selected = [r for r in plan['points'] if r['role']=='reference' or (r['patch'],r['source']) in keys]
    return selected,sha(analysis/'repeat-jackknife_report.json')


def acquisition_checkpoint(folder,row,points,digest):
    stamp = folder/f'{row["visit"]}.npz'
    mark = folder/f'{row["visit"]}.json'
    chosen = [r for r in points if source_key(r) in row['contained']]
    if not any(r['role']=='target' for r in chosen):
        return dict(visit=row['visit'],segment=row['segment'],status='no_covered_target')
    if stamp.is_file() and mark.is_file():
        checkpoint = json.loads(mark.read_text())
        if (checkpoint['freeze_sha256']!=digest or checkpoint['keys']!=[source_key(r) for r in chosen]
                or checkpoint['header_sha256']!=row['header_sha256'] or sha(stamp)!=checkpoint['stamp_sha256']):
            raise ValueError('Existing micro-stamp checkpoint does not match the frozen acquisition')
        return checkpoint
    header = folder.parent/'micro-headers'/f'{row["visit"]}.asdf'
    prefix = header.read_bytes()
    if sha(header)!=row['header_sha256']:
        raise ValueError('WCS header checkpoint checksum mismatch')
    centers = np.array([row['contained'][source_key(r)]['center'] for r in chosen])
    origins = np.rint(centers).astype(int)-HALF
    bounds = [(*xy,*(xy+2*HALF+1)) for xy in origins]
    url,cloud = cloud_download(row['product'])
    if cloud!=row['cloud']:
        raise ValueError('MAST resolved a different cloud object')
    with requests.Session() as session:
        remote = RemoteObject(session,url)
        remote.etag,remote.size = row['etag'],row['size']
        arrays = read_stamps(prefix,remote.read,remote.size,bounds)
    save_npz(stamp,**arrays,origins=origins,centers=centers)
    stamp_digest = sha(stamp,retries=5)
    with np.load(stamp) as out:
        if not all(np.array_equal(out[name],image,equal_nan=True) for name,image in arrays.items()):
            raise ValueError('Micro-stamp read-back does not match the decoded arrays')
    result = dict(visit=row['visit'],segment=row['segment'],utc=row['utc'],product=row['product'],etag=row['etag'],
                  status='verified',keys=[source_key(r) for r in chosen],stamp=stamp.name,stamp_sha256=stamp_digest,
                  header_sha256=row['header_sha256'],freeze_sha256=digest,network_bytes=remote.transferred,
                  retained_bytes=stamp.stat().st_size)
    write_json(mark,result)
    return result


def await_coverage(analysis, planned, digest):
    path = analysis/'repeat-micro-headers_report.json'
    cache = analysis/'micro-headers'/f'{planned["visit"]}.json'
    # The lanes are ordered identically. Acquisition can start on verified early
    # footprints while the header-only lane continues into the later segments.
    for _ in range(100):
        if cache.is_file():
            try:
                return json.loads(cache.read_text())
            except FileNotFoundError:
                pass
        if path.is_file():
            result = json.loads(path.read_text())
            if result['freeze_sha256']!=digest:
                raise ValueError('Footprint preflight belongs to a different period test')
            return next(r for r in result['headers'] if r['visit']==planned['visit'])
        time.sleep(3)
    return dict(planned,status='unavailable',error='No completed WCS header checkpoint')


def acquire(work,analysis,archive,record,*,all_segments=False,limit=None):
    plan,digest = load_frozen(analysis)
    points,jackknife = selection(analysis,plan)
    rows = [r for r in plan['holdout_visits'] if all_segments or r['segment']<2]
    rows.sort(key=lambda r:(r['segment']>=2,r['utc']))
    if limit is not None:
        rows = rows[:limit]
    folder = analysis/'micro-stamps'
    folder.mkdir(exist_ok=True)

    def process(planned):
        row = await_coverage(analysis,planned,digest)
        if row['status']!='verified':
            return dict(visit=row['visit'],segment=row['segment'],status='header_unavailable',error=row.get('error'))
        for delay in (0,2,4):
            if delay:
                time.sleep(delay)
            try:
                return acquisition_checkpoint(folder,row,points,digest)
            except (OSError,ValueError,DownloadError) as exc:
                reason = transport_failure(exc)
        return dict(visit=row['visit'],segment=row['segment'],status='unavailable',error=reason)

    def report(results):
        verified = [r for r in results if r['status']=='verified']
        return dict(freeze_sha256=digest,jackknife_sha256=jackknife,all_segments=all_segments,
                    points=points,requested=len(results),verified=len(verified),
                    coverage_counts=dict(Counter(r['status'] for r in results)),
                    network_bytes=sum(r['network_bytes'] for r in verified),
                    retained_bytes=sum(r['retained_bytes'] for r in verified),results=results)

    results = []
    priority_count = sum(r['segment']<2 for r in rows)
    pool = ThreadPoolExecutor(max_workers=10)
    try:
        for row in pool.map(process,rows):
            results.append(row)
            record('microstamp_readback','succeeded',result=row)
            if limit is None and len(results)==priority_count:
                write_json(analysis/'micro-priority-manifest.json',report(results))
                record('priority_acquisition_finished','succeeded',attempts=priority_count,
                       verified=sum(r['status']=='verified' for r in results))
    finally:
        pool.shutdown(wait=True,cancel_futures=True)
    result = report(results)
    if not result['verified']:
        raise ValueError(f'No verified micro-stamps in {len(results)} attempted visits')
    return result


def frame_for(npz,i):
    image,error,flags = (np.asarray(npz[k][i]) for k in ('data','err','dq'))
    mask = (flags!=0)|~np.isfinite(image)|~np.isfinite(error)|(error<=0)
    return np.where(mask,0.,image),error,flags,mask,0.


def reference_shift(frame, center):
    if not np.isfinite(center).all():
        return None
    x,y = map(int,np.rint(center))
    box = np.s_[y-5:y+6,x-5:x+6]
    image,bad = frame[0][box],frame[3][box]
    if image.shape!=(11,11) or bad[4:7,4:7].any():
        return None
    try:
        measured = centroid_quadratic(image,mask=bad,fit_boxsize=5)
    except (ValueError,RuntimeError):
        return None
    shift = measured+[x-5,y-5]-center
    return shift if np.isfinite(shift).all() and np.linalg.norm(shift)<2.5 else None


def reference_wings(frame, centers, model):
    """Calibrate reference stars from unflagged wings without changing target DQ rules."""
    x,y = np.rint(centers[0]).astype(int)
    yy,xx = np.mgrid[y-10:y+11,x-10:x+11]
    if np.min((xx.min(),yy.min()))<0 or max(xx.max(),yy.max())>=frame[0].shape[0]:
        return None
    dx,dy = xx-centers[0,0],yy-centers[0,1]
    good = (~frame[3][yy,xx]) & (np.hypot(dx,dy)<=9)
    for cx,cy in centers:
        good &= np.hypot(xx-cx,yy-cy)>1.75
    if np.count_nonzero(good)<90:
        return None
    columns = [profile(model,xx,yy,center) for center in centers]
    basis = np.stack((*columns,np.ones_like(dx),dx/10,dy/10),axis=-1)[good]
    err = np.asarray(frame[1][yy,xx][good],dtype=float)
    obs = frame[0][yy,xx][good]/err
    design = basis/err[:,None]
    if np.linalg.cond(design)>1e5:
        return None
    fit = np.linalg.lstsq(design,obs,rcond=None)[0]
    uncertainty = np.sqrt(np.linalg.pinv(design.T@design)[0,0])
    scatter = np.sqrt(np.sum((obs-design@fit)**2)/(len(obs)-len(fit)))
    error = uncertainty*max(1.,scatter)
    if fit[0]<=10*error:
        return None
    return (float(fit[0]),float(error),1.)


def measure_frame(npz, wcs, rows, by_key, models):
    locations = [by_key[key]['sky_deg'] for key in rows]
    lengths = np.cumsum([len(r) for r in locations])
    sky = np.concatenate(locations).T
    pixels = np.asarray(wcs.invert(*sky,with_bounding_box=False)).T
    scene = {key:pixels-npz['origins'][i]
             for i,(key,pixels) in enumerate(zip(rows,np.split(pixels,lengths[:-1]),strict=True))}
    frames = {key:frame_for(npz,i) for i,key in enumerate(rows)}
    discovered = defaultdict(list)
    for key in rows:
        item = by_key[key]
        if item['role']=='reference' and (shift:=reference_shift(frames[key],scene[key][0])) is not None:
            discovered[item['patch']].append(shift)
    offsets = {p:np.median(s,axis=0) for p,s in discovered.items() if len(s)>=3}
    output = {}
    for key in rows:
        p = by_key[key]['patch']
        if p not in offsets or not np.isfinite(scene[key]).all():
            continue
        centers = scene[key]+offsets[p]
        try:
            if by_key[key]['role']=='reference':
                wings = reference_wings(frames[key],centers,models[p][0])
                if wings is not None:
                    output[key] = wings
                continue
            a,b = [corrected_aperture(frames[key],centers,model,refit_center=False) for model in models[p]]
        except (ValueError,np.linalg.LinAlgError):
            continue
        error = np.hypot(a['formal']*a['core_inflation'],b['rate']-a['rate'])
        output[key] = [a['rate'],float(error),a['throughput']]
    return output


def segment_stats(time,values,errors,frequency):
    phi = (time-time[0])*frequency
    design = np.column_stack((np.ones(len(time)),np.sin(2*np.pi*phi),np.cos(2*np.pi*phi)))/errors[:,None]
    y = values/errors
    coefficients = np.linalg.lstsq(design,y,rcond=None)[0]
    error = np.sum((y-design@coefficients)**2)
    baseline = np.sum(((values-np.average(values,weights=errors**-2))/errors)**2)
    p = fisher_f.sf(max(0.,(baseline-error)/2)/(max(error,1e-15)/(len(time)-3)),2,len(time)-3)
    weights = errors**-2
    median = np.average(values,weights=weights)
    box_best = baseline
    for width in (.05,.10,.15,.20,.30):
        for center in np.arange(0,1,1/40):
            inside = abs((phi-center+.5)%1-.5)<width/2
            if min(inside.sum(),(~inside).sum())<3:
                continue
            hi = np.average(values[~inside],weights=weights[~inside]); lo = np.average(values[inside],weights=weights[inside])
            if lo>=hi:
                continue
            box_best = min(box_best,np.sum(((values-np.where(inside,lo,hi))/errors)**2))
    return dict(n=len(time),elapsed_hours=float(np.ptp(time)),cycles=float(np.ptp(phi)),
                phase_bins=len(np.unique(np.floor(phi%1*8))),p_at_joint_frequency=float(p),
                fractional_semiamplitude=float(np.linalg.norm(coefficients[1:])),
                relative_phase_rad=float(np.arctan2(coefficients[2],coefficients[1])),
                box_minus_sine_chi2=float(box_best-error),outer_weighted_mean=float(median))


def test_primary(plan,t,f,e,segments):
    frozen = plan['source_2986']
    usable = good_flux(f,e)&(segments<2)
    counts = Counter(int(s) for s in segments[usable])
    if any(counts[i]<frozen['per_segment_min_usable'] for i in (0,1)):
        return dict(status='insufficient_independent_segment_coverage',visits_by_segment=dict(counts))
    scan = period_scan(t,e,segments,usable,frozen['discovery_period_hours'],frozen['discovery_baseline_hours'])
    if scan is None:
        return dict(status='insufficient_frozen_lobe_sampling',visits_by_segment=dict(counts))
    peak,p = scan.evaluate(f)
    freq = scan.frequencies[peak[0]]
    report = {str(i):segment_stats(t[usable&(segments==i)],f[usable&(segments==i)],e[usable&(segments==i)],freq)
              for i in (0,1)}
    ok = all(r['cycles']>=frozen['per_segment_min_cycles'] and r['phase_bins']>=frozen['per_segment_min_phase_bins']
             and r['p_at_joint_frequency']<frozen['individual_optimized_frequency_p_ceiling'] for r in report.values())
    period = float(1/freq)
    alias = frozen['alias_guard_minutes'][0]<=60*period<=frozen['alias_guard_minutes'][1]
    status = 'period_repeat' if ok and float(p[0])<frozen['global_lobe_p_ceiling'] and not alias else 'no_period_confirmation'
    return dict(status=status,best_period_hours=period,lobe_corrected_p=float(p[0]),grid_points=len(scan.frequencies),
                segment_fits=report,alias=alias)


def reference_period_checks(lock,target,ids,by_key,positions,raw,times,segments,compare_secondary):
    key = target['target']; patch = by_key[key]['patch']; pos = positions[key]
    references = [k for k in ids if by_key[k]['patch']==patch and by_key[k]['role']=='reference']
    output = []
    for omitted in references:
        ensemble = [positions[k] for k in references if k!=omitted]
        omit_index = positions[omitted]
        flux,error = np.full((2,len(times),2),np.nan)
        for segment in np.unique(segments):
            select = segments==segment
            f,e,_ = differential(raw[select],ensemble,np.arange(select.sum()),True)
            flux[select],error[select] = f[:,[pos,omit_index]],e[:,[pos,omit_index]]
        normalize(flux,error,segments)
        target_check = compare_secondary(lock,target,times,flux[:,0],error[:,0],segments,compare_shapes=False)
        reference_check = compare_secondary(lock,dict(target,target=omitted),times,flux[:,1],error[:,1],segments,
                                           compare_shapes=False)
        output.append(dict(reference=omitted,target_p=target_check.get('fixed_frequency_p'),
                           target_status=target_check['status'],reference_p=reference_check.get('fixed_frequency_p'),
                           reference_status=reference_check['status']))
    return output


def fit(work,analysis,archive,record):
    plan,digest = load_frozen(analysis)
    manifest = max((json.loads((analysis/name).read_text())
                    for name in ('repeat-micro-acquire_report.json','micro-priority-manifest.json')
                    if (analysis/name).is_file()),key=lambda r:r['verified'])
    if manifest['freeze_sha256']!=digest:
        raise ValueError('Acquired stamps do not match the frozen test')
    points = manifest['points']
    by_key = {source_key(r):r for r in points}
    ids = list(by_key)
    positions = {k:i for i,k in enumerate(ids)}
    models = {}
    for p in {r['patch'] for r in points}:
        metadata = json.loads(archived(archive/f'{p}_extraction.json').read_text())
        checkpoint = work/f'{p}_pixels.npz'
        if sha(checkpoint)!=metadata['checkpoint_sha256']:
            raise ValueError('Photometry checkpoint has changed')
        with np.load(checkpoint) as v:
            models[p] = [ImagePSF(v[name],oversampling=4) for name in ('fitted','truth')]
    rows = sorted((r for r in manifest['results'] if r['status']=='verified'),key=lambda r:r['utc'])
    times = np.array([np.datetime64(r['utc'].replace('+00:00','')).astype('datetime64[us]').astype(float)/3.6e9 for r in rows])
    times -= times[0]
    segments = np.array([r['segment'] for r in rows],dtype=int)
    values = np.full((len(rows),len(ids),3),np.nan)
    for i,row in enumerate(rows):
        path = analysis/'micro-stamps'/row['stamp']
        header = analysis/'micro-headers'/f'{row["visit"]}.asdf'
        if sha(path)!=row['stamp_sha256'] or sha(header)!=row['header_sha256']:
            raise ValueError('Native stamp and WCS checksum verification failed')
        with asdf.open(header,lazy_load=True) as item, np.load(path) as arr:
            cropped = {name:arr[name] for name in ('data','err','dq','origins')}
            measured = measure_frame(cropped,item['roman']['meta']['wcs'],row['keys'],by_key,models)
        for key,obs in measured.items():
            values[i,positions[key]] = obs
        refs = Counter(by_key[key]['patch'] for key in measured if by_key[key]['role']=='reference')
        record('microstamp_photometry','succeeded',visit=row['visit'],measurements=len(measured),reference_measurements=dict(refs))
    flux,error = np.full((2,*values.shape[:2]),np.nan)
    reference_summary = []
    for patch in models:
        refs = [positions[k] for k,r in by_key.items() if r['patch']==patch and r['role']=='reference']
        stars = [positions[k] for k,r in by_key.items() if r['patch']==patch]
        for segment in np.unique(segments):
            i = segments==segment
            f,e,_ = differential(values[i],refs,np.arange(i.sum()),True)
            flux[np.ix_(i,stars)] = f[:,stars]
            error[np.ix_(i,stars)] = e[:,stars]
            residuals = []
            for index in refs:
                other = [k for k in refs if k!=index]
                if len(other)<5:
                    continue
                ff,ee,_ = differential(values[i],other,np.arange(i.sum()),True)
                usable = good_flux(ff[:,index],ee[:,index])
                if usable.sum()<8:
                    continue
                rel = ff[usable,index]/np.median(ff[usable,index])-1
                residuals.append(float(1.4826*np.median(abs(rel-np.median(rel)))))
            reference_summary.append(dict(patch=patch,segment=int(segment),coverage=int(i.sum()),
                                          validated_references=len(residuals),
                                          median_fractional_scatter=float(np.median(residuals)) if residuals else None))
    normalize(flux,error,segments)
    output = []
    for k,r in by_key.items():
        if r['role']!='target':
            continue
        j = positions[k]
        for i,row in enumerate(rows):
            f,e = flux[i,j],error[i,j]
            output.append(dict(patch=r['patch'],source=r['source'],visit=row['visit'],utc=row['utc'],segment=row['segment'],
                               fractional_flux=float(f),fractional_error=float(e),usable=bool(good_flux(f,e))))
    csv_output(analysis/'microstamp_lightcurves.csv',output)
    primary = positions[f'{PRIMARY[0]}-{PRIMARY[1]}']
    result = test_primary(plan,times,flux[:,primary],error[:,primary],segments)
    record('predeclared_period_result','succeeded',result=result)
    report = json.loads(archived(archive/'confirmation'/'independent_report.json').read_text())
    exploratory = []
    for prior in report['results']:
        label = f'{prior["patch"]}-{prior["source"]}'
        if label not in by_key or by_key[label]['role']!='target' or positions[label]==primary:
            continue
        j = positions[label]; f,e = flux[:,j],error[:,j]
        use = good_flux(f,e)&(segments<2)
        scan = period_scan(times,e,segments,use,prior['discovery_period_hours'],prior['discovery_baseline_hours'])
        outcome = dict(target=label,usable_visits=int(use.sum()),status='insufficient_lobe_sampling')
        if scan is not None:
            best,p = scan.evaluate(f)
            frequency = scan.frequencies[best[0]]
            outcome.update(status='exploratory_lobe_fit',period_hours=float(1/frequency),lobe_corrected_p=float(p[0]),
                           segment_fits={str(k):segment_stats(times[use&(segments==k)],f[use&(segments==k)],
                                                             e[use&(segments==k)],frequency)
                                         for k in np.unique(segments[scan.indices])})
        exploratory.append(outcome)
    secondary = []
    secondary_path = analysis/'micro-secondary-freeze.json'
    if secondary_path.is_file() and np.any(segments>=2):
        from roman_lmc_microstamps_secondary import compare_secondary
        lock = json.loads(secondary_path.read_text())
        if lock['primary_freeze_sha256']!=digest:
            raise ValueError('Secondary test belongs to a different predeclared acquisition')
        for target in lock['targets']:
            j = positions[target['target']]
            result_secondary = compare_secondary(lock,target,times,flux[:,j],error[:,j],segments)
            if result_secondary['status']=='coherent_repeat':
                result_secondary['reference_checks'] = reference_period_checks(lock,target,ids,by_key,positions,
                                                                                values,times,segments,compare_secondary)
            secondary.append(result_secondary)
            record('predeclared_secondary_holdout_result','succeeded',result=result_secondary)
    dense_noise = []
    for key,row in by_key.items():
        if row['role']!='target':
            continue
        j = positions[key]
        f,e = flux[:,j],error[:,j]
        use = good_flux(f,e)
        pairs = (np.diff(times[use])<=300/3600)&(np.diff(segments[use])==0)
        difference = np.diff(f[use])[pairs]
        dense_noise.append(dict(target=key,usable=int(use.sum()),close_pairs=len(difference),
                                fractional_ptp=float(1.4826*np.median(abs(difference-np.median(difference)))/np.sqrt(2))
                                if len(difference)>=3 else None,
                                median_fractional_formal=float(np.median(e[use])) if use.any() else None))
    return dict(freeze_sha256=digest,processed=len(rows),primary=result,exploratory=exploratory,secondary=secondary,
                reference_summary=reference_summary,dense_noise=dense_noise,
                reference_calibration='PSF-wing-only flux on masked pixels; target aperture and its DQ mask unchanged',
                target_visits={k:int(np.count_nonzero(good_flux(flux[:,positions[k]],error[:,positions[k]])))
                               for k,r in by_key.items() if r['role']=='target'})
