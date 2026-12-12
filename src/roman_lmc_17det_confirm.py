"""Acquire and test sealed, independent Dataset M confirmation epochs."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
import requests

from expanded_sample import write_json
from real_photometry import sources
from roman_dense_cutouts import durable_asdf, sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_17det_acquire import batch, opened_product, require_budget
from roman_lmc_17det_core import core_quality, verify_visit_groups
from roman_lmc_17det_qualification import sky_vectors
from roman_lmc_17det_report import read_json
from roman_lmc_confirmation import dataset_clock
from roman_lmc_confirmation_stats import period_scan
from roman_lmc_followup_pixels import local_fit
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_secondary import centered
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_errors import segment_levels
from roman_lmc_night_transits import fractions
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_two_lead_audit import control_curve, field_summary, sign_tail
from roman_lmc_two_leads import pixel_scene

WORK, OUT, METADATA = Path('/night'), Path('/reported'), Path('/metadata')
ALL_SCAS = tuple(f'WFI{i:02}' for i in range(1,19))


def confirmation_lock():
    summary = read_json(OUT/'summary.json')
    if not summary['sweep_complete']:
        raise ValueError('Confirmation requires the complete 17-detector discovery sweep')
    lock_path = OUT/'confirmation_freeze.json'
    expected = dict(reversed(line.split('  ',1)) for line in (OUT/'RUN_SHA256SUMS').read_text().splitlines())
    if sha(lock_path) != expected[lock_path.name]:
        raise ValueError('The confirmation freeze changed before held-out pixel acquisition')
    lock = read_json(lock_path)
    groups = read_json(OUT/'visit_freeze.json')['visits']
    verify_visit_groups(groups)
    if any(groups[name]!=visits for name,visits in lock['visit_groups'].items()):
        raise ValueError('Confirmation visits disagree with the official sealed split')
    return lock, groups, sha(lock_path)


def staged_points(lock):
    """Select nearest quiet comparison stars and retain the disjoint PSF roles."""
    candidates, ids = {}, defaultdict(set)
    for row in lock['candidates']:
        key = f'{row["detector"]}-{row["source"]}'
        if key in candidates:
            raise ValueError(f'Duplicate confirmation source {key}')
        candidates[key] = row
        ids[row['detector']].add(row['source'])
    points = {}
    for sca, targets in sorted(ids.items()):
        source_dir = OUT/'detectors'/sca
        freeze = read_json(source_dir/'cohort_freeze.json')
        recipes = {row['source']:row for row in freeze['targets']}
        quiet = [row for row in read_json(source_dir/'results'/'candidate_dispositions.json')
                 if row['track']=='QUIET_OR_REJECTED' and not row['raw_alert']]
        sky = sky_vectors([row['sky_deg'] for row in quiet]) if quiet else np.empty((0,3))
        target_sky = sky_vectors([recipes[source]['sky_deg'][0] for source in sorted(targets)])
        distance = np.median(np.linalg.norm(sky[:,None,:]-target_sky[None,:,:],axis=2),axis=1)
        selected = [quiet[i]['source'] for i in np.argsort(distance,kind='stable')[:8]]
        if len(selected)<8:
            raise ValueError(f'{sca} has fewer than eight quiet local comparison stars')
        for ref in selected:
            points[f'{sca}-{ref}'] = dict(recipes[ref],role='reference',detector=sca)
        for source in sorted(targets):
            key = f'{sca}-{source}'
            points[key] = dict(recipes[source],role='candidate',detector=sca)
        for row in freeze['psf_stars']:
            points[f'{sca}-{row["source"]}'] = dict(row,role='psf',detector=sca)
    return points


def confirmation_exposure(stage, visit, sca, points):
    names = list(points)
    skies = np.array([points[name]['sky_deg'][0] for name in names])
    file = stage/f'{visit}_{sca}.asdf'
    receipt_path = stage/f'{visit}_{sca}.json'
    if receipt_path.is_file():
        receipt = read_json(receipt_path)
        if receipt['sha256'] is not None and sha(file) != receipt['sha256']:
            raise ValueError(f'Confirmation checkpoint failed for {visit} {sca}')
        return receipt
    with requests.Session() as session:
        remote,wcs,header,product = opened_product(session,visit,sca)
        xy = np.asarray(wcs.invert(*skies.T, with_bounding_box=False)).T
        if not np.isfinite(xy).all():
            raise ValueError(f'{visit} {sca}: nonfinite independent WCS')
        inside = ((xy>=26) & (xy<4062)).all(axis=1)
        selected = np.flatnonzero(inside)
        covered = [names[i] for i in selected]
        receipt = dict(product, geometric=covered, keys=[], sha256=None,
                       header_sha256=None, path=file.name, transferred=remote.transferred)
        if len(selected):
            origins = np.rint(xy[selected]).astype(int)-25
            data = read_stamps(header,remote.read,remote.size,[(*p,*(p+51)) for p in origins],read_ahead=1024**2)
            clean = np.array([core_quality(frame_for(data,j),xy[i]-origins[j])[0]
                              for j,i in enumerate(selected)])
            receipt['keys'] = [name for name,good in zip(covered,clean,strict=True) if good]
            if clean.any():
                tree = {k:v[clean] for k,v in data.items()}
                receipt['sha256'] = durable_asdf(file,dict(wcs=wcs,origins=origins[clean],**tree))
            receipt['transferred'] = remote.transferred
        import hashlib
        receipt['header_sha256'] = hashlib.sha256(header).hexdigest()
    write_json(receipt_path,receipt)
    return receipt


def confirm_acquire(record):
    lock,groups,digest = confirmation_lock()
    stage = WORK/'confirmation-staging'
    stage.mkdir(exist_ok=True)
    roster = staged_points(lock)
    write_json(stage/'roster.json',dict(freeze_sha256=digest,points=roster))
    if not roster:
        write_json(stage/'acquisition.json',dict(freeze_sha256=digest,products=[]))
        record('confirmation_coverage','succeeded',candidates=0,products=0)
        return
    detectors = sorted({row['detector'] for row in roster.values() if row['role']=='candidate'})
    schedule = [(v,sca) for v in groups['confirmation_late'] for sca in detectors]
    schedule.extend((v,sca) for v in groups['confirmation_early'] for sca in ALL_SCAS)
    receipts = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i in range(0,len(schedule),16):
            require_budget(stage,16*len(roster)*51**2*12)
            receipts.extend(batch(pool, lambda row: confirmation_exposure(stage,*row,roster),
                                  schedule[i:i+16]))
            if len(receipts)%128==0 or len(receipts)==len(schedule):
                record('confirmation_coverage','succeeded',headers=len(receipts),
                       staged_bytes=require_budget(stage))
    write_json(stage/'acquisition.json',dict(freeze_sha256=digest,products=receipts))


def recurring_scene(captures, catalog_neighbors):
    """Use repeat detections within 2.5 arcsec, in addition to the sealed Roman scene."""
    coordinates, detections = {}, defaultdict(list)
    for sca,key,visit,frame,xy,wcs,native_origin,sky in captures:
        if len(detections[key])>=6:
            continue
        _,background,scatter = sigma_clipped_stats(frame[0],mask=frame[3])
        _, local = sources(frame[0]-background,frame[3],scatter)
        world = np.asarray(wcs(*(local+native_origin).T)).T
        target = sky_vectors([sky[0]])[0]
        chord = np.linalg.norm(sky_vectors(world)-target,axis=1)
        within = np.degrees(2*np.arcsin(chord/2))*3600 <= 2.5
        detections[key].append(world[within])
        coordinates[key] = sky
    for key, epochs in detections.items():
        sky = coordinates[key].tolist()
        points = np.concatenate(epochs)
        nearby = np.linalg.norm(sky_vectors(points)[:,None,:]-sky_vectors(points)[None,:,:],axis=-1)
        distance = 2*np.sin(np.radians(.10/3600)/2)
        for j,position in enumerate(points):
            if ((nearby[j]<=distance).sum()<3
                    or np.min(np.linalg.norm(sky_vectors(sky)-sky_vectors([position])[0],axis=1))<=distance):
                continue
            sky.append(np.median(points[nearby[j]<=distance],axis=0).tolist())
        matching_radius = 2*np.sin(np.radians(.20/3600)/2)
        for point in catalog_neighbors.get(key,()):
            if np.min(np.linalg.norm(sky_vectors(sky)-sky_vectors([point])[0],axis=1))>matching_radius:
                sky.append(point)
        coordinates[key] = np.asarray(sky)
    return coordinates


def stamp_fit(stage, receipts, roster, clock, origin, record, catalog_neighbors):
    """Fit distinct training-star PSFs and replay independent target and neighbor scenes."""
    models, samples, stars, captures = {}, defaultdict(list), defaultdict(set), []
    for receipt in receipts:
        if not receipt['keys']:
            continue
        file = stage/receipt['path']
        if sha(file) != receipt['sha256']:
            raise ValueError(f'Held-out confirmation stamp changed: {receipt["path"]}')
        sca = file.stem.rsplit('_',1)[1]
        with asdf.open(file,lazy_load=True) as item:
            data = {key:np.asarray(item[key]) for key in ('data','err','dq')}
            origins = np.asarray(item['origins'])
            wcs = item['wcs']
            for i,key in enumerate(receipt['keys']):
                row = roster[key]
                sky = np.asarray(row['sky_deg'])
                xy = np.asarray(wcs.invert(*sky.T,with_bounding_box=False)).T-origins[i]
                if not np.isfinite(xy).all():
                    raise ValueError('Held-out WCS scene projection is nonfinite')
                frame = frame_for(data,i)
                if row['role']=='psf':
                    sample = psf_samples(frame,xy[0])
                    if sample is not None:
                        group = sca,row['group']
                        samples[group].append(sample)
                        stars[group].add(key)
                else:
                    captures.append((sca,key,receipt['visit'],frame,xy,wcs,origins[i],sky))
    for sca in sorted({row[0] for row in captures}):
        if all(len(samples[sca,g])>=25 and len(stars[sca,g])>=5 for g in (0,1)):
            models[sca] = tuple(median_epsf(samples[sca,g],stars[sca,g],record,
                                          f'{sca}_confirmation_{g}') for g in (0,1))
    scenes = recurring_scene([row for row in captures if roster[row[1]]['role']=='candidate' and row[0] in models],
                             catalog_neighbors)
    result = defaultdict(list)
    for sca,key,visit,frame,xy,wcs,native_origin,_ in captures:
        if sca not in models:
            continue
        fit, truth = models[sca]
        if key in scenes:
            xy = np.asarray(wcs.invert(*scenes[key].T,with_bounding_box=False)).T-native_origin
            if not np.isfinite(xy).all():
                raise ValueError('Nonfinite WCS for a recurring independent neighbor')
        scene = pixel_scene(frame,xy,fit,truth)
        recentered = local_fit(frame,xy,fit)
        if scene is None or recentered is None:
            continue
        shift = recentered[0]
        alternate = pixel_scene(frame,xy+shift,fit,truth)
        if alternate is None:
            continue
        aperture = corrected_aperture(frame,xy,fit,refit_center=False)
        coord = clock[visit]
        result[key].append(dict(t=(coord['epoch']-origin)/3600,visit=visit,sca=sca,epoch=coord['block'],
                                flux=aperture['rate'],err=aperture['formal'],offset=shift.tolist(),
                                wcs_target=float(scene[0][0,0]),centered_target=float(alternate[0][0,0]),
                                neighbor_rates=alternate[0][0,1:].tolist(),neighbor_response=alternate[1][1:].tolist()))
    return result,sorted(models)


def fixed_confirmation(candidate, rows, references, alpha, discovery_span):
    if len(rows)<16:
        return dict(status='insufficient_independent_photometry',visits=len(rows))
    rows = sorted(rows,key=lambda r:r['t'])
    if len({r['visit'] for r in rows}) != len(rows):
        raise ValueError('A target has duplicate independent measurements for one visit')
    t,y,e = (np.array([r[field] for r in rows]) for field in ('t','flux','err'))
    groups = np.array([r['sca']+str(r['epoch']) for r in rows])
    level = segment_levels(y,groups)
    if not np.isfinite(y).all() or not np.isfinite(e).all() or (level<=0).any() or (e<=0).any():
        raise ValueError('Invalid held-out relative flux or error')
    z = centered(y/level,groups,(level/e)**2)/(e/level)
    if candidate['track']=='TRANSIT_ECLIPSE_CANDIDATE':
        lock = candidate['confirmation']
        shape = -fractions(t,lock['period'],lock['epoch'],lock['duration_minutes']/60.)
        repeated = np.unique(np.floor((t[shape<-.5]-lock['epoch'])/lock['period']+.5))
        if len(repeated)<2 or np.sum(shape<-.5)<4:
            return dict(status='insufficient_held_out_event_samples',visits=len(rows))
        frequency = 1/lock['period']
        repeat = None
    else:
        lock = candidate['period_scan']
        frequency = lock['frequency']
        sin,cos = lock['coefficients']
        shape = sin*np.sin(2*np.pi*frequency*t)+cos*np.cos(2*np.pi*frequency*t)
        lobe = period_scan(t,e/level,groups,np.ones(len(t),dtype=bool),1/frequency,discovery_span)
        if lobe is None:
            return dict(status='insufficient_rayleigh_lobe_coverage',visits=len(rows))
        index,p = lobe.evaluate(y/level)
        repeat = dict(frequency=float(lobe.frequencies[index[0]]),p_value=float(p[0]))
    template = centered(shape,groups,(level/e)**2)/(e/level)
    length = np.linalg.norm(template)
    if length<=0:
        raise ValueError('Frozen independent template has zero support')
    contributions = template*z/length
    tests = [sign_tail(t,contributions,duration,seed=1018) for duration in (.5,1.,2.)]
    contrast = np.argsort(shape)
    low,high = contrast[:4],contrast[-4:]
    displacement = np.full((len(rows),2),np.nan)
    for i,row in enumerate(rows):
        reference = references[row['visit'],row['sca']]
        if len(reference)>=3:
            displacement[i] = row['offset']-np.median(reference,axis=0)
    difference,centroid_sigma = None,None
    if np.isfinite(displacement[np.r_[high,low]]).all():
        difference = displacement[high].mean(axis=0)-displacement[low].mean(axis=0)
        covariance = (np.cov(displacement[high].T)+np.cov(displacement[low].T))/4
        if np.linalg.matrix_rank(covariance)==2:
            centroid_sigma = float(np.sqrt(difference@np.linalg.solve(covariance,difference)))
    target = np.array([r['centered_target'] for r in rows])
    target_delta = abs(target[high].mean()-target[low].mean())
    responses = np.asarray([r['neighbor_response'] for r in rows])
    neighbors = np.asarray([r['neighbor_rates'] for r in rows])
    neighbor_delta = neighbors[high].mean(axis=0)-neighbors[low].mean(axis=0)
    if np.isfinite(neighbor_delta).all() and target_delta>0:
        leakage = float(np.abs(np.median(responses,axis=0)*neighbor_delta).sum()/target_delta)
    else:
        leakage = None
    coherent = all(row['p_one_sided']<=alpha for row in tests) and (repeat is None or repeat['p_value']<=alpha)
    supported = coherent and centroid_sigma is not None and centroid_sigma<3. and leakage is not None and leakage<.05
    return dict(visits=len(rows),frequency=frequency,period_hours=1/frequency,block_sign_tests=tests,
                rayleigh_repeat=repeat,centroid_offset_px=None if difference is None else difference.tolist(),
                centroid_offset_sigma=centroid_sigma,
                neighbor_leakage_fraction=leakage,wcs_amplitude=float(abs(np.mean([rows[i]['wcs_target'] for i in high])
                                                                      -np.mean([rows[i]['wcs_target'] for i in low]))),
                centered_amplitude=float(target_delta), status='pixel_confirmed' if supported else 'unconfirmed')


def discovery_controls(detector, frequency):
    pool, local = [], []
    clock = dataset_clock(METADATA)
    visits = read_json(OUT/'visit_freeze.json')['visits']['search']
    nblocks = int((clock[visits[-1]]['epoch']-clock[visits[0]]['epoch'])/1800)+2
    for folder in sorted((OUT/'detectors').iterdir()):
        rows = read_json(folder/'results'/'candidate_dispositions.json')
        quiet = {r['source'] for r in rows if r['track']=='QUIET_OR_REJECTED' and not r['raw_alert']}
        curves = defaultdict(list)
        with (folder/'results'/'unmodified_light_curves.csv').open() as stream:
            for row in csv.DictReader(stream):
                if int(row['source']) in quiet and row['flux']:
                    curves[row['source']].append(row)
        for values in curves.values():
            t,y,e = (np.array([float(r[k]) for r in values]) for k in ('elapsed_hours','flux','error'))
            slots = np.array([r['segment'] for r in values])
            level = segment_levels(y,slots)
            weights = (level/e)**2
            signal = centered(y/level,slots,weights)/(e/level)
            outcome = control_curve((t,signal,e/level,slots),frequency,nblocks)
            pool.append(outcome)
            if folder.name==detector:
                local.append(outcome)
    summary = {}
    for name,subset in (('detector',local),('pooled',pool)):
        if not subset:
            raise ValueError(f'No quiet controls for {name}')
        coef,z,contrib = map(np.asarray,zip(*subset,strict=True))
        signs = 1-2*np.random.default_rng(1018).integers(0,2,size=(4096,nblocks))
        draws = np.einsum('rb,sbj->rsj',signs,contrib,optimize=True)
        metrics = field_summary(coef,z,draws,(0.,0.))
        summary[name] = {k:v for k,v in metrics.items() if 'target' not in k}
    return summary


def confirm_analyze(record, catalog_neighbors=None):
    lock,groups,digest = confirmation_lock()
    stage = WORK/'confirmation-staging'
    acq = read_json(stage/'acquisition.json')
    roster = read_json(stage/'roster.json')
    if acq['freeze_sha256']!=digest or roster['freeze_sha256']!=digest:
        raise ValueError('Independent pixels were staged against another discovery freeze')
    clock = dataset_clock(METADATA)
    origin = clock[groups['search'][0]]['epoch']
    samples,models = stamp_fit(stage,acq['products'],roster['points'],clock,origin,record,catalog_neighbors or {})
    rows = []
    controls = {}
    for candidate in lock['candidates']:
        key = f'{candidate["detector"]}-{candidate["source"]}'
        span = (clock[groups['search'][-1]]['epoch']-origin)/3600
        references = defaultdict(list)
        for ref,point in roster['points'].items():
            if point['role']=='reference' and point['detector']==candidate['detector']:
                for row in samples[ref]:
                    references[row['visit'],row['sca']].append(row['offset'])
        result = fixed_confirmation(candidate,samples[key],references,lock['familywise_alpha'],span)
        frequency = (1/candidate['confirmation']['period'] if candidate['track']=='TRANSIT_ECLIPSE_CANDIDATE'
                     else candidate['period_scan']['frequency'])
        for label,check_frequency in (('field_controls',frequency),('pointing_control',60/23.42)):
            locator = candidate['detector'],check_frequency
            if locator not in controls:
                controls[locator] = discovery_controls(*locator)
            result[label] = controls[locator]
        if any(r['block_p_mean_coherent']<.01 or r['block_p_twofold_phase_resultant']<.01
               for r in result['field_controls'].values()):
            result['status'] = 'field_coherence_flag'
        rows.append(dict(detector=candidate['detector'],source=candidate['source'],track=candidate['track'],
                         sky_deg=candidate['sky_deg'],**result))
        record('independent_candidate_confirmation','succeeded',source=key,status_result=result['status'])
    write_json(OUT/'independent_confirmation.json',dict(freeze_sha256=digest,psf_detectors=models,results=rows))
