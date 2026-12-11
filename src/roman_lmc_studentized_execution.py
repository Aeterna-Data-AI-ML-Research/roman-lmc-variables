"""Acquire sealed Roman stamps and evaluate the locked light-curve search."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import time

import numpy as np
import requests
from scipy.stats import beta

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_discovery_pixels import SATURATION, save_npz
from roman_lmc_microstamps import RemoteObject, transport_failure
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_bright import MIN_VISITS
from roman_lmc_night_errors import error_arms, neighbor_pairs
from roman_lmc_night_transits import prepare, randomized_parameters, templates, tested_injections
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_studentized_holdout import (
    AUDIT, GIB, HALF, HEADERS, PREVIOUS, RESULTS, SIDE, STAMPS, WORK, code_hashes, model_arrays, project,
)
from roman_pilot import DownloadError, cloud_download
from validate_source import csv_output


def load_plan():
    path = archived(RESULTS/'holdout_freeze.json')
    lock = json.loads(path.read_text())
    geometry = archived(RESULTS/'holdout_geometry.npz')
    if lock['code_sha256'] != code_hashes() or lock['geometry_sha256'] != sha(geometry):
        raise ValueError('Frozen search code or geometry changed')
    with np.load(geometry) as pack:
        centers,t,b = (pack[k] for k in ('centers','time','segments'))
    return lock,sha(path),centers,t,b


def execution_seal(digest):
    return dict(freeze_sha256=digest,files={name:sha(Path(__file__).with_name(name)) for name in (
        'roman_lmc_studentized_execution.py','roman_lmc_microstamps.py',
        'roman_lmc_microstamps_transport.py','roman_lmc_microstamps_science.py',
    )})


def acquire(record):
    lock,digest,centers,_,_ = load_plan()
    seal = execution_seal(digest)
    seal_path = WORK/'holdout_acquisition_seal.json'
    if seal_path.is_file() and json.loads(seal_path.read_text()) != seal:
        raise ValueError('Acquisition implementation changed after the acquisition was sealed')
    write_json(seal_path,seal)
    STAMPS.mkdir(exist_ok=True)
    rows = lock['visits']
    remaining = sum(not (STAMPS/f'{r["visit"]}.json').is_file() for r in rows)
    additional = len(lock['stars'])*remaining*SIDE**2*3*4
    if shutil.disk_usage(WORK).free < additional+3*GIB:
        raise ValueError('Workspace free space does not meet the frozen acquisition budget')

    def obtain(entry):
        j,row = entry
        visit = row['visit']
        marker,path = STAMPS/f'{visit}.json',STAMPS/f'{visit}.npz'
        if marker.is_file():
            receipt = json.loads(marker.read_text())
            if receipt['freeze_sha256'] != digest or sha(path,retries=5) != receipt['sha256']:
                raise ValueError(f'{visit}: acquisition checkpoint verification failed')
            return receipt
        prefix = (HEADERS/f'{visit}.asdf').read_bytes()
        if sha(HEADERS/f'{visit}.asdf') != row['header_sha256']:
            raise ValueError(f'{visit}: metadata seal changed')
        origin = np.rint(centers[j]).astype(int)-HALF
        bounds = [(*p,*(p+SIDE)) for p in origin]
        for delay in (0,2,5,12):
            if delay:
                time.sleep(delay)
            try:
                url,cloud = cloud_download(row['product'])
                if cloud != row['cloud']:
                    raise ValueError('MAST resolved to a different cloud object')
                with requests.Session() as session:
                    remote = RemoteObject(session,url)
                    remote.etag,remote.size = row['etag'],row['size']
                    arrays = read_stamps(prefix,remote.read,remote.size,bounds,read_ahead=8*1024**2)
                if any(a.shape != (len(bounds),SIDE,SIDE) for a in arrays.values()):
                    raise ValueError('Decoded stamp dimensions differ from the plan')
                save_npz(path,**arrays,origins=origin)
                stamp_sha = sha(path,retries=5)
                with np.load(path) as saved:
                    if any(not np.array_equal(saved[k],a,equal_nan=True) for k,a in arrays.items()):
                        raise ValueError('Saved stamps changed on readback')
                receipt = dict(visit=visit,status='verified',freeze_sha256=digest,sha256=stamp_sha,
                               bytes=path.stat().st_size,network_bytes=remote.transferred)
                write_json(marker,receipt)
                return receipt
            except (OSError,ValueError,DownloadError,requests.RequestException) as exc:
                error = transport_failure(exc)
        return dict(visit=visit,status='unavailable',error=error)

    entries = list(enumerate(rows))
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(obtain,entries[:3]))
        sample = [r['network_bytes'] for r in results if r['status']=='verified']
        record('range_transfer_pilot','succeeded',verified=len(sample),sample_bytes=sample,
               estimated_network_bytes=int(np.median(sample)*len(rows)) if sample else None)
        if not sample:
            raise ValueError('No range-transfer pilot visits were available')
        for first in range(3,len(rows),24):
            if shutil.disk_usage(WORK).free<3*GIB:
                raise ValueError('Stopped acquisition with less than 3 GiB workspace headroom')
            results.extend(pool.map(obtain,entries[first:first+24]))
            good = [r for r in results if r['status']=='verified']
            record('cutout_acquisition_checkpoint','succeeded',attempted=len(results),verified=len(good),
                   network_bytes=sum(r['network_bytes'] for r in good))
        # Retry recovering isolated product service timeouts without repeating verified cutouts.
        missing = [j for j,r in enumerate(results) if r['status']!='verified']
        for j,receipt in zip(missing,pool.map(obtain,[entries[j] for j in missing]),strict=True):
            results[j] = receipt
    verified = [r for r in results if r['status']=='verified']
    report = dict(freeze_sha256=digest,visits=len(results),verified=len(verified),
                  network_bytes=sum(r['network_bytes'] for r in verified),
                  retained_bytes=sum(r['bytes'] for r in verified),results=results)
    write_json(WORK/'holdout_acquisition.json',report)
    if len(verified) != len(rows):
        record('incomplete_acquisition','failed',missing=[r for r in results if r['status']!='verified'])
        raise ValueError(f'Only {len(verified)}/{len(rows)} planned visits verified')
    return {k:v for k,v in report.items() if k!='results'}


def reference_offsets(row, refs, previous, coords):
    root = PREVIOUS/'repeat-audit'/'micro-stamps'
    source = root/previous['stamp']
    if sha(source)!=previous['stamp_sha256'] or row['header_sha256']!=previous['header_sha256']:
        raise ValueError(f'{row["visit"]}: existing registration stamps changed')
    keys = {key:i for i,key in enumerate(previous['keys'])}
    shifts = defaultdict(list)
    with np.load(source) as pack:
        arrays = {k:pack[k] for k in ('data','err','dq','origins')}
    for r,p in zip(refs,coords,strict=True):
        i = keys[f'{r["patch"]}-{r["source"]}']
        shift = reference_shift(frame_for(arrays,i),p-arrays['origins'][i])
        if shift is not None:
            shifts[r['patch']].append(shift)
    return {p:np.median(s,axis=0) for p,s in shifts.items() if len(s)>=3}


def extract_visit(row, stars, target_xy, refs, previous, receipt, models, sky, split):
    coords = project(HEADERS/f'{row["visit"]}.asdf',row,sky)
    offsets = reference_offsets(row,refs,previous,coords[:len(refs)])
    positions = np.split(coords[len(refs):],split)
    path = STAMPS/f'{row["visit"]}.npz'
    if sha(path)!=receipt['sha256']:
        raise ValueError(f'{row["visit"]}: acquired stamp checksum mismatch')
    rates = np.full((2,len(stars)),np.nan)
    saturated = np.zeros(len(stars),dtype=bool)
    with np.load(path) as pack:
        arrays = {k:pack[k] for k in ('data','err','dq','origins')}
    for i,(star,p,center) in enumerate(zip(stars,positions,target_xy,strict=True)):
        if not np.isfinite(p).all():
            continue
        if max(abs(p[0]-center))>.001:
            raise ValueError('Evaluated celestial center changed relative to the acquisition')
        patch = star['patch']
        xy = p-arrays['origins'][i]+offsets.get(patch,0.)
        x,y = np.rint(xy[0]).astype(int)
        yy,xx = np.mgrid[y-4:y+5,x-4:x+5]
        core = np.hypot(xx-xy[0,0],yy-xy[0,1])<=3
        saturated[i] = np.any(arrays['dq'][i,yy[core],xx[core]] & SATURATION)
        if saturated[i] or patch not in offsets:
            continue
        try:
            aperture = corrected_aperture(frame_for(arrays,i),xy,models[patch],refit_center=False)
        except (ValueError,np.linalg.LinAlgError,IndexError):
            continue
        rates[:,i] = aperture['rate'],aperture['formal']
    return rates,saturated


def extract(lock, digest, centers, t, b, receipts, record):
    checkpoint = WORK/'holdout_flux.npz'
    marker = WORK/'holdout_flux_seal.json'
    if marker.is_file():
        checkpoint_seal = json.loads(marker.read_text())
        if checkpoint_seal == dict(freeze_sha256=digest,sha256=sha(checkpoint,retries=5)):
            with np.load(checkpoint) as pack:
                return pack['rates'],pack['saturation']
        raise ValueError('Photometry checkpoint has a different seal')
    previous = json.loads(archived(AUDIT/'repeat-micro-acquire_report.json').read_text())
    refs = [r for r in previous['points'] if r['role']=='reference']
    originals = {r['visit']:r for r in previous['results'] if r['status']=='verified'}
    stars = lock['stars']
    points = [s['sky_deg'] for s in stars]
    sky = np.concatenate(([r['sky_deg'][0] for r in refs],np.concatenate(points)))
    split = np.cumsum([len(scene) for scene in points])[:-1]
    models = model_arrays()
    rates = np.full((len(t),2,len(stars)),np.nan)
    saturation = np.zeros(len(stars),dtype=int)
    for i,row in enumerate(lock['visits']):
        visit = row['visit']
        rates[i],flag = extract_visit(row,stars,centers[i],refs,originals[visit],receipts[visit],models,sky,split)
        saturation += flag
        if (i+1)%32 == 0 or i+1 == len(t):
            record('holdout_photometry_checkpoint','succeeded',visits=i+1,
                   valid_apertures=int(np.isfinite(rates[:i+1,0]).sum()))
    save_npz(checkpoint,rates=rates,saturation=saturation,time=t,segments=b)
    write_json(marker,dict(freeze_sha256=digest,sha256=sha(checkpoint,retries=5)))
    return rates,saturation


def score(lock,t,b,rates,saturation,record):
    cohort,results = [],[]
    for j,star in enumerate(lock['stars']):
        flux,err = rates[:,:,j].T
        good = good_flux(flux,err)
        groups = [g for g in np.unique(b[good]) if np.count_nonzero(good & (b==g))>=6]
        keep = good & np.isin(b,groups)
        row = dict(source=star['source'],patch=star['patch'],discovery_error=star['discovery_error'],
                   crowding=star['crowding'],sky_ra=star['sky_deg'][0][0],sky_dec=star['sky_deg'][0][1],
                   saturated_visits=int(saturation[j]),valid_visits=int(keep.sum()))
        if saturation[j]:
            status = 'saturation'
        elif keep.sum()<MIN_VISITS or neighbor_pairs(t[keep],b[keep]).sum()<25:
            status = 'insufficient_visits'
        elif len(results)>=lock['coverage']['test_stars']:
            status = 'unused_reserve'
        else:
            tt,bb,v = t[keep],b[keep],rates[keep,:,j].T
            component,periods = templates(tt)
            cube,truth = randomized_parameters(tt,star['source'])
            if not component.shape[1] or not cube.shape[1]:
                cohort.append(dict(row,status='insufficient_event_coverage'))
                continue
            error,rescale = error_arms(tt,bb,v,(1.,0.),cube)[2]
            signal,normalized,design = prepare(bb,v[0],error,component)
            hit, = tested_injections(signal,normalized,bb,design,component,periods,cube,truth,
                                     *lock['thresholds'],depths=(lock['depth'],),score_rescale=rescale)
            results.append(dict(row,**hit,median_per_visit_error=float(np.median(normalized))))
            status = 'searched'
            if len(results)%25 == 0:
                record('holdout_search_checkpoint','succeeded',stars=len(results))
        cohort.append(dict(row,status=status))
    csv_output(WORK/'holdout_cohort.csv',cohort)
    if not results:
        raise ValueError('No stars met the frozen measurement requirements')
    csv_output(WORK/'holdout_transit_trials.csv',results)
    n = len(results)
    totals = {k:sum(r[k] for r in results) for k in ('recovered','covered','trials','oracle_recovered','baseline_alert')}
    alerts = totals['baseline_alert']
    upper = float(beta.ppf(.95,alerts+1,n-alerts)) if alerts<n else 1.
    bootstrap = np.random.default_rng(1018).integers(0,n,size=(4000,n))
    rec = np.array([r['recovered'] for r in results])
    cover = np.array([r['covered'] for r in results])
    interval = np.quantile(rec[bootstrap].sum(axis=1)/cover[bootstrap].sum(axis=1),[.025,.975]).tolist()
    return dict(stars=n,target_stars=lock['coverage']['test_stars'],cohort_status=dict(Counter(r['status'] for r in cohort)),
                **totals,raw_alert_upper_95=upper,blind_covered=totals['recovered']/totals['covered'],
                blind_all=totals['recovered']/totals['trials'],star_bootstrap_covered_95=interval,
                median_exact_depth_error=float(np.median([r['median_exact_depth_error'] for r in results])),
                median_per_visit_error=float(np.median([r['median_per_visit_error'] for r in results])),
                sensitivity_gate=totals['recovered']/totals['covered']>=.8,
                alert_gate=n>=lock['coverage']['test_stars'] and upper<.01,
                thresholds=lock['thresholds'])


def analyze(record):
    lock,digest,centers,t,b = load_plan()
    seal = json.loads(archived(RESULTS/'holdout_acquisition_seal.json').read_text())
    if seal != execution_seal(digest):
        raise ValueError('Acquisition or photometry implementation differs from the sealed run')
    acquisition = json.loads(archived(RESULTS/'holdout_acquisition.json').read_text())
    if acquisition['freeze_sha256']!=digest or acquisition['verified']!=len(t):
        raise ValueError('Acquisition did not verify every planned visit')
    rates,saturation = extract(lock,digest,centers,t,b,{r['visit']:r for r in acquisition['results']},record)
    report = score(lock,t,b,rates,saturation,record)
    record('holdout_release_gates','succeeded',searched=report['stars'],recovered=report['recovered'],
           covered=report['covered'],alerts=report['baseline_alert'])
    return report
