"""Measure the usable isolated-star control inventory on existing detector patches."""
import csv
from datetime import datetime
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import roman_dense_photometry as dense
from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_repeated_transits import SHORT_PERIOD, permitted, search, sha
from roman_visit_precision import aperture, differential
from validate_source import csv_output


def timed_rows(rows):
    stamps = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in rows])
    return (stamps-stamps[0]+np.array([r['exposure_seconds'] for r in rows])/2)/86400


def measure_patch(pixels, rows, patch, limit, record):
    ref_frame, ref, bounds, _ = dense.load_patch(pixels/rows[3]['cutout'],patch)
    cat, xy = sources(ref_frame[0], ref_frame[3], ref_frame[4])
    flux = np.maximum(np.nan_to_num(np.asarray(cat['flux'])),0)
    tree = cKDTree(xy)
    sums = np.array([flux[idx].sum() for idx in tree.query_ball_point(xy,9.)])-flux
    inside = np.all((xy>=22)&(xy<np.array(ref_frame[0].shape[::-1])-22),axis=1)
    pool = np.flatnonzero(inside & (flux>0.) & (sums<=.05*flux))
    pool = pool[np.argsort(-flux[pool],kind='stable')]
    training, targets = pool[::5],pool[np.arange(len(pool))%5!=0]
    comp = np.flatnonzero(inside & (flux>0.) & (sums<=.65*flux) & ~np.isin(np.arange(len(xy)),pool))
    comp = comp[np.argsort(-flux[comp],kind='stable')][:150]
    if len(training)<5 or len(comp)<5:
        raise ValueError(f'{patch} has too few disjoint PSF and comparison stars')
    sky = np.asarray(ref(*(xy+bounds[:2]).T))
    samples, trained = [], set()
    for row in rows[:4]:
        frame,wcs,bounds,_ = dense.load_patch(pixels/row['cutout'],patch)
        predicted, found, _ = centers(frame,wcs,bounds,sky)
        for j in training:
            result = dense.psf_samples(frame,found[j]) if np.isfinite(predicted[j]).all() else None
            if result is not None:
                samples.append(result)
                trained.add(j)
    psf = dense.median_epsf(samples,trained,record,patch)
    raw = np.full((len(rows),len(xy),3),np.nan)
    for i,row in enumerate(rows):
        frame,wcs,bounds,_ = dense.load_patch(pixels/row['cutout'],patch)
        predicted,_,_ = centers(frame,wcs,bounds,sky)
        for j in np.r_[targets,comp]:
            if np.isfinite(predicted[j]).all():
                raw[i,j] = aperture(frame,predicted[j],psf,4.25)
        if i==3:
            r = raw[:4,targets]
            with np.errstate(invalid='ignore',divide='ignore'):
                formal = r[...,1]/r[...,0]
            good = np.isfinite(formal).sum(axis=0)>=3
            floors = np.full(len(targets),np.inf)
            floors[good] = np.nanmedian(formal[:,good],axis=0)
            qualified = targets[floors<=.007]
            record('qualify_isolated_control_stars','succeeded',patch=patch,isolated=len(pool),
                   disjoint_candidates=len(targets),qualified=len(qualified))
            targets = qualified
        if not len(targets) and i>=3:
            break
        if (i+1)%24==0 or i+1==len(rows):
            record('extract_unmodified_controls','succeeded',patch=patch,visits=i+1)
    t = timed_rows(rows)
    out = []
    if len(targets):
        values,errors,_ = differential(raw,comp,np.arange(4),False)
        for j in targets:
            keep = np.isfinite(values[:,j]) & np.isfinite(errors[:,j]) & (values[:,j]>0) & (errors[:,j]>0)
            keep[:4] = False
            if keep.sum() < 8:
                continue
            median = np.median(values[keep,j])
            result = search(t[keep],values[keep,j]/median,errors[keep,j]/median,period_range=SHORT_PERIOD)
            out.append(dict(patch=patch,star=int(j),ra=float(sky[0,j]),dec=float(sky[1,j]),
                            visits=int(sum(keep)),alert=permitted(result,limit),score=result['snr'],
                            viable_candidate=result['period'] is not None, can_span_three_events=False))
    summary = dict(detected=len(xy),isolated=len(pool),prescreen=len(pool)-len(training),
                   qualified=int(len(targets)),searched=len(out),alerts=sum(row['alert'] for row in out),
                   baseline_hours=float(np.ptp(t)*24),maximum_possible_events=1)
    return out,summary


def centers(frame,wcs,bounds,sky):
    from kepler_native_transits import registered_centers
    return registered_centers(frame,wcs,{'bounds':bounds[:2]},sky)


def run(archive,evidence,output,record):
    freeze = json.loads(Path('/freeze.json').read_text())
    if sha(Path(__file__).with_name('roman_repeated_transits.py')) != freeze['search_source_sha256']:
        raise ValueError('Frozen search file changed')
    base = archive/'roman-dense-lmc'
    fresh = Path('/dense')
    manifest = evidence/'roman-visit-precision/longer/acquisition/fresh_cutout_manifest.json'
    controls, summary = [], {}
    for directory, name, patches in [(base,base/'manifest.json',('development','holdout')),
                                     (fresh,manifest,('precision_fresh',))]:
        rows = json.loads(name.read_text())['visits']
        for row in rows:
            if sha(directory/row['cutout']) != row['cutout_sha256']:
                raise ValueError(f"Archive digest mismatch for {row['cutout']}")
        record('verify_control_archive', 'succeeded', manifest_sha256=sha(name), products=len(rows))
        if np.ptp(timed_rows(rows))>=SHORT_PERIOD[0]:
            raise ValueError('Detector-patch maximum event count would need recalculation')
        for patch in patches:
            group, info = measure_patch(directory,rows,patch,freeze['score_threshold'],record)
            controls.extend(group)
            summary[patch] = info
            record('score_detector_patch_controls','succeeded',patch=patch,**info)
    with (evidence/'roman-lmc-cadence/lmc_repeat_controls.csv').open() as source:
        legacy = list(csv.DictReader(source))
    controls.extend(dict(patch='wfi01_overlap',star=int(r['star']),ra=float(r['ra']),dec=float(r['dec']),
                         visits=int(r['visits']),alert=r['alert']=='True',score=float(r['snr']),
                         viable_candidate=bool(r['period']),can_span_three_events=None) for r in legacy)
    tree = cKDTree([(r['ra']*np.cos(np.deg2rad(r['dec'])),r['dec']) for r in controls])
    if tree.query_pairs(.35/3600):
        raise ValueError('Control patches overlap at the source-matching tolerance')
    summary['wfi01_overlap'] = dict(searched=len(legacy),alerts=sum(r['alert']=='True' for r in legacy),
                                   modeled_clock_has_three_events=True)
    result = dict(target_controls=300,searched=len(controls),raw_alerts=sum(r['alert'] for r in controls),
                  uninformative_short_clock=sum(r['can_span_three_events'] is False for r in controls),
                  patches=summary,survey_alert_rate_measured=False)
    csv_output(output/'unmodified_controls.csv',controls)
    write_json(output/'control_inventory.json',result)
    record('publish_unmodified_control_inventory','succeeded',**result)


if __name__ == '__main__':
    output = Path('/output')
    with progress_run(output/'progress.sqlite3','roman_control_inventory') as record:
        with resource_log(output/'resources.csv',working_set_guard=True) as metrics:
            run(Path('/archive'),Path('/evidence'),output,record)
        record('resource_monitor','succeeded',**metrics)
