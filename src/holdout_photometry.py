"""Test the 1272/1252 blend on untouched visits with the archived pooled PSF."""

import argparse
import json
import signal
from hashlib import file_digest
from pathlib import Path

import numpy as np
from astropy.stats import mad_std
from scipy.spatial import cKDTree
from scipy.stats import chi2

from expanded_photometry import (SIZE, common_catalog, fit_block_models, locate_patch, measure,
                                 read_frame, sources, to_epoch)
from expanded_sample import stop, write_json
from holdout_sample import validate_selection
from pointing_diagnostics import load_photometry
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output, four_models, make_cutout


PAIR = np.array([1271, 1251])


def stable_controls(calibration, distances, blocks):
    residual = calibration['reduced_chi2']
    flux = calibration['flux']
    error = calibration['flux_err']*np.sqrt(np.maximum(residual, 1))
    valid = ((calibration['fit_flags'] == 0) & (calibration['dq_core'] == 0)
             & (residual < 40) & (flux > 10*error))
    controls = ((distances > 9) & (valid[blocks == 1].sum(axis=0) >= 6)
                & (valid[blocks == 2].sum(axis=0) >= 6))
    standard = np.ma.array(calibration['scaled_flux'], mask=~(valid & controls[None, :]))
    return controls, {b:np.ma.median(standard[blocks == b], axis=0).filled(np.nan) for b in (1,2)}


def quality(fit, flags):
    residual = fit['reduced_chi2']
    flux, error = fit['flux_fit'], fit['flux_err']
    finite = ((flags == 0) & (fit['flags'] == 0) & np.isfinite(residual) & np.isfinite(flux)
              & np.isfinite(error) & (flux > 0) & (error > 0))
    return finite & (residual < 15), finite & (residual < 40) & (flux > 10*error*np.sqrt(np.maximum(residual, 1)))


def constancy(flux, uncertainty, mask, blocks):
    summary = {}
    for b in (1, 2):
        use = (blocks == b) & mask
        n = int(use.sum())
        if n < 2:
            summary[str(b)] = {'usable':n}
            continue
        f, e = flux[use], uncertainty[use]
        mean = np.average(f, weights=1/e**2)
        z = (f-mean)/e
        stat = float(z@z)
        summary[str(b)] = {'usable':n, 'chi2':stat, 'df':n-1, 'p':float(chi2.sf(stat,n-1)),
                           'mean':float(mean), 'peak_z':float(np.max(np.abs(z))),
                           'peak_to_peak_fraction':float(np.ptp(f)/mean)}
    valued = [x for x in summary.values() if 'chi2' in x]
    if valued:
        df = sum(x['df'] for x in valued)
        stat = sum(x['chi2'] for x in valued)
        overall = {'usable':int(mask.sum()), 'chi2':stat, 'df':df,
                   'p':float(chi2.sf(stat,df)), 'both_blocks_tested':len(valued)==2}
    else:
        overall = {'usable':int(mask.sum()), 'both_blocks_tested':False}
    return {'overall':overall, 'blocks':summary}


def analyze(epochs, local, scales, controls, distances, archive, visits):
    blocks = np.array([row['block'] for row in visits])
    chi = np.array([fit['reduced_chi2'] for fit,_,_,_ in epochs])
    fq = [quality(fit,dq) for fit,dq,_,_ in epochs]
    use, photometric = (np.array(part) for part in zip(*fq, strict=True))
    flux = np.array([fit['flux_fit'] for fit,_,_,_ in epochs])/scales[:,None]
    error = np.array([fit['flux_err'] for fit,_,_,_ in epochs])/scales[:,None]*np.sqrt(np.maximum(chi,1))
    floors = {}
    for b in (1, 2):
        subset = blocks == b
        usable = photometric[subset][:,controls]
        eligible = usable.sum(axis=0) >= 3
        values = np.where(usable[:,eligible], flux[subset][:,controls][:,eligible], np.nan)
        if not values.size:
            raise ValueError(f'No repeated calibration stars in block {b}')
        measured = float(mad_std((values/np.nanmedian(values,axis=0)).ravel(),ignore_nan=True))
        old = archive['block_scatter_floors'][str(b)]
        floors[str(b)] = {'archived':old, 'holdout':measured, 'adopted':max(old,measured),
                          'controls':int(eligible.sum())}
    flo = np.array([floors[str(b)]['adopted'] for b in blocks])
    uncertainty = np.hypot(error, flux*flo[:,None])
    candidate = {}
    for i, index in enumerate(PAIR):
        local_flux = np.array([fit['flux'][i] for fit in local])
        candidate[str(index+1)] = constancy(flux[:,index],uncertainty[:,index],use[:,index],blocks)
        target = candidate[str(index+1)]
        target['local_flux_by_block'] = {str(b): [float(v) for v in local_flux[blocks==b]] for b in (1,2)}
    target_use = use[:,PAIR[0]]
    target_summary = candidate['1272']['overall']
    empirical = {'stars':0}
    if target_summary.get('both_blocks_tested'):
        target_flux = np.median(flux[target_use,PAIR[0]])
        medians = np.median(flux[target_use],axis=0)
        comparable = ((distances <= 9) & np.all(use[target_use],axis=0)
                      & (medians >= target_flux/3) & (medians <= target_flux*3))
        comparable[PAIR] = False
        reference = [constancy(flux[:,i],uncertainty[:,i],target_use,blocks)['overall']['chi2']
                     for i in np.flatnonzero(comparable)]
        # Identical visits and degrees of freedom for the target and comparison stars.
        higher = int(np.count_nonzero(np.asarray(reference) >= target_summary['chi2']))
        empirical = {'stars':len(reference), 'at_least_target':higher,
                     'empirical_tail':(1+higher)/(1+len(reference))}
    rows = []
    for j,(row,(fit,dq,_,_),stamp) in enumerate(zip(visits,epochs,local,strict=True)):
        for i,index in enumerate(PAIR):
            rows.append({'visit':row['visit'], 'utc':row['utc'], 'block':row['block'],
                         'source_id':int(index+1), 'usable':bool(use[j,index]),
                         'dq_core':int(dq[index]), 'fit_chi2':float(chi[j,index]),
                         'scaled_flux':float(flux[j,index]), 'effective_error':float(uncertainty[j,index]),
                         'local_flux':float(stamp['flux'][i]), 'local_core_chi2':float(stamp['pixel_chi2'][i]),
                         'relative_scale':float(scales[j])})
    return candidate, floors, empirical, rows


def run(data, previous, output, record):
    archived = json.loads((data/'lmc-sample/manifest.json').read_text())
    visits = json.loads((data/'lmc-holdout/manifest.json').read_text())
    validate_selection(visits, archived)
    for row in visits:
        with (data/row['path']).open('rb') as stream:
            digest = file_digest(stream,'sha256').hexdigest()
        if digest != row['sha256'] or row['detector'] != 'WFI09' or row['filter'] != 'F146':
            raise ValueError(f'Holdout manifest verification failed for {row["visit"]}')
        record('verify_unused_product', 'succeeded', visit=row['visit'], block=row['block'], sha256=digest)

    original, archive_report = load_photometry(previous, archived)
    combined = archived + visits
    ri, ref, origin, wcs, bounds = locate_patch(data, combined, record)
    if origin.tolist() != archive_report['patch_origin_xy']:
        raise ValueError('Holdout geometry would change the archived reference patch')
    image, _, _, mask, scatter = read_frame(data/archived[ri]['path'], bounds[ri])
    _, detections = sources(image,mask,scatter)
    detections += bounds[ri][:2]
    positions = detections[np.all((detections >= origin+22) & (detections < origin+SIZE-22),axis=1)]
    for j in range(len(archived)):
        offsets = archive_report['epoch_diagnostics'][j]['offset_xy']
        expected = to_epoch(ref,wcs[j],positions) + offsets
        np.testing.assert_allclose(expected,np.column_stack((original['detector_x'][j],original['detector_y'][j])),
                                   atol=1e-6,rtol=0)
    psfs, representatives = fit_block_models(data, archived, bounds[:len(archived)], wcs[:len(archived)],
                                             ref, positions, record)
    neighbors = common_catalog(detections, positions, representatives)
    distance = cKDTree(positions).query(positions,k=2)[0][:,1]
    controls, standard = stable_controls(original,distance,np.array([r['block'] for r in archived]))
    if int(controls.sum()) < 12:
        raise ValueError('Insufficient archived calibration stars')
    record('freeze_archived_calibration', 'succeeded', stars=int(controls.sum()),
           neighbors=len(neighbors), sources=len(positions))
    epochs, stamps, scales = [], [], []
    for j, row in enumerate(visits, len(archived)):
        b = row['block']
        record('joint_holdout_visit', 'started', visit=row['visit'], block=b)
        geometry = bounds[j]
        path = data/row['path']
        epoch = measure(path,row,geometry,wcs[j],ref,positions,neighbors,psfs[b])
        fit,dq,xy,diag = epoch
        cal = controls & quality(fit,dq)[1] & np.isfinite(standard[b])
        if cal.sum() < 12:
            raise ValueError(f'Only {int(cal.sum())} calibration stars for {row["visit"]}')
        scale = float(np.median(fit['flux_fit'][cal]/standard[b][cal]))
        if not np.isfinite(scale) or not scale > 0:
            raise ValueError(f'Invalid photometric scale for {row["visit"]}')
        frame = read_frame(path,geometry)
        xy -= geometry[:2]
        extra = to_epoch(ref,wcs[j],neighbors) + diag['offset_xy'] - geometry[:2]
        catalog = np.vstack((xy[PAIR],np.delete(xy,PAIR,axis=0)))
        stamps.append(make_cutout(frame,catalog,extra,psfs[b],None,scale,None,j,folds=True))
        scales.append(scale)
        epochs.append(epoch)
        record('joint_holdout_visit', 'succeeded', visit=row['visit'], block=b, calibration_stars=int(cal.sum()),
               scale=scale, **diag)
        print(f'{len(epochs)}/{len(visits)} unused visits jointly fitted',flush=True)
    candidates,floors,empirical,rows = analyze(epochs,stamps,np.asarray(scales),controls,distance,archive_report,visits)
    metrics = four_models(stamps,np.array([v['block'] for v in visits]),output,record)
    csv_output(output/'holdout_pair.csv', rows)
    results = {'visits':visits, 'archived_training_visits':len(archived), 'flux_constancy':candidates,
               'control_floors':floors, 'matched_blend_reference':empirical, 'pixel_scores':metrics}
    write_json(output/'holdout_results.json',results)
    record('holdout_candidate_test', 'succeeded', both_stars=candidates, matched_blends=empirical)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--previous',type=Path,default=Path('/previous'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','lmc_holdout_joint_photometry') as record:
        with resource_log(args.output/'fit_resources.csv',working_set_guard=True) as resource:
            run(args.data,args.previous,args.output,record)
        record('resource_monitor','succeeded',**resource)


if __name__ == '__main__':
    main()
