"""Diagnose and replay WFI01–03 from the sealed Dataset M archive."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import asdf
import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det import THRESHOLDS, verify_frozen_pipeline
from roman_lmc_17det_analyze import periodic_scan, route_candidate, score_star, solution_clock
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_scoring import templates, vet
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_night_errors import error_arms, neighbor_pairs, scaled_mad, segment_levels
from roman_lmc_night_transits import fractions, peak, prepare
from roman_visit_precision import aperture_weights
from validate_source import csv_output

ARCHIVE = Path('/archive')
OUTPUT = Path('/output')
LEDGER = Path('/night/progress.sqlite3')
DETECTORS = ('WFI01', 'WFI02', 'WFI03')


class SealedArchive:
    def __init__(self):
        lines = (ARCHIVE/'RUN_SHA256SUMS').read_text().splitlines()
        self.manifest = {name: checksum for checksum, name in (line.split('  ', 1) for line in lines)}

    def path(self, name):
        path = ARCHIVE/name
        if sha(path) != self.manifest[name]:
            raise ValueError(f'Archive checksum failed for {name}')
        return path

    def read(self, name):
        return json.loads(self.path(name).read_text())


def load_curves(archive, detector, visits, clock):
    prefix = f'detectors/{detector}'
    freeze = archive.read(f'{prefix}/cohort_freeze.json')
    baseline = archive.read(f'{prefix}/results/candidate_dispositions.json')
    if freeze['visits'] != visits or freeze['detector'] != detector:
        raise ValueError(f'{detector} has a different visit clock')
    ids = np.array([star['source'] for star in freeze['targets']])
    index = {source: i for i, source in enumerate(ids)}
    active = np.array([index[row['source']] for row in baseline])
    epochs = {visit: j for j, visit in enumerate(visits)}
    shape = (len(visits), len(ids))
    flux, err, response = (np.full(shape, np.nan) for _ in range(3))
    quality = np.full(shape, '', dtype='U14')
    with archive.path(f'{prefix}/results/unmodified_light_curves.csv').open() as stream:
        for row in csv.DictReader(stream):
            j, i = epochs[row['visit']], index[int(row['source'])]
            if quality[j,i] or int(row['segment']) != clock[1][j] or float(row['elapsed_hours']) != clock[0][j]:
                raise ValueError('Duplicate measurement or mismatched archived visit clock')
            quality[j,i] = row['quality_reason']
            if row['flux']:
                flux[j,i], err[j,i], response[j,i] = (float(row[k]) for k in ('flux','error','response'))
    if np.any(quality=='') or not np.array_equal(quality=='accepted', np.isfinite(flux)):
        raise ValueError(f'{detector} is missing archived measurements or rejection flags')
    return freeze, baseline, ids, active, flux, err, response, quality


def normalize(flux, segments):
    scaled = np.full_like(flux, np.nan)
    for i in range(flux.shape[1]):
        good = np.isfinite(flux[:,i])
        scaled[good,i] = flux[good,i]/segment_levels(flux[good,i], segments[good])
    return scaled


def ensemble(flux, quality, active, segments):
    """Measure an independent visit gain from unscored, unsaturated stars."""
    refs = np.setdiff1d(np.flatnonzero((quality=='accepted').sum(axis=0)>=250), active)
    refs = refs[~(quality[:,refs]=='saturation').any(axis=0)]
    relative = normalize(flux[:,refs], segments)
    support = np.isfinite(relative).sum(axis=1)
    use = support >= 3
    gain = np.ones(len(flux))
    gain[use] = np.nanmedian(relative[use], axis=1)
    if not np.isfinite(gain).all() or np.any(gain<=0):
        raise ValueError('Independent reserve gain must be positive and finite')
    return refs, gain, support


def curve_scatter(values, time, segments):
    mask = np.isfinite(values)
    adj = neighbor_pairs(time[mask], segments[mask])
    if adj.sum()<25:
        return None
    relative = values[mask]/segment_levels(values[mask], segments[mask])
    return float(scaled_mad(np.diff(relative)[adj])/np.sqrt(2))


def correlations(left, right):
    keep = np.isfinite(left) & np.isfinite(right)
    if keep.sum()<25 or np.std(left[keep])==0 or np.std(right[keep])==0:
        return None
    return float(np.corrcoef(left[keep],right[keep])[0,1])


def measure_aperture(frame, xy, radius):
    operator = aperture_weights(frame, xy, radius, allow_masked_wings=True)
    if operator is None:
        return np.nan, np.nan
    region, _, _, _, weights, _ = operator
    mask = weights!=0
    return float(weights[mask]@frame[0][region][mask]), float(np.linalg.norm(weights[mask]*frame[1][region][mask]))


def pixel_diagnostics(archive, detector, visits, freeze, ids, record):
    prefix = f'detectors/{detector}'
    sky = np.array([row['sky_deg'][0] for row in freeze['targets']])
    trajectory = np.empty((len(visits), len(ids), 2))
    kept = None
    for j, visit in enumerate(visits):
        with asdf.open(archive.path(f'{prefix}/headers/{visit}.asdf'), lazy_load=True) as f:
            meta = f['roman']['meta']
            identity = (str(meta['observation']['visit_id']), str(meta['instrument']['detector']),
                        str(meta['instrument']['optical_element']))
            if identity != (visit,detector,'F146'):
                raise ValueError(f'Header identity changed for {visit} {detector}')
            trajectory[j] = np.asarray(meta['wcs'].invert(*sky.T, with_bounding_box=False)).T
        with np.load(archive.path(f'{prefix}/results/retained/{visit}.npz')) as data:
            current = np.array([list(ids).index(source) for source in data['source']])
            if kept is None:
                kept = current
                shape = (len(visits),len(kept))
                shifts = np.full((*shape,2),np.nan)
                sky_level,core_fraction = (np.full(shape,np.nan) for _ in range(2))
                apertures = np.full((*shape,4,2),np.nan)
            if not np.array_equal(kept,current):
                raise ValueError('Retained stamp identities changed')
            origins = data['origins']
            frames = {key:data[key] for key in ('data','err','dq')}
            positions = trajectory[j,kept]-origins
            if not np.array_equal(np.rint(positions).astype(int),np.full_like(origins,16)):
                raise ValueError('Archived native stamp origin changed')
        for k, xy in enumerate(positions):
            frame = frame_for(frames,k)
            shift = reference_shift(frame,xy)
            yy,xx = np.indices(frame[0].shape)
            radius = np.hypot(xx-xy[0],yy-xy[1])
            background = (radius>=7) & (radius<=10) & ~frame[3]
            sky_level[j,k] = np.median(frame[0][background]) if np.any(background) else np.nan
            apertures[j,k,0] = measure_aperture(frame,xy,3.)
            apertures[j,k,1] = measure_aperture(frame,xy,5.)
            if shift is not None:
                shifts[j,k] = shift
                apertures[j,k,2] = measure_aperture(frame,xy+shift,3.)
                apertures[j,k,3] = measure_aperture(frame,xy+shift,5.)
                small, large = apertures[j,k,2:,0]
                if large>0 and small>0:
                    core_fraction[j,k] = small/large
        if (j+1)%146==0:
            record('retained_pixel_diagnostics','succeeded',detector=detector,verified_visits=j+1,stars=len(kept))
    if not np.isfinite(trajectory).all():
        raise ValueError('Nonfinite detector trajectories')
    return trajectory, kept, shifts, sky_level, core_fraction, apertures


def diagnostics(archive, detector, visits, clock, record):
    freeze, _, ids, active, flux, err, response, quality = load_curves(archive,detector,visits,clock)
    time, segments = clock
    refs, gain, support = ensemble(flux,quality,active,segments)
    trajectory, kept, shifts, sky_level, core_fraction, apertures = pixel_diagnostics(
        archive,detector,visits,freeze,ids,record)
    adjacent = neighbor_pairs(time,segments)
    difference = np.diff(normalize(flux,segments),axis=0)[adjacent]
    scaled_gain = np.diff(gain)[adjacent]
    peers = [correlations(difference[:,i],difference[:,j]) for a,i in enumerate(active) for j in active[:a]]
    rows = []
    for i in active:
        good = np.isfinite(flux[:,i])
        x, y = trajectory[:,i].T
        phase = 2*np.pi*np.column_stack((x,y,2*x,2*y))
        phase_basis = np.column_stack((np.sin(phase),np.cos(phase)))
        phase_r = [correlations(difference[:,i],dx) for dx in np.diff(phase_basis,axis=0)[adjacent].T]
        rows.append(dict(source=int(ids[i]),baseline_ptp=curve_scatter(flux[:,i],time,segments),
                         gain_ptp=curve_scatter(flux[:,i]/gain,time,segments),
                         formal=float(np.median(err[good,i]/segment_levels(flux[good,i],segments[good]))),
                         gain_r=correlations(difference[:,i],scaled_gain),
                         response_r=correlations(difference[:,i],np.diff(response[:,i])[adjacent]),
                         max_phase_r=max((abs(r) for r in phase_r if r is not None),default=None)))
    native = []
    for k,i in enumerate(kept):
        good = np.isfinite(flux[:,i]) & np.isfinite(apertures[:,k,:,0]).all(axis=1)
        diagnostic_curves = np.where(good[:,None],apertures[:,k,:,0],np.nan)
        valid_shift = np.isfinite(shifts[:,k]).all(axis=1)
        native.append(dict(source=int(ids[i]),same_visits=int(good.sum()),
                           baseline_matched_ptp=curve_scatter(np.where(good,flux[:,i],np.nan),time,segments),
                           aperture_matched_ptp=[curve_scatter(f,time,segments) for f in diagnostic_curves.T],
                           centroid_offset_px=float(np.median(np.linalg.norm(shifts[valid_shift,k],axis=1))),
                           core_fraction_r=correlations(difference[:,i],np.diff(core_fraction[:,k])[adjacent]),
                           sky_r=correlations(difference[:,i],np.diff(sky_level[:,k])[adjacent])))
    result = dict(detector=detector, scored_stars=len(active), retained_stars=ids[kept].tolist(),
                  gain_reference_stars=ids[refs].tolist(), gain_covered_visits=int(np.sum(support>=3)),
                  median_pairwise_first_difference_r=float(np.median([r for r in peers if r is not None])),
                  flags=dict(Counter(quality.ravel())), rows=rows, retained=native)
    save_npz(OUTPUT/f'{detector}_diagnostic.npz', ids=ids, active=active, trajectory=trajectory, gain=gain,
             support=support, kept=kept, shifts=shifts, sky_level=sky_level, core_fraction=core_fraction,
             apertures=apertures)
    write_json(OUTPUT/f'{detector}_diagnostics.json',result)
    record('detector_noise_diagnostics','succeeded',detector=detector,retained_stars=len(kept),
           independent_gain_references=len(refs),gain_covered_visits=result['gain_covered_visits'])


def phase_basis(trajectory, order):
    frequencies = [(x,y) for x in range(order+1) for y in range(-order,order+1)
                   if x or y>0]
    angles = 2*np.pi*(trajectory@np.array(frequencies).T)
    return np.concatenate((np.sin(angles),np.cos(angles)),axis=-1)


def fit_throughput(design, ratios, training):
    """Fit the log aperture ratio with one nuisance intercept per reference star."""
    blocks, values = [], []
    for i in training:
        good = np.isfinite(ratios[:,i])
        x, y = design[good,i], ratios[good,i]
        blocks.append(x-x.mean(axis=0))
        values.append(y-y.mean())
    x, y = np.concatenate(blocks), np.concatenate(values)
    # The ridge limits unsupported phase structure when only five stars have pixels.
    ridge = .003*len(x)*np.eye(x.shape[1])
    coefficient = np.linalg.solve(x.T@x+ridge,x.T@y)
    for _ in range(3):
        residual = y-x@coefficient
        scale = max(.004,float(scaled_mad(residual)))
        weight = np.minimum(1.,(2.5*scale)/np.maximum(abs(residual),1e-9))
        coefficient = np.linalg.solve(x.T@(x*weight[:,None])+ridge,x.T@(y*weight))
    return coefficient


def calibration_inputs(detector, ids, active, flux):
    with np.load(OUTPUT/f'{detector}_diagnostic.npz') as data:
        if not np.array_equal(ids,data['ids']) or not np.array_equal(active,data['active']):
            raise ValueError('Pixel diagnostics disagree with the archive')
        trajectory, kept, apertures = (data[k] for k in ('trajectory','kept','apertures'))
    ratios = np.full_like(flux,np.nan)
    for k,i in enumerate(kept):
        aperture = apertures[:,k,0,0]
        valid = (flux[:,i]>0) & (aperture>0)
        ratios[valid,i] = np.log(aperture[valid]/flux[valid,i])
    return trajectory, kept, ratios


def calibration(archive, detector, visits, clock, record):
    _, baseline, ids, active, flux, _, response, _ = load_curves(archive,detector,visits,clock)
    time, segments = clock
    trajectory, kept, ratios = calibration_inputs(detector,ids,active,flux)
    quiet = {row['source'] for row in baseline if row['track']=='QUIET_OR_REJECTED' and not row['raw_alert']}
    refs = [int(i) for i in kept if ids[i] in quiet and np.isfinite(ratios[:,i]).sum()>=250]
    if len(refs)<4:
        raise ValueError(f'{detector} has too few independent quiet stamps for phase calibration')
    valid_response = np.isfinite(response)
    if np.any(response[valid_response]<=0):
        raise ValueError(f'{detector} archived a nonpositive injection response')
    log_response = np.zeros_like(response)
    log_response[valid_response] = np.log(response[valid_response])
    candidates = {'archived': None,'alternate_response': None}
    for order in (1,2,3,4):
        basis = phase_basis(trajectory,order)
        candidates[f'phase_{order}'] = basis
        candidates[f'phase_{order}_and_response'] = np.concatenate((basis,log_response[...,None]),axis=-1)
    scores, predictions = {}, {}
    for name,design in candidates.items():
        predicted = np.zeros_like(flux)
        if name == 'alternate_response':
            predicted = -log_response
        if design is not None:
            coefficient = fit_throughput(design,ratios,refs)
            predicted = design@coefficient
            for i in refs:
                leave_out = [j for j in refs if j!=i]
                predicted[:,i] = design[:,i]@fit_throughput(design,ratios,leave_out)
        # The normalization only sets a flux zero point. The fitted variations set the correction.
        predicted -= np.median(predicted,axis=0,keepdims=True)
        multipliers = np.exp(predicted)
        residual, ptp = [], []
        for i in refs:
            good = np.isfinite(ratios[:,i])
            ratio = np.where(good,np.exp(ratios[:,i]-predicted[:,i]),np.nan)
            residual.append(curve_scatter(ratio,time,segments))
            ptp.append(curve_scatter(np.where(good,flux[:,i]*multipliers[:,i],np.nan),time,segments))
        scores[name] = dict(median_reference_ratio_residual=float(np.median(residual)),
                            median_corrected_reference_ptp=float(np.median(ptp)))
        predictions[name] = multipliers
    best = min(scores,key=lambda name:scores[name]['median_reference_ratio_residual'])
    correction = predictions[best]
    if not np.isfinite(correction).all() or np.any(correction<=0):
        raise ValueError('Invalid throughput correction')
    path = OUTPUT/f'{detector}_correction.npz'
    save_npz(path,ids=ids,active=active,multiplier=correction)
    choice = dict(detector=detector,selected=best,reference_sources=ids[refs].tolist(),cross_validation=scores,
                  median_full_cohort_ptp=float(np.median([curve_scatter(flux[:,i]*correction[:,i],time,segments)
                                                         for i in active])),correction_sha256=sha(path))
    write_json(OUTPUT/f'{detector}_calibration.json',choice)
    record('phase_throughput_calibration','succeeded',**choice)
    print(detector,best,choice['median_full_cohort_ptp'],flush=True)


def apply_throughput(flux,err,response,multiplier,segments):
    corrected = flux*multiplier
    level = segment_levels(flux,segments)
    corrected_level = segment_levels(corrected,segments)
    # Preserve the pixel subtraction implied by each archived transit. The scorer
    # describes the response in units of its current per-segment median.
    old_loss = level*response
    new_response = old_loss*multiplier/corrected_level
    np.testing.assert_allclose(new_response*corrected_level,old_loss*multiplier,rtol=1e-14,atol=1e-14)
    return corrected,err*multiplier,new_response


def compare_trials(original, updated):
    with np.load(original) as before, np.load(updated) as after:
        for field in ('periods_hours','durations_hours','epochs_hours'):
            np.testing.assert_array_equal(before[field],after[field])
        was, now = before['recovered'],after['recovered']
        return int(np.sum(now & ~was)), int(np.sum(was & ~now))


def counts(rows):
    return dict(stars=len(rows),covered=sum(r['covered'] for r in rows),
                all_trials=sum(r['total_trials'] for r in rows),
                recovered=sum(r['covered_recovered'] for r in rows),
                exact=sum(r['exact_recovered'] for r in rows),
                raw_alerts=sum(r['raw_alert'] for r in rows),
                vetted_transits=sum(r['track']=='TRANSIT_ECLIPSE_CANDIDATE' for r in rows),
                periodic_flags=sum(r['track']=='PERIODIC_OR_EB_CANDIDATE' for r in rows),
                median_empirical_ptp=float(np.median([r['empirical_point_to_point'] for r in rows])),
                median_depth_error_pp=100*float(np.median([r['median_formal_depth_error'] for r in rows])))


def replay(archive, detector, visits, clock, record):
    _, baseline, ids, active, flux, err, response, _ = load_curves(archive,detector,visits,clock)
    time, segments = clock
    choice = json.loads((OUTPUT/f'{detector}_calibration.json').read_text())
    correction = OUTPUT/f'{detector}_correction.npz'
    if sha(correction)!=choice['correction_sha256']:
        raise ValueError('Throughput calibration checksum changed')
    with np.load(correction) as data:
        if not np.array_equal(ids,data['ids']) or not np.array_equal(active,data['active']):
            raise ValueError('Throughput calibration source IDs changed')
        multipliers = data['multiplier']
    folder = OUTPUT/detector
    trials = folder/'trials'
    trials.mkdir(parents=True,exist_ok=True)
    rows, curves = [], []
    gained, lost = 0, 0
    for old,i in zip(baseline,active,strict=True):
        source = int(ids[i])
        use = np.isfinite(flux[:,i])
        t, b = time[use],segments[use]
        if int(use.sum())!=old['usable_visits']:
            raise ValueError(f'{detector} source {source} visit mask changed')
        corrected, errors, transfer = apply_throughput(flux[use,i],err[use,i],response[use,i],
                                                      multipliers[use,i],b)
        trial = trials/f'{source}.npz'
        result, (signal,noise) = score_star(t,b,corrected,errors,transfer,THRESHOLDS,trial)
        if (result['covered'],result['total_trials']) != (old['covered'],old['total_trials']):
            raise ValueError(f'{detector} source {source} injection denominators changed')
        paired = compare_trials(archive.path(f'detectors/{detector}/results/trials/{source}.npz'),trial)
        gained += paired[0]
        lost += paired[1]
        harmonic = periodic_scan(t,b,signal,noise)
        route = route_candidate(result,harmonic,THRESHOLDS)
        rows.append(dict(source=source,sky_deg=old['sky_deg'],usable_visits=int(use.sum()),period_scan=harmonic,
                         newly_recovered=paired[0],lost_recoveries=paired[1],**result) | route)
        curves.extend(dict(source=source,visit=visits[j],flux=corrected[k],error=errors[k],
                           response=transfer[k],multiplier=multipliers[j,i])
                      for k,j in enumerate(np.flatnonzero(use)))
        if len(rows)%10==0:
            record('paired_transit_replay','succeeded',detector=detector,stars=len(rows))
    comparison = dict(detector=detector,correction=choice['selected'],before=counts(baseline),after=counts(rows),
                      newly_recovered=gained,lost_recoveries=lost,
                      raw_alert_sources=[r['source'] for r in rows if r['raw_alert']],
                      vetted_transit_sources=[r['source'] for r in rows if r['track']=='TRANSIT_ECLIPSE_CANDIDATE'],
                      periodic_sources=[r['source'] for r in rows if r['track']=='PERIODIC_OR_EB_CANDIDATE'])
    if comparison['after']['recovered']-comparison['before']['recovered'] != gained-lost:
        raise ValueError('Paired injection counts disagree')
    write_json(folder/'candidate_dispositions.json',rows)
    csv_output(folder/'corrected_light_curves.csv',curves)
    write_json(folder/'comparison.json',comparison)
    record('detector_replay_comparison','succeeded',**comparison)
    print(json.dumps(comparison),flush=True)
    return comparison


def audit_alerts(archive, detector, visits, clock, record):
    candidates = [r for r in json.loads((OUTPUT/detector/'candidate_dispositions.json').read_text())
                  if r['vetted_alert']]
    if not candidates:
        record('alternate_photometry_alert_audit','succeeded',detector=detector,vetted_alerts=0)
        return []
    _, _, ids, active, flux, err, response, _ = load_curves(archive,detector,visits,clock)
    choice = json.loads((OUTPUT/f'{detector}_calibration.json').read_text())
    index = {source:i for i,source in enumerate(ids)}
    refs = [index[source] for source in choice['reference_sources']]
    trajectory, kept, ratios = calibration_inputs(detector,ids,active,flux)
    log_response = np.zeros_like(response)
    valid = np.isfinite(response)
    log_response[valid] = np.log(response[valid])
    time, segments = clock
    answers = []
    for candidate in candidates:
        i = index[candidate['source']]
        good = np.isfinite(flux[:,i])
        t, b = time[good], segments[good]
        bank = templates(t)
        component, periods, durations, epochs = bank
        fixed = fractions(t,candidate['period'],candidate['epoch'],candidate['duration_minutes']/60)
        fixed_index = np.flatnonzero((periods==candidate['period']) &
                                     (durations==candidate['duration_minutes']/60) & (epochs==candidate['epoch']))
        if len(fixed_index)!=1:
            raise ValueError('Published alert ephemeris is outside the frozen bank')
        options = []
        for order, use_response in ((3,False),(3,True),(4,False),(4,True)):
            method = f'phase_{order}' + ('_and_response' if use_response else '')
            if method == choice['selected']:
                continue
            design = phase_basis(trajectory,order)
            if use_response:
                design = np.concatenate((design,log_response[...,None]),axis=-1)
            fitted = design[:,i]@fit_throughput(design,ratios,[ref for ref in refs if ref!=i])
            multiplier = np.exp(fitted-np.median(fitted))
            rate, error = flux[good,i]*multiplier[good], err[good,i]*multiplier[good]
            relative_err = error_arms(t,b,np.array([rate,error]),(1.,0.),component)[2][0]
            signal, noise, basis = prepare(b,rate,relative_err,component)
            z, winner = peak(signal[None,:],basis)
            flags, rows = vet(signal,t,b,noise,bank,basis,winner,1.)
            pred, ref = component[:,winner[0]]>=.5,fixed>=.5
            overlap = float(np.sum(pred & ref)/max(1,np.sum(pred | ref)))
            score = float(z[0])
            options.append(dict(method=method,blind_z=score,fixed_z=float(-signal@basis[:,fixed_index[0]]),
                                period_hours=float(periods[winner[0]]),duration_minutes=float(60*durations[winner[0]]),
                                event_overlap=overlap,reasons=rows[0]['reasons'],
                                repeat=bool(score>=THRESHOLDS[0] and not flags.any() and overlap>=.5
                                            and abs(periods[winner[0]]-candidate['period'])<=.126)))
        answers.append(dict(detector=detector,source=candidate['source'],period_hours=candidate['period'],
                            epoch_hours=candidate['epoch'],duration_minutes=candidate['duration_minutes'],
                            retained_stamp=bool(i in kept),alternatives=options,
                            repeats=sum(a['repeat'] for a in options)))
    record('alternate_photometry_alert_audit','succeeded',detector=detector,alerts=answers)
    return answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('diagnose','calibrate','replay','audit'))
    args = parser.parse_args()
    archive = SealedArchive()
    visits = archive.read('visit_freeze.json')['visits']['search']
    clock = solution_clock(visits)
    with progress_run(LEDGER,f'roman_lmc_detector_photometry_{args.stage}') as record:
        with resource_log(OUTPUT/f'{args.stage}_resources.csv',working_set_guard=True) as metrics:
            record('frozen_search_verified','succeeded',**verify_frozen_pipeline())
            results = []
            for detector in DETECTORS:
                if args.stage == 'diagnose':
                    diagnostics(archive,detector,visits,clock,record)
                elif args.stage == 'calibrate':
                    calibration(archive,detector,visits,clock,record)
                elif args.stage == 'audit':
                    results.extend(audit_alerts(archive,detector,visits,clock,record))
                else:
                    results.append(replay(archive,detector,visits,clock,record))
            if args.stage in ('replay','audit'):
                name = 'alert_sensitivity.json' if args.stage == 'audit' else 'comparison.json'
                write_json(OUTPUT/name,results)
        record('resource_monitor','succeeded',**metrics)


if __name__ == '__main__':
    main()
