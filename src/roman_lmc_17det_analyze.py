"""Freeze native photometry, 1% injection recovery and real-sky routing on one detector."""

import json
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_17det_acquire import stage_directory
from roman_lmc_17det_core import archive_and_purge, core_quality, route_candidate
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_scoring import DEPTH, templates, vet
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms, neighbor_pairs, scaled_mad, segment_levels
from roman_lmc_night_transits import DURATIONS, PERIODS, PHASES, peak, prepare
from roman_lmc_night_validation import recenter_whitened
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_phase_native import aperture_operator
from roman_visit_precision import aperture_weights
from validate_source import csv_output

ORIGINAL = Path('/original')
TOTAL_TRIALS = len(PERIODS)*len(DURATIONS)*PHASES
MIN_CLEAN_VISITS = 250


def load_pack(stage, row):
    path = stage / 'packs' / row['path']
    if sha(path) != row['sha256']:
        raise ValueError(f'Native pixel digest changed for {row["visit"]}')
    return np.load(path)


def detector_psfs(stage, packs, stars, training, record, detector):
    samples = [[], []]
    used = [set(), set()]
    for j in np.linspace(0, len(packs)-1, 24, dtype=int):
        with load_pack(stage, packs[j]) as data:
            origins, scene = data['origins'], data['projected_scene']
            arrays = {k:data[k] for k in ('data','err','dq')}
        offsets = np.r_[0, np.cumsum([len(row['sky_deg']) for row in stars])]
        for i, row in enumerate(training, start=len(stars)-len(training)):
            xy = scene[offsets[i]] - origins[i]
            sample = psf_samples(frame_for(arrays, i), xy)
            if sample is not None:
                samples[row['group']].append(sample)
                used[row['group']].add(row['source'])
    if used[0] & used[1]:
        raise ValueError('Fit and injection PSFs share training stars')
    return tuple(median_epsf(samples[i], used[i], record, f'{detector}_{role}')
                 for i, role in enumerate(('fit','injection')))


def measure(stage, packs, targets, training, models, record):
    stars = [*targets, *training]
    split = np.cumsum([len(row['sky_deg']) for row in stars])[:-1]
    shape = (len(packs),len(targets))
    flux, error, response = (np.full(shape, np.nan) for _ in range(3))
    saturated = np.zeros(shape, dtype=bool)
    rejects = np.full(shape, 'accepted', dtype='U14')
    parity, native_precision = [], []
    for j, row in enumerate(packs):
        with load_pack(stage, row) as data:
            origins = data['origins']
            centers = np.split(data['projected_scene'], split)
            arrays = {k:data[k] for k in ('data','err','dq')}
        for i in range(len(targets)):
            xy, frame = centers[i]-origins[i], frame_for(arrays,i)
            good, saturated[j,i] = core_quality(frame, xy[0])
            if not good:
                rejects[j,i] = 'saturation' if saturated[j,i] else 'dq_mask'
                continue
            if aperture_weights(frame, xy[0], 3., allow_masked_wings=True) is None:
                rejects[j,i] = 'sky_support'
                continue
            measured = aperture_operator(frame, xy, *models)
            if measured is None:
                rejects[j,i] = 'psf_operator'
                continue
            result = corrected_aperture(frame, xy, models[0], refit_center=False)
            if not np.isfinite([result['rate'],result['formal'],*measured[:2]]).all():
                raise ValueError(f'{row["visit"]} source {targets[i]["source"]}: nonfinite aperture measurement')
            value, transfer, weights, native, injected_psf = measured
            np.testing.assert_allclose(value, result['rate'], rtol=1e-7, atol=1e-7)
            flux[j,i],error[j,i],response[j,i] = value,result['formal'],transfer
            if j % 11 == 0 and i % 3 == 0 and value > 0:
                amount = .01*value
                # Subtract in the operator's precision before measuring its linear response.
                injected_native = native.astype(np.float64, copy=True)
                injected_native -= amount*injected_psf
                parity.append(abs((value-weights@injected_native)/amount-transfer))
                rounded = injected_native.astype(native.dtype, copy=False)
                native_precision.append(abs((value-weights@rounded)/amount-transfer))
        if (j+1)%48 == 0 or j+1 == len(packs):
            record('detector_photometry', 'succeeded', visits=j+1,
                   valid_measurements=int(np.isfinite(flux[:j+1]).sum()),
                   psf_operator_rejections=int(np.sum(rejects[:j+1] == 'psf_operator')))
    maximum = float(max(parity)) if parity else None
    passed = len(parity) >= 20 and maximum <= 1e-7
    record('detector_injection_parity','succeeded' if passed else 'failed',examples=len(parity),
           max_relative_error=maximum,
           rounded_native_max_error=float(max(native_precision)) if native_precision else None,
           rounded_native_checks_above_tolerance=sum(1 for e in native_precision if e > 1e-7))
    if not passed:
        raise ValueError(f'Native-pixel subtraction parity failed ({len(parity)} checks, maximum error {maximum})')
    return flux,error,response,saturated,rejects


def active_targets(targets, flux, saturated):
    usable = np.isfinite(flux).sum(axis=0)
    passed = (usable >= MIN_CLEAN_VISITS) & ~saturated.any(axis=0)
    primary = [i for i, row in enumerate(targets) if row['role']=='primary']
    reserves = [i for i, row in enumerate(targets) if row['role']=='reserve' and passed[i]]
    selected = [i for i in primary if passed[i]]
    selected.extend(reserves[:len(primary)-len(selected)])
    return selected, usable


def score_star(t, b, flux, err, response, thresholds, trial_path, *, extra_vet=None):
    bank = templates(t)
    component, periods, durations, epochs = bank
    if not len(periods):
        raise ValueError('A selected star has zero covered three-event trials')
    native_fraction = component * response[:,None]
    altered_error, rescale = error_arms(t, b, np.array([flux,err]), (1.,0.), native_fraction)[2]
    signal, noise, basis = prepare(b, flux, altered_error, component)
    initial, best = peak(signal[None,:], basis)
    flags, rows = vet(signal,t,b,noise,bank,basis,best,1.)
    raw = bool(initial[0]>=thresholds[0])
    extra_reasons = [] if extra_vet is None else extra_vet.baseline(bank, signal, noise, best)
    vetted = raw and not bool(flags.any()) and not extra_reasons
    delta = centered(native_fraction,b,noise**-2).T/noise
    normalization = np.linalg.norm(delta,axis=1)
    if np.any(normalization <= 0):
        raise ValueError('Covered injection has zero normalized native-pixel response')
    exact_score = -(delta@signal)/normalization
    scale = rescale(DEPTH)
    exact = (exact_score<thresholds[1]) & ((exact_score+DEPTH*normalization)*scale>=thresholds[1])

    retained = np.zeros(len(periods), dtype=bool)
    for start in range(0,len(periods),128):
        stop = min(start+128,len(periods))
        index = np.arange(start,stop)
        injected = signal[None,:]-DEPTH*delta[index]
        metric, matches = peak(injected,basis)
        predicted,intended = component[:,matches]>=.5, component[:,index]>=.5
        overlap = np.sum(predicted&intended,axis=0)/np.maximum(np.sum(predicted|intended,axis=0),1)
        hits = (metric*scale[index]>=thresholds[0]) & (abs(periods[matches]-periods[index])<=.126) & (overlap>=.5)
        if hits.any() and not vetted:
            trial_flags,_ = vet(injected[hits],t,b,noise,bank,basis,matches[hits],scale[index][hits])
            passed = ~trial_flags.any(axis=1)
            if extra_vet is not None and passed.any():
                passed[passed] &= ~extra_vet.reject(bank, injected[hits][passed], noise,
                                                   matches[hits][passed], index[hits][passed])
            retained[index[hits]] = passed
    save_npz(trial_path, periods_hours=periods, durations_hours=durations, epochs_hours=epochs,
             recovered=retained, known_ephemeris_recovered=exact, formal_depth_error=1/normalization)
    local = segment_levels(flux,b)
    pairs = neighbor_pairs(t,b)
    ptp = scaled_mad(np.diff(flux/local)[pairs])/np.sqrt(2.)
    extra = {'extra_veto_reasons':extra_reasons} if extra_vet is not None else {}
    return dict(**rows[0], **extra, z=float(initial[0]), raw_alert=raw, vetted_alert=vetted, covered=len(periods),
                total_trials=TOTAL_TRIALS, covered_recovered=int(retained.sum()), exact_recovered=int(exact.sum()),
                median_formal_depth_error=float(np.median(1/normalization)), point_to_point=float(np.median(noise)),
                empirical_point_to_point=float(ptp)), (signal,noise)


def periodic_scan(t,b,signal,noise):
    span = np.ptp(t)
    frequencies = np.linspace(.05,3.,int(np.ceil(2.95*span*8))+1)
    frequencies = frequencies[~((60/frequencies>=22.8)&(60/frequencies<=25.2))]
    phase = 2*np.pi*t[:,None]*frequencies[None,:]
    sine_cosine = np.stack((np.sin(phase),np.cos(phase)),axis=-1)
    reference = centered(sine_cosine.reshape(len(t),-1),b,noise**-2).reshape(len(t),-1,2)/noise[:,None,None]
    q,r = np.linalg.qr(reference.transpose(1,0,2),mode='reduced')
    if np.min(np.abs(r[:,1,1])) <= 1e-12:
        raise ValueError('Rank-deficient periodic scan hypothesis')
    shifts = np.random.default_rng(1018).random((1024,len(np.unique(b))))
    null = np.empty((len(shifts),len(b)))
    for k, group in enumerate(np.unique(b)):
        slots = np.flatnonzero(b==group)
        offset = (shifts[:,k]*len(slots)).astype(int)
        null[:,slots] = signal[slots[(np.arange(len(slots))+offset[:,None])%len(slots)]]
    null = recenter_whitened(null,noise,b)
    pairs = neighbor_pairs(t,b)
    adjacent = np.diff(null*noise,axis=1)[:,pairs] / np.hypot(noise[:-1],noise[1:])[pairs]
    scatter = scaled_mad(adjacent)
    if np.any(~np.isfinite(scatter) | (scatter<=0)):
        raise ValueError('Nonfinite studentized periodic null')
    null /= scatter[:,None]
    design = q.transpose(1,0,2).reshape(len(t),-1)
    null_power = np.sum((null@design).reshape(len(null),-1,2)**2,axis=2).max(axis=1)
    observed = (signal@design).reshape(-1,2)
    powers = np.sum(observed**2,axis=1)
    winner = int(np.argmax(powers))
    coefficients = np.linalg.solve(r[winner],observed[winner])
    return dict(frequency=float(frequencies[winner]), statistic=float(powers[winner]),
                null_999=float(np.quantile(null_power,.999,method='higher')),
                coefficients=coefficients.tolist(),
                phase_cycles=float(np.arctan2(coefficients[1],coefficients[0])/(2*np.pi)))


def solution_clock(visits):
    freeze = json.loads(archived(ORIGINAL / 'holdout_freeze.json').read_text())
    pack = archived(ORIGINAL / 'holdout_geometry.npz')
    if [r['visit'] for r in freeze['visits']] != visits or sha(pack) != freeze['geometry_sha256']:
        raise ValueError('Original search times and segments differ from the sealed visits')
    with np.load(pack) as data:
        return data['time'],data['segments']


def det_analyze(detector, visits, record, thresholds, *, holdout=None):
    stage = stage_directory(detector)
    freeze_file = stage / 'cohort_freeze.json'
    freeze = json.loads(freeze_file.read_text())
    search = json.loads((stage / 'search_receipts.json').read_text())
    packs, targets, training = search['packs'], freeze['targets'], freeze['psf_stars']
    if search['cohort_sha256'] != sha(freeze_file) or (targets and [r['visit'] for r in packs] != visits):
        raise ValueError('Native acquisition differs from the frozen detector cohort')
    time,segments = solution_clock(visits)
    if targets:
        models = detector_psfs(stage,packs,[*targets,*training],training,record,detector)
        flux,error,response,saturated,rejects = measure(stage,packs,targets,training,models,record)
        active, visits_good = active_targets(targets,flux,saturated)
    else:
        active, visits_good = [], []
    if not active and detector=='WFI10':
        raise ValueError(f'{detector} has no sources with 250 usable unflagged exposures')
    output = stage / 'results'
    trials = output / 'trials'
    trials.mkdir(parents=True, exist_ok=True)
    archived_rows = []
    if holdout is not None and len(active):
        from roman_lmc_detector_holdout import calibrated_multipliers
        from roman_lmc_transit_vetting import PhaseEventVetter, corrected_operator, route_with_vetting
        corrections,calibration = calibrated_multipliers(stage,packs,targets,training,models,response,
                                                          (time,segments),record,detector,holdout['calibration'])
        write_json(output/'phase_calibration.json',calibration)
        (output/'baseline_trials').mkdir(exist_ok=True)
    rows = []
    for i in active:
        source = targets[i]['source']
        use = np.isfinite(flux[:,i])
        t,b = time[use],segments[use]
        native = (flux[use,i],error[use,i],response[use,i])
        vetter = None
        if holdout is not None:
            baseline,(base_signal,base_noise) = score_star(t,b,*native,thresholds,
                                                           output/'baseline_trials'/f'{source}.npz')
            base_route = route_candidate(baseline,periodic_scan(t,b,base_signal,base_noise),thresholds)
            archived_rows.append(dict(source=source,**baseline) | base_route)
            chosen,alternate = (corrected_operator(*native,m[use,i],b) for m in corrections)
            vetter = PhaseEventVetter(t,b,*alternate,holdout['settings'])
            flux[use,i],error[use,i],response[use,i] = chosen
        result, (signal,noise) = score_star(t,b,flux[use,i],error[use,i],response[use,i],thresholds,
                                          trials / f'{source}.npz',extra_vet=vetter)
        harmonic = periodic_scan(t,b,signal,noise)
        routing = (route_with_vetting(result,harmonic,thresholds) if holdout is not None else
                   route_candidate(result,harmonic,thresholds))
        rows.append(dict(source=source, sky_deg=targets[i]['sky_deg'][0], qualification_error=targets[i]['qualification_error'],
                         usable_visits=int(visits_good[i]), period_scan=harmonic, **result) | routing)
    curve_fields = ('source','visit','elapsed_hours','segment','flux','error','quality_reason','saturation','response')
    curves = (dict(source=row['source'],visit=visit,elapsed_hours=time[j],segment=segments[j],
                   flux=flux[j,i] if np.isfinite(flux[j,i]) else '',
                   error=error[j,i] if np.isfinite(error[j,i]) else '',quality_reason=rejects[j,i],
                   saturation=saturated[j,i],response=response[j,i] if np.isfinite(response[j,i]) else '')
              for j,visit in enumerate(visits) for i,row in enumerate(targets))
    csv_output(output/'unmodified_light_curves.csv', curves, fields=curve_fields)
    write_json(output/'candidate_dispositions.json', rows)
    if holdout is not None:
        write_json(output/'baseline_dispositions.json',archived_rows)
    covered = sum(r['covered'] for r in rows)
    all_trials = sum(r['total_trials'] for r in rows)
    recovered = sum(r['covered_recovered'] for r in rows)
    exact = sum(r['exact_recovered'] for r in rows)
    summary = dict(detector=detector, eligible_pool=freeze['eligible_pool'], scored_stars=len(rows),
                   median_qual_err=float(np.median([r['qualification_error'] for r in rows])) if rows else None,
                   median_studentized_ptp=float(np.median([r['point_to_point'] for r in rows])) if rows else None,
                   median_depth_err_pp=100*float(np.median([r['median_formal_depth_error'] for r in rows])) if rows else None,
                   covered_trials=covered, all_trials=all_trials, recovered=recovered, known_ephemeris_recovered=exact,
                   covered_1pct_recovery=recovered/covered if covered else None,
                   all_trial_1pct_recovery=recovered/all_trials if all_trials else None,
                   known_ephemeris_recovery=exact/covered if covered else None,
                   raw_alerts_pre_veto=sum(r['raw_alert'] for r in rows),
                   track1_vetted_alerts=sum(r['track']=='TRANSIT_ECLIPSE_CANDIDATE' for r in rows),
                   track2_routed_candidates=sum(r['track']=='PERIODIC_OR_EB_CANDIDATE' for r in rows))
    write_json(output/'detector_summary.json', summary)
    record('detector_injection_summary','succeeded',**summary)
    if detector=='WFI10' and recovered == 0:
        raise ValueError(f'{detector} recovered zero covered 1% native-pixel injections; pilot stopped')
    retain_indices = [i for i,r in zip(active,rows,strict=True) if r['track'] != 'QUIET_OR_REJECTED']
    retain_indices.extend(i for i,r in zip(active,rows,strict=True) if r['track'] == 'QUIET_OR_REJECTED'
                          and not r['raw_alert'] and i not in retain_indices)
    n_candidates = summary['track1_vetted_alerts']+summary['track2_routed_candidates']
    retain_indices = retain_indices[:n_candidates+5]
    stamps = output/'retained'
    stamps.mkdir(exist_ok=True)
    for receipt in packs if retain_indices else []:
        with load_pack(stage,receipt) as data:
            save_npz(stamps/receipt['path'],source=np.array([targets[i]['source'] for i in retain_indices]),
                     **{key:data[key][retain_indices] for key in ('data','err','dq','origins')})
    retained = {p.relative_to(stage).as_posix() for p in output.rglob('*') if p.is_file()}
    retained.update(p.relative_to(stage).as_posix() for p in (stage/'headers').glob('*.asdf'))
    retained.update(('cohort_freeze.json','qualification_receipts.json','search_receipts.json'))
    archive = Path('/heldout' if holdout is not None else '/reported')/'detectors'/detector
    files = {p.relative_to(stage).as_posix():sha(p) for p in stage.rglob('*') if p.is_file()}
    archive_and_purge(stage.parent,detector,archive,files,retained,record)
    return summary
