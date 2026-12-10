"""Blind repeated-transit validation on simulated Roman F146 seasons."""

import argparse
import csv
from dataclasses import dataclass
from hashlib import file_digest
import json
from pathlib import Path
import signal

from astropy.timeseries import BoxLeastSquares
import numpy as np
from scipy.signal import lfilter
from scipy.stats import beta

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from tess_blind_benchmark import read_curve
from tess_transit_control import PRODUCT, REFERENCE_PERIOD, read_light_curve
from validate_source import csv_output

CADENCE = 12.1 / 1440
EXPOSURE = 66 / 86400
SEASON = 70.5
PERIOD = (.8, 5.)
SHORT_PERIOD = (.8, 1.5)
DURATIONS = np.array([.5, 1., 2.]) / 24
DEPTH = .01
PRECISION_CUT = .025
NOISE_GAIN = 3.3
ARMS = ('measured', 'isolated_precision', 'precision_improved')
SEEDS = {'development':12038, 'holdout':18017, 'binary':97201}
SHORT_SEED = 62391
RED_TIMESCALE = .5 / 24
RED_PHI = float(np.exp(-CADENCE / RED_TIMESCALE))
REFERENCE_TARGETS = (
    (1129033, 4, 'known_planet', 1.360028),
    (404804908, 8, 'eclipsing_binary', 4.41408941),
    (279569718, 8, 'eclipsing_binary', None),
    (7429754, 7, 'pulsator', None),
)


@dataclass(frozen=True)
class Profile:
    star: str
    kind: str
    white: float
    red: float
    throughput: float
    missing_fraction: float | None = None


def sha(path):
    with path.open('rb') as handle:
        return file_digest(handle, 'sha256').hexdigest()


def profiles(source, report, patch):
    path = source / f'{patch}_joint_local_decimated_noise.csv'
    throughput = report[patch]['joint_local_decimated']['injected_psf_throughput']
    # Approximate the archived one-hour depth estimator on a nominal cadence.
    # Match any scatter in excess of the reported white error with short red noise.
    t = CADENCE * np.arange(-5, 6)
    inside = abs(t) <= .5 / 24
    weight = np.where(inside, -1 / inside.sum(), 1 / (~inside).sum())
    covariance = np.exp(-abs(t[:, None] - t) / RED_TIMESCALE)
    red_response = float(np.sqrt(weight @ covariance @ weight))
    with path.open(newline='') as f:
        result = []
        for row in csv.DictReader(f):
            if float(row['duration_hr']) != 1:
                continue
            white = float(row['white_per_visit'])
            formal = float(row['median_assumed_depth_error'])
            rms = float(row['depth_rms'])
            white = float(max(white, formal / np.linalg.norm(weight)))
            red = np.sqrt(max(0., rms**2 - (white * np.linalg.norm(weight))**2)) / red_response
            kind = row['kind']
            result.append(Profile(row['star'], kind, white, float(red), throughput[kind]['median']))
    return result, sha(path)


def overlap(t, period, epoch, duration, exposure):
    distance = abs((t - epoch + period / 2) % period - period / 2)
    return np.clip((duration + exposure) / 2 - distance, 0., exposure) / exposure


def simulate(profile, rng, gain, binary=False, *, period_range=PERIOD):
    t = np.arange(0., SEASON, CADENCE)
    white = profile.white / gain
    red = profile.red / gain
    innovations = rng.normal(0, red * np.sqrt(1 - RED_PHI**2), len(t))
    noise = rng.normal(0, white, len(t)) + lfilter([1.], [1., -RED_PHI], innovations,
                                                 zi=[rng.normal(0, red * RED_PHI)])[0]
    # These are scenarios, since the commissioning sequence is not a full season.
    missing = profile.missing_fraction
    if missing is None:
        missing = .08 if profile.kind == 'isolated' else .35
    keep = rng.random(len(t)) >= missing
    gap = rng.uniform(5, SEASON - 6)
    keep &= (t < gap) | (t > gap + .5)
    t, y = t[keep], 1 + noise[keep]
    error = np.full(len(t), np.hypot(white, red))
    period = float(np.exp(rng.uniform(*np.log(period_range))))
    duration = float(np.exp(rng.uniform(*np.log(DURATIONS[[0, -1]]))))
    epoch = float(rng.uniform(0., period))
    template = overlap(t, period, epoch, duration, EXPOSURE)
    depth = DEPTH * profile.throughput
    primary = y - depth * template
    if binary:
        primary -= depth * rng.uniform(.4, 1.) * overlap(t, period, epoch + period / 2, duration, EXPOSURE)
    return t, y, primary, error, (period, epoch, duration)


def fit_events(t, y, sigma, period, epoch, duration, exposure):
    """Reduce every covered event to its profiled depth and information."""
    span = 1.5 * duration
    cycles = np.arange(np.ceil((t[0] - epoch) / period), np.floor((t[-1] - epoch) / period) + 1,
                       dtype=int)
    centers = epoch + period * cycles
    first = np.searchsorted(t, centers - span)
    last = np.searchsorted(t, centers + span, side='right')
    if not len(cycles):
        return cycles, np.empty(0), np.empty(0)
    index = first[:, None] + np.arange(max(last - first))
    valid = index < last[:, None]
    index = np.minimum(index, len(t) - 1)
    delta = t[index] - centers[:, None]
    template = np.clip((duration + exposure) / 2 - abs(delta), 0., exposure) / exposure
    before = (delta < -duration / 2) & (template == 0) & valid
    after = (delta > duration / 2) & (template == 0) & valid
    good = (before.sum(axis=1) >= 2) & (after.sum(axis=1) >= 2) & ((template * valid).sum(axis=1) >= .75)
    if not good.any():
        return cycles[good], np.empty(0), np.empty(0)
    index, delta, template, valid = (a[good] for a in (index, delta, template, valid))
    weight = valid / sigma[index]**2
    design = np.stack((np.ones_like(delta), delta / duration, -template), axis=-1)
    product = np.swapaxes(design * weight[..., None], 1, 2)
    normal = product @ design
    rhs = (product @ y[index, None])[..., 0]
    inverse = np.linalg.inv(normal)
    depth = (inverse @ rhs[..., None])[:, 2, 0]
    error = np.sqrt(inverse[:, 2, 2])
    return cycles[good], depth, error


def combine(depth, error):
    weight = 1 / error**2
    mean = float(np.average(depth, weights=weight))
    residual = (depth - mean) / error
    scale = max(1., float(1.4826 * np.median(abs(residual - np.median(residual)))))
    return mean, float(scale / np.sqrt(weight.sum()))


def search(t, y, sigma, exposure=EXPOSURE, *, period_range=PERIOD):
    # Proposal generation is blind. Joint local fits rerank the strongest
    # distinct BLS peaks with one shared depth and separate event baselines.
    step = DURATIONS[0] / (2 * np.ptp(t))
    lower,upper = 1 / period_range[1],1 / period_range[0]
    frequency = np.linspace(lower,upper,int(np.ceil((upper - lower) / step)) + 1)
    grid = BoxLeastSquares(t, y, dy=sigma).power(1 / frequency, DURATIONS, objective='snr', oversample=5)
    viable = []
    used = []
    for i in np.argsort(grid.depth_snr)[::-1]:
        if not np.isfinite(grid.depth_snr[i]) or any(abs(frequency[i] - x) <= 3*step for x in used):
            continue
        used.append(frequency[i])
        p, epoch, duration = map(float, (grid.period[i], grid.transit_time[i], grid.duration[i]))
        cycles, depth, error = fit_events(t, y, sigma, p, epoch, duration, exposure)
        if len(depth) >= 3:
            mean, err = combine(depth, error)
            viable.append((mean / err, p, epoch, duration, mean, cycles, depth, error))
        if len(used) == 5:
            break
    if not viable:
        return {'snr':0., 'period':None, 'epoch':None, 'duration':None, 'depth':None,
                'events':0, 'secondary_z':0., 'secondary_ratio':0., 'parity_z':0., 'parity_ratio':0.}
    score, p, epoch, duration, mean, cycles, depth, error = max(viable, key=lambda row: row[0])
    _, secondary, se = fit_events(t, y, sigma, p, epoch + p / 2, duration, exposure)
    secondary_fit = combine(secondary, se) if len(secondary) >= 3 else (0., float('inf'))
    parity = [combine(depth[cycles % 2 == j], error[cycles % 2 == j]) for j in (0, 1)
              if np.count_nonzero(cycles % 2 == j) >= 2]
    delta = abs(parity[0][0] - parity[1][0]) if len(parity) == 2 else 0.
    parity_error = np.hypot(parity[0][1], parity[1][1]) if len(parity) == 2 else float('inf')
    return {'snr':float(score), 'period':p, 'epoch':epoch, 'duration':duration, 'depth':mean,
            'events':len(depth), 'secondary_z':secondary_fit[0] / secondary_fit[1],
            'secondary_ratio':secondary_fit[0] / max(mean, 1e-12),
            'parity_z':float(delta / parity_error), 'parity_ratio':delta / max(mean, 1e-12)}


def matched(t, truth, candidate):
    if candidate['period'] is None:
        return False
    period, epoch, duration = truth
    predicted = candidate['period']
    events = epoch + np.arange(np.ceil((t[0] - epoch) / period), np.floor((t[-1] - epoch) / period) + 1)*period
    phase = abs((events - candidate['epoch'] + predicted/2) % predicted - predicted/2)
    return bool(abs(predicted / period - 1) < .01 and np.mean(phase <= duration/2) >= .8)


def permitted(candidate, threshold):
    binary = ((candidate['secondary_z'] >= 4 and candidate['secondary_ratio'] >= .25) or
              (candidate['parity_z'] >= 4 and candidate['parity_ratio'] >= .25))
    return candidate['snr'] >= threshold and not binary


def trial_model(pool, arm):
    eligible = [x for x in pool if x.kind == 'isolated' and x.white <= PRECISION_CUT] if arm != 'measured' else pool
    if not eligible:
        raise ValueError(f'No eligible profiles for {arm}')
    return eligible, NOISE_GAIN if arm == 'precision_improved' else 1.


def run_trials(pool, arm, cohort, size, record, binary=False, *, period_range=PERIOD, seed=None):
    eligible, gain = trial_model(pool,arm)
    output = []
    if seed is None:
        seed = SHORT_SEED if cohort == 'short_holdout' else SEEDS[cohort]
    for i in range(size):
        rng = np.random.default_rng(np.random.SeedSequence([seed, i]))
        profile = eligible[int(rng.integers(len(eligible)))]
        t, y, injected, error, truth = simulate(profile,rng,gain,binary,period_range=period_range)
        control = search(t,y,error,period_range=period_range) if not binary else None
        control_fields = {f'control_{k}':v for k,v in control.items()} if control is not None else {}
        candidate = search(t,injected,error,period_range=period_range)
        covered = len(fit_events(t,injected,error,*truth,EXPOSURE)[0]) >= 3
        output.append({
            'arm':arm, 'cohort':cohort, 'trial':i, 'profile_star':profile.star, 'kind':profile.kind,
            'white':profile.white/gain, 'red':profile.red/gain, 'throughput':profile.throughput,
            'period_days':truth[0], 'epoch_days':truth[1], 'duration_hr':truth[2]*24,
            'coverage':covered, 'ephemeris_matched':matched(t,truth,candidate),
            **{f'injected_{k}':v for k,v in candidate.items()},
            **control_fields,
        })
        if (i + 1) % 25 == 0 or i + 1 == size:
            record('score_simulated_seasons','succeeded',cohort=cohort,arm=arm,completed=i+1,total=size)
    return output


def evidence(rows, threshold):
    for r in rows:
        keys = ('snr','secondary_z','secondary_ratio','parity_z','parity_ratio')
        r['injected_alert'] = permitted({key:r['injected_'+key] for key in keys},threshold)
        r['recovered'] = r['injected_alert'] and r['coverage'] and r['ephemeris_matched']
        if 'control_snr' in r:
            r['control_alert'] = permitted({key:r['control_'+key] for key in keys},threshold)


def tally(rows):
    trials = len(rows)
    covered = sum(r['coverage'] for r in rows)
    recovered = sum(r['recovered'] for r in rows)
    controls = [r for r in rows if 'control_alert' in r]
    alerts = sum(r['control_alert'] for r in controls)
    return {'trials':trials, 'covered':covered, 'recovered':recovered,
            'recovery':recovered/trials, 'conditional_recovery':recovered/covered if covered else None,
            'controls':len(controls), 'false_alerts':alerts,
            'false_alert_upper_95':float(beta.ppf(.95,alerts+1,len(controls)-alerts))
                                    if alerts < len(controls) else (1. if controls else None),
            'signals_passing_vetting':sum(r['injected_alert'] for r in rows)}


def tess_at_roman_cadence(t, y, sigma):
    # Use the nearest actual two-minute sample to each Roman clock tick.
    grid = np.arange(t[0],t[-1],CADENCE)
    right = np.searchsorted(t,grid).clip(1,len(t)-1)
    closest = np.where(grid-t[right-1] <= t[right]-grid,right-1,right)
    selected = np.unique(closest[abs(t[closest]-grid) <= 2/1440])
    return search(t[selected],y[selected],sigma[selected],exposure=2/1440),len(selected)


def reference_controls(data, calibration, output, record):
    threshold = json.loads(calibration.read_text())['measured']['threshold']
    findings = []
    for tic,sector,classification,period in REFERENCE_TARGETS:
        path, = data.glob(f'tess*-s{sector:04d}-{tic:016d}-*-s_lc.fits')
        t,y,sigma,_,_ = read_curve(path,sector,tic)
        result,count = tess_at_roman_cadence(t,y,sigma)
        detection = result['period']
        physical_alert = permitted(result,threshold)
        finding = {'tic':tic, 'sector':sector,'known_classification':classification,
                   'reference_period_days':period,'input_sha256':sha(path),'points':count,
                   'physical_alert':physical_alert,
                   'new_candidate_after_catalog_review':False,
                   'period_agreement':(abs(detection / period - 1) < .001
                                       if detection and period else None), **result}
        findings.append(finding)
        record('score_archived_tess_reference','succeeded',**finding)
    write_json(output/'roman_cadence_reference_controls.json', {
        'instrument':'TESS','purpose':'archived reference controls','threshold':threshold,'targets':findings,
    })


def ephemeris_diagnostic(source, benchmark, output, record):
    report = json.loads((source/'roman_dense_readiness.json').read_text())
    frozen = json.loads((benchmark/'frozen_calibration.json').read_text())
    holdout, _ = profiles(source,report,'holdout')
    summary = {}
    for arm in ARMS:
        eligible,gain = trial_model(holdout,arm)
        threshold = frozen[arm]['threshold']
        path = benchmark/f'{arm}_holdout.csv'
        with path.open(newline='') as stream:
            comparisons = []
            for row in csv.DictReader(stream):
                rng = np.random.default_rng(np.random.SeedSequence([SEEDS['holdout'],int(row['trial'])]))
                profile = eligible[int(rng.integers(len(eligible)))]
                t,_,y,error,truth = simulate(profile,rng,gain)
                if profile.star != row['profile_star'] or not np.isclose(truth[0],float(row['period_days']),rtol=0.,atol=1e-12):
                    raise ValueError('Diagnostic inputs disagree with the frozen holdout')
                _,depth,sigma = fit_events(t,y,error,*truth,EXPOSURE)
                mean,err = combine(depth,sigma) if len(depth)>=3 else (0.,float('inf'))
                comparisons.append({'trial':int(row['trial']), 'known_ephemeris_snr':mean/err,
                                    'exceeded_blind_threshold':bool(mean/err>=threshold),
                                    'blind_recovered':row['recovered']=='True'})
        csv_output(output/f'{arm}_ephemeris.csv',comparisons)
        summary[arm] = {'trials':len(comparisons), 'threshold':threshold,
                        'known_ephemeris_above_threshold':sum(r['exceeded_blind_threshold'] for r in comparisons),
                        'blind_recovered':sum(r['blind_recovered'] for r in comparisons),
                        'median_known_ephemeris_snr':float(np.median([r['known_ephemeris_snr'] for r in comparisons]))}
        record('compare_known_to_blind_ephemeris','succeeded',arm=arm,**summary[arm])
    write_json(output/'roman_fixed_ephemeris_diagnostic.json',summary)


def short_holdout(source, calibration, output, record, size):
    report = json.loads((source/'roman_dense_readiness.json').read_text())
    frozen = json.loads(calibration.read_text())
    holdout, profile_hash = profiles(source,report,'holdout')
    results = {}
    for arm in ('isolated_precision','precision_improved'):
        threshold = frozen[arm]['threshold']
        rows = run_trials(holdout,arm,'short_holdout',size,record,period_range=SHORT_PERIOD)
        evidence(rows,threshold)
        csv_output(output/f'{arm}_short_holdout.csv',rows)
        results[arm] = {'threshold':threshold,**tally(rows)}
        record('evaluate_short_period_holdout','succeeded',arm=arm,**results[arm])
    write_json(output/'roman_short_period_report.json', {
        'simulation_only':True,'period_days':SHORT_PERIOD,'catalog_release':False,'seed':SHORT_SEED,
        'holdout_profile_sha256':profile_hash,'frozen_calibration_sha256':sha(calibration),'arms':results,
    })


def benchmark(source, control, output, record, development_count, holdout_count, binary_count):
    input_path = source/'roman_dense_readiness.json'
    report = json.loads(input_path.read_text())
    if report['visits'] != 120:
        raise ValueError('Use the frozen full 120-visit noise benchmark')
    development, development_sha = profiles(source,report,'development')
    holdout, holdout_sha = profiles(source,report,'holdout')
    record('load_measured_noise','succeeded',development=len(development),holdout=len(holdout),
           development_sha256=development_sha,holdout_sha256=holdout_sha,report_sha256=sha(input_path))
    t, y, sigma = read_light_curve(control/PRODUCT)
    known,count = tess_at_roman_cadence(t,y,sigma)
    known['point_count'] = count
    known['period_recovered'] = bool(known['period'] is not None and abs(known['period']/REFERENCE_PERIOD-1) < .001)
    record('search_known_tess_control','succeeded',**known)
    calibration = {}
    for arm in ARMS:
        rows = run_trials(development,arm,'development',development_count,record)
        threshold = max(6.,max(r['control_snr'] for r in rows)+.15)
        evidence(rows,threshold)
        csv_output(output/f'{arm}_development.csv',rows)
        calibration[arm] = {'threshold':threshold,'development':tally(rows)}
    write_json(output/'frozen_calibration.json',calibration)
    record('freeze_development_rules','succeeded',thresholds={arm:r['threshold'] for arm,r in calibration.items()})
    for arm in ARMS:
        threshold = calibration[arm]['threshold']
        rows = run_trials(holdout,arm,'holdout',holdout_count,record)
        evidence(rows,threshold)
        csv_output(output/f'{arm}_holdout.csv',rows)
        totals = tally(rows)
        calibration[arm]['holdout'] = totals
        calibration[arm]['by_kind'] = {kind:tally(group) for kind in ('isolated','blend')
                                       if (group := [r for r in rows if r['kind']==kind])}
        calibration[arm]['by_period'] = {f'{lo:g}–{hi:g}':tally(group) for lo,hi in ((.8,1.5),(1.5,3.),(3.,5.))
                                         if (group := [r for r in rows if lo <= r['period_days'] < hi])}
        calibration[arm]['simulated_recovery_gate'] = totals['recovery'] >= .8
        calibration[arm]['simulated_alert_gate'] = (totals['false_alert_upper_95'] is not None and
                                                       totals['false_alert_upper_95'] < .01)
        record('evaluate_independent_simulations','succeeded',arm=arm,**totals)
    for arm in ('measured','precision_improved'):
        stress = run_trials(holdout,arm,'binary',binary_count,record,binary=True)
        evidence(stress,calibration[arm]['threshold'])
        csv_output(output/f'{arm}_binary_stress.csv',stress)
        calibration[arm]['binary'] = tally(stress)
        record('evaluate_binary_stress','succeeded',arm=arm,**calibration[arm]['binary'])
    write_json(output/'roman_repeated_transit_report.json', {
        'simulation_only':True,'season_days':SEASON,'cadence_minutes':CADENCE*1440,'depth':DEPTH,
        'period_days':PERIOD,'isolated_white_noise_cut':PRECISION_CUT,'improved_noise_factor':NOISE_GAIN,
        'profiles':{'development':len(development),'holdout':len(holdout),
                    'development_selected':sum(x.kind=='isolated' and x.white<=PRECISION_CUT for x in development),
                    'holdout_selected':sum(x.kind=='isolated' and x.white<=PRECISION_CUT for x in holdout)},
        'known_tess_control':known,'arms':calibration,'real_roman_release_gate':False,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path('/input'))
    parser.add_argument('--control',type=Path,default=Path('/control'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--development',type=int,default=150)
    parser.add_argument('--holdout',type=int,default=400)
    parser.add_argument('--binary',type=int,default=120)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--frozen-calibration',type=Path)
    mode.add_argument('--diagnose-holdout',type=Path)
    mode.add_argument('--short-period-holdout',type=Path)
    args = parser.parse_args()
    if min(args.development,args.holdout,args.binary)<1:
        parser.error('all cohort sizes must be positive')
    signal.signal(signal.SIGTERM,stop)
    args.output.mkdir(parents=True,exist_ok=True)
    with progress_run(args.output/'progress.sqlite3','roman_repeated_transits') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            if args.short_period_holdout:
                short_holdout(args.input,args.short_period_holdout,args.output,record,args.holdout)
            elif args.diagnose_holdout:
                ephemeris_diagnostic(args.input,args.diagnose_holdout,args.output,record)
            elif args.frozen_calibration:
                reference_controls(args.control,args.frozen_calibration,args.output,record)
            else:
                benchmark(args.input,args.control,args.output,record,args.development,args.holdout,args.binary)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
