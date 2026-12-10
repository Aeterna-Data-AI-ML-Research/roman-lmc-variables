"""Calibrate native-cadence TESS transit vetting and validate a fresh cohort."""

import argparse
from itertools import product
import json
from pathlib import Path
import signal

from astropy.timeseries import BoxLeastSquares
import numpy as np
from scipy.stats import beta

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
import tess_blind_benchmark as baseline
from validate_source import csv_output


EXPOSURE = 2 / 1440
TARGET_RECOVERY = .80
TARGET_ALERT_UPPER = .01
PARITY_LIMITS = tuple(product((2., 3., 4., 5., 6.), (0., .05, .10, .20)))


def mad(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def refine_ephemeris(t, flux, error):
    coarse_t, y, sigma, trend = baseline.projected_curve(t, flux, error, return_trend=True)
    period, _, duration, _, score = baseline.box_peak(coarse_t, y, sigma)
    norm = np.interp(t, coarse_t, trend)
    normalized = flux / norm
    adjacent = np.diff(t) < 1.5 * EXPOSURE
    floor = mad(np.diff(normalized)[adjacent]) / np.sqrt(2)
    noise = np.maximum(error / norm, max(floor, 1e-6))
    step = baseline.DURATIONS[0] / (4 * np.ptp(t))
    freq = 1 / period + np.linspace(-2, 2, 25) * step
    freq = freq[(freq >= 1 / baseline.PERIOD[1]) & (freq <= 1 / baseline.PERIOD[0])]
    durations = duration * np.array([.8, .9, 1., 1.1, 1.2])
    model = BoxLeastSquares(t, normalized, dy=noise)
    grid = model.power(1 / freq, durations, objective='snr', oversample=12)
    best = int(np.nanargmax(grid.depth_snr))
    return float(grid.period[best]), float(grid.transit_time[best]), float(grid.duration[best]), score


def weighted_fit(design, values, noise):
    weighted = design / noise[:, None]
    inverse = np.linalg.pinv(weighted)
    return inverse @ (values / noise), np.sqrt(np.sum(inverse**2, axis=1))


def fit_event(t, flux, error, center, duration):
    left, right = np.searchsorted(t, [center - 2.5 * duration, center + 2.5 * duration])
    time = t[left:right] - center
    y, sigma = flux[left:right], error[left:right]
    overlap = np.clip((duration + EXPOSURE) / 2 - np.abs(time), 0, EXPOSURE) / EXPOSURE
    # The transit template equals the fraction of each native exposure inside the box.
    before, after = time < -.65 * duration, time > .65 * duration
    side = before | after
    n_in = float(overlap.sum())
    if n_in < .5 * duration / EXPOSURE or min(before.sum(), after.sum()) < 8:
        return None
    x = time / duration
    trend = np.column_stack((np.ones(len(x)), x))
    initial, _ = weighted_fit(trend[side], y[side], sigma[side])
    residual = y - trend @ initial
    scatter = mad(residual[side])
    side &= np.abs(residual - np.median(residual[side])) <= 5 * max(scatter, np.median(sigma[side]))
    if min((side & before).sum(), (side & after).sum()) < 8:
        return None
    floor = mad(residual[side])
    sigma = np.maximum(sigma, max(floor, 1e-6))
    design = np.column_stack((trend, -overlap))
    use = side | (overlap > 0)
    coefficients, formal = weighted_fit(design[use], y[use], sigma[use])
    intercept, _, decrement = coefficients
    if intercept <= 0:
        return None
    residual = y - design @ coefficients
    # Sideband block means capture correlation from the same event and timescale.
    blocks = np.floor(time / (duration / 2)).astype(int)
    block_terms = []
    for b in np.unique(blocks[side]):
        members = side & (blocks == b)
        if members.sum() < max(5, .25 * duration / EXPOSURE):
            continue
        weights = 1 / sigma[members]**2
        mean = np.average(residual[members], weights=weights)
        block_terms.append(mean**2 - 1 / weights.sum())
    red = np.sqrt(max(0., float(np.mean(block_terms)))) if block_terms else 0.
    return {'depth': float(decrement / intercept), 'white_error': float(formal[2] / intercept),
            'red_error': float(red / intercept), 'error': float(np.hypot(formal[2], red) / intercept),
            'effective_in_points': n_in, 'before_points': int((side & before).sum()),
            'after_points': int((side & after).sum())}


def mean_depth(events):
    depths, errors = np.array([(r['depth'], r['error']) for r in events]).T
    weights = 1 / errors**2
    return float(np.average(depths, weights=weights)), float(1 / weights.sum())


def summarize_events(events):
    if not events:
        return {'native_depth': None, 'events': 0, 'odd_even_snr': None,
                'odd_even_fraction': None, 'odd_even_delta': None,
                'odd_even_error': None, 'parity_scatter_inflation': None}
    depth, _ = mean_depth(events)
    consistent = sum(r['depth'] / r['error'] >= baseline.LIMITS['min_event_snr']
                     and depth / 3 <= r['depth'] <= 3 * depth for r in events)
    groups = [[r for r in events if r['cycle'] % 2 == parity] for parity in (0, 1)]
    result = {'native_depth': depth, 'events': consistent, 'odd_even_snr': None,
              'odd_even_fraction': None, 'odd_even_delta': None,
              'odd_even_error': None, 'parity_scatter_inflation': None}
    if not all(groups):
        return result
    (odd, var1), (even, var2) = [mean_depth(group) for group in groups]
    chi2 = sum(((r['depth'] - mean) / r['error'])**2
               for group, mean in zip(groups, (odd, even), strict=True) for r in group)
    inflation = np.sqrt(max(1., chi2 / max(1, len(events) - 2)))
    error = np.sqrt(var1 + var2) * inflation
    delta = abs(odd - even)
    result.update(odd_even_snr=float(delta / error), odd_even_fraction=delta / max(abs(depth), 1e-6),
                  odd_even_delta=delta, odd_even_error=float(error),
                  parity_scatter_inflation=float(inflation))
    return result


def native_measure(t, flux, error):
    period, epoch, duration, snr = refine_ephemeris(t, flux, error)
    first = int(np.ceil((t[0] - epoch - duration / 2) / period))
    last = int(np.floor((t[-1] - epoch + duration / 2) / period))
    events = []
    for cycle in range(first, last + 1):
        center = epoch + cycle * period
        fit = fit_event(t, flux, error, center, duration)
        if fit is not None:
            events.append({'cycle': cycle, 'center_offset_days': center, **fit})
    result = summarize_events(events)
    depth = result['native_depth']
    ready = (snr >= baseline.LIMITS['min_snr'] and depth is not None
             and baseline.LIMITS['min_depth'] <= depth <= baseline.LIMITS['max_depth']
             and result['events'] >= baseline.MIN_EVENTS and result['odd_even_snr'] is not None)
    result.update(period_days=period, epoch_offset_days=epoch, duration_hours=duration * 24,
                  snr=snr, native_event_fits=len(events), pre_parity_alert=bool(ready))
    return result, events


def alert(row, sigma_limit, fractional_limit):
    return bool(row['pre_parity_alert'] and
                (row['odd_even_snr'] <= sigma_limit or row['odd_even_fraction'] <= fractional_limit))


def period_match(t, period, injected, result):
    fitted = baseline.phase_mask(t, result['period_days'], result['epoch_offset_days'],
                                 result['duration_hours'] / 24)
    overlap = np.count_nonzero(fitted & injected) / max(1, np.count_nonzero(fitted | injected))
    agrees = abs(result['period_days'] / period - 1) <= .01
    return bool(agrees and overlap >= .5), float(overlap)


def get_trials(data, output, record):
    stars = [r for r in baseline.load_manifest(data) if r['cohort'] == 'benchmark']
    records, event_records = [], []
    for ordinal, star in enumerate(stars):
        time, flux, error, mag, coverage = baseline.checked_curve(data, star)
        t = time - time[0]
        period, epoch, duration, mask, n_events = baseline.inject(t, star['tic'], ordinal)
        modified = flux * (1 - baseline.DEPTH * mask)
        null, null_events = native_measure(t, flux, error)
        injected, injection_events = native_measure(t, modified, error)
        old_null = baseline.search(t, flux, error)
        old_injected = baseline.search(t, modified, error)
        matched, overlap = period_match(t, period, mask, injected)
        old_matched, _ = period_match(t, period, mask, old_injected)
        evaluable = n_events >= baseline.MIN_EVENTS
        row = {'tic': star['tic'], 'sector': star['sector'], 'tess_mag': mag,
               'coverage_fraction': coverage, 'span_days': float(np.ptp(t)),
               'injected_period_days': period, 'injected_depth': baseline.DEPTH,
               'injected_duration_hours': duration * 24,
               'injected_epoch_btjd': float(time[0] + epoch), 'sampled_injected_events': n_events,
               'evaluable': evaluable, 'matches_injection': matched,
               'overlap': overlap, 'legacy_alert': old_null['alert'],
               'legacy_recovered': bool(evaluable and old_matched and old_injected['alert']),
               **{f'unmodified_{k}': v for k, v in null.items()},
               **{f'fit_{k}': v for k, v in injected.items()}}
        for mode, events in [('unmodified', null_events), ('injected', injection_events)]:
            event_records.extend({'tic': star['tic'], 'sector': star['sector'], 'case': mode,
                                  'center_btjd': float(time[0] + e['center_offset_days']), **e} for e in events)
        record('fit_native_transits', 'succeeded', **row)
        records.append(row)
        if len(records) % 25 == 0:
            print(f'{len(records)}/{len(stars)} stars fitted at native cadence', flush=True)
    csv_output(output / 'native_event_fits.csv', event_records)
    return records


def with_rule(rows, sigma, fraction):
    result = []
    for row in rows:
        null = {k.removeprefix('unmodified_'): v for k, v in row.items() if k.startswith('unmodified_')}
        injected = {k.removeprefix('fit_'): v for k, v in row.items() if k.startswith('fit_')}
        result.append({**row, 'unmodified_alert': alert(null, sigma, fraction),
                       'recovered': row['evaluable'] and row['matches_injection'] and alert(injected, sigma, fraction)})
    return result


def exact_upper(count, total):
    return float(beta.ppf(.95, count + 1, total - count)) if count < total else 1.


def summary(rows):
    counts = baseline.tally(rows)
    total = counts['trials']
    rate = counts['recovered'] / total
    upper = exact_upper(counts['unmodified_alerts'], total)
    return {**counts, 'recovery_fraction': rate, 'alert_upper_95': upper,
            'passes_gate': rate >= TARGET_RECOVERY and upper < TARGET_ALERT_UPPER,
            'legacy_recovered': sum(r['legacy_recovered'] for r in rows),
            'legacy_unmodified_alerts': sum(r['legacy_alert'] for r in rows)}


def file_sha(path):
    return baseline.digest(path.read_bytes())


def model_hashes():
    return {Path(__file__).name: file_sha(Path(__file__)),
            Path(baseline.__file__).name: file_sha(Path(baseline.__file__))}


def develop(data, output, record):
    rows = get_trials(data, output, record)
    grid = []
    for sigma, fraction in PARITY_LIMITS:
        scores = summary(with_rule(rows, sigma, fraction))
        grid.append({'max_odd_even_snr': sigma, 'max_odd_even_fraction': fraction, **scores})
    released = [r for r in grid if r['passes_gate']]
    controlled = [r for r in grid if r['unmodified_alerts'] <= r['legacy_unmodified_alerts']]
    if released or controlled:
        chosen = min(released or controlled, key=lambda r: (-r['recovered'], r['unmodified_alerts'],
                                                             r['max_odd_even_fraction'], r['max_odd_even_snr']))
    else:
        chosen = min(grid, key=lambda r: (r['unmodified_alerts'], -r['recovered'],
                                          r['max_odd_even_fraction'], r['max_odd_even_snr']))
    report = {'chosen': chosen, 'development_sha256': file_sha(data / 'manifest.json'),
              'model_hashes': model_hashes(), 'development_stars': len(rows)}
    csv_output(output / 'odd_even_calibration.csv', grid)
    csv_output(output / 'tess_trials.csv', with_rule(rows, chosen['max_odd_even_snr'], chosen['max_odd_even_fraction']))
    write_json(output / 'native_calibration.json', report)
    record('freeze_odd_even_calibration', 'succeeded', **report)


def holdout(data, previous, calibration, output, record):
    calibration_report = json.loads(calibration.read_text())
    if calibration_report['model_hashes'] != model_hashes():
        raise ValueError('Calibration was produced by different code')
    if calibration_report['development_sha256'] != file_sha(previous / 'manifest.json'):
        raise ValueError('Development manifest does not match the calibration')
    fresh = {r['tic'] for r in baseline.load_manifest(data)}
    used = {r['tic'] for r in baseline.load_manifest(previous)}
    if fresh & used:
        raise ValueError('Fresh benchmark or candidate TICs overlap the previous sample')
    rule = calibration_report['chosen']
    record('verify_disjoint_and_freeze', 'succeeded', fresh=len(fresh), excluded=len(used),
           holdout_sha256=file_sha(data / 'manifest.json'), rule=rule)
    rows = get_trials(data, output, record)
    scores = with_rule(rows, rule['max_odd_even_snr'], rule['max_odd_even_fraction'])
    report = {**summary(scores), 'recovery_gate': TARGET_RECOVERY, 'alert_upper_gate': TARGET_ALERT_UPPER,
              'model_hashes': model_hashes(), 'calibration_sha256': file_sha(calibration),
              'manifest_sha256': file_sha(data / 'manifest.json')}
    csv_output(output / 'tess_trials.csv', scores)
    csv_output(output / 'tess_strata.csv', baseline.stratify(scores))
    write_json(output / 'tess_benchmark.json', report)
    record('native_candidate_release_gate', 'succeeded', **report)


def candidates(data, calibration, gate, output, record):
    report = json.loads(gate.read_text())
    if (report['model_hashes'] != model_hashes()
            or report['manifest_sha256'] != file_sha(data / 'manifest.json')
            or report['calibration_sha256'] != file_sha(calibration)):
        raise ValueError('Candidate search requires the verified model, calibration and cohort')
    threshold_pass = (report['recovery_fraction'] >= TARGET_RECOVERY
                      and report['alert_upper_95'] < TARGET_ALERT_UPPER)
    if not report['passes_gate'] or not threshold_pass:
        decision = {'searched': 0, 'outcome': 'skipped', 'reason': 'benchmark_gate_failed'}
    else:
        rule = json.loads(calibration.read_text())['chosen']
        results = []
        for star in baseline.load_manifest(data):
            if star['cohort'] != 'candidate':
                continue
            time, flux, error, _, _ = baseline.checked_curve(data, star)
            found, _ = native_measure(time - time[0], flux, error)
            row = {'tic': star['tic'], 'sector': star['sector'],
                   'alert': alert(found, rule['max_odd_even_snr'], rule['max_odd_even_fraction']),
                   'epoch_btjd': float(time[0] + found['epoch_offset_days']), **found}
            results.append(row)
            record('fit_candidate_native_transits', 'succeeded', **row)
        csv_output(output / 'tess_candidate_scores.csv', results)
        decision = {'searched': len(results), 'outcome': 'succeeded',
                    'unvetted_alerts': [row for row in results if row['alert']]}
    write_json(output / 'tess_candidates.json', decision)
    record('candidate_search_decision', 'succeeded', **decision)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('acquire', 'develop', 'holdout', 'candidates'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration/native_calibration.json'))
    parser.add_argument('--gate', type=Path, default=Path('/gate/tess_benchmark.json'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', f'tess_native_{args.stage}') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'acquire':
                exclude = {r['tic'] for r in baseline.load_manifest(args.previous)}
                record('exclude_previous_targets', 'succeeded', count=len(exclude))
                baseline.acquire(args.data, args.output, record, exclude=exclude)
            elif args.stage == 'develop':
                develop(args.data, args.output, record)
            elif args.stage == 'holdout':
                holdout(args.data, args.previous, args.calibration, args.output, record)
            else:
                candidates(args.data, args.calibration, args.gate, args.output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
