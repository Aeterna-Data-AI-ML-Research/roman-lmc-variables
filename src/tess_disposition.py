"""Separate known transit signals and calibrate eclipsing-binary and variable-star vetoes."""

import argparse
from collections import Counter, defaultdict
import csv
from itertools import product
import json
from pathlib import Path
import signal

import numpy as np

import tess_alert_vetting as vet
from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


BASE = vet.base
NATIVE = vet.native
DEVELOPMENT = ('tess-blind', 'tess-native', 'tess-vetting')
SNAPSHOTS = ('confirmed.csv', 'toi.csv', 'eb.csv')
# The second harmonic criterion requires both phase coherence and an amplitude
# comparable to the fitted transit. The local-shape criterion checks curvature.
GRID = tuple(product((.25, .45, .60, None), (.20, .40, None), (.06, .10, None)))
BTJD_ZERO = 2457000.


def number(value):
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if np.isfinite(parsed) else None


def catalog_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def ephemeris(tic, name, kind, period, epoch, p_error=0., e_error=0.):
    p, e = number(period), number(epoch)
    try:
        tic = int(str(tic).strip().removeprefix('TIC '))
    except ValueError:
        return None
    if p is None or e is None or p <= 0:
        return None
    e = e - BTJD_ZERO if e > 2_400_000 else e
    if not 1000 < e < 40_000:
        return None
    return {'tic': tic, 'name': str(name), 'kind': kind, 'period_days': p, 'epoch_btjd': e,
            'period_error': abs(number(p_error) or 0.), 'epoch_error': abs(number(e_error) or 0.)}


def errors(row, keys):
    return max(abs(number(row.get(k)) or 0.) for k in keys)


def load_catalog(path):
    index = defaultdict(list)
    for row in catalog_rows(path / 'confirmed.csv'):
        standard = (row.get('pl_tranmid_systemref') or '').upper()
        if standard and 'BJD' not in standard:
            continue
        value = ephemeris(row['tic_id'], row['pl_name'], 'known_planet', row['pl_orbper'],
                          row['pl_tranmid'], errors(row, ('pl_orbpererr1', 'pl_orbpererr2')),
                          errors(row, ('pl_tranmiderr1', 'pl_tranmiderr2')))
        if value:
            index[value['tic']].append(value)
    for row in catalog_rows(path / 'toi.csv'):
        disposition = row['TFOPWG Disposition'].strip()
        catalog_flag = row['TESS Disposition'].strip()
        if disposition in ('KP', 'CP'):
            kind = 'known_planet'
        elif disposition in ('FP', 'FA', 'EB') or catalog_flag in ('EB', 'V', 'IS'):
            kind = 'cataloged_false_signal'
        else:
            continue
        value = ephemeris(row['TIC ID'], 'TOI ' + row['TOI'], kind, row['Period (days)'],
                          row['Epoch (BJD)'], row.get('Period (days) err'), row.get('Epoch (BJD) err'))
        if value:
            index[value['tic']].append(value)
    for row in catalog_rows(path / 'eb.csv'):
        value = ephemeris(row['tess_id'], 'TESS-EB ' + row['tess_id'], 'cataloged_false_signal',
                          row['period'], row['bjd0'], row.get('period_uncert'), row.get('bjd0_uncert'))
        if value:
            index[value['tic']].append(value)
    if sum(item['kind']=='known_planet' for rows in index.values() for item in rows) < 500:
        raise ValueError('Confirmed-planet ephemeris catalog is incomplete')
    return index


def catalog_match(items, fit, epoch, midpoint, span):
    period, duration = fit['period_days'], fit['duration_hours'] / 24
    measured = epoch + round((midpoint - epoch) / period) * period
    matches = []
    for row in items:
        p, origin = row['period_days'], row['epoch_btjd']
        wraps = round((measured - origin) / p)
        expected = origin + wraps * p
        residual = abs(expected - measured)
        period_floor = min(.005 * p, max(.002 * p, 3 * row['period_error']))
        uncertainty = np.hypot(row['epoch_error'], wraps * row['period_error'])
        timing_limit = min(.10 * p, .75 * duration + 3 * uncertainty)
        drift = abs(p - period) * span / (2 * p)
        if abs(p - period) <= period_floor and residual + drift <= timing_limit:
            matches.append({**row, 'timing_difference_hours': float(residual * 24),
                            'timing_tolerance_hours': float(timing_limit * 24),
                            'relative_period_error': abs(p - period) / p})
    return min(matches, key=lambda r: (r['kind'] != 'known_planet', r['timing_difference_hours']),
               default=None)


def harmonic_explained(t, flux, fit):
    period, epoch, duration = fit['period_days'], fit['epoch_offset_days'], fit['duration_hours'] / 24
    folded = (t - epoch + period / 2) % period - period / 2
    phi = folded / period
    outside = np.abs(folded) >= .65 * duration
    slot = np.floor((phi + .5) * 64).astype(int)
    phase, values = [], []
    for i in np.unique(slot[outside]):
        members = outside & (slot == i)
        if members.sum() >= 15:
            phase.append(np.median(phi[members]))
            values.append(np.median(flux[members]))
    if len(values) < 30:
        return None
    def design(phase):
        angle = 2 * np.pi * np.asarray(phase)
        return np.column_stack((np.ones(len(angle)), np.sin(angle), np.cos(angle),
                                np.sin(2 * angle), np.cos(2 * angle)))
    coefs = np.linalg.lstsq(design(phase), values, rcond=None)[0]
    in_phase = np.linspace(-.5, .5, 31) * duration / period
    sides = np.r_[np.linspace(-1.4, -.65, 20), np.linspace(.65, 1.4, 20)] * duration / period
    decrement = np.mean(design(sides) @ coefs) - np.mean(design(in_phase) @ coefs)
    return float(decrement / max(fit['native_depth'], 1e-6))


def evaluate_one(t, y, error, channels, crowd, parity, absolute_start, objects):
    fit, diag = vet.measure(t, y, error, channels, crowd, parity)
    match = None
    if diag is not None:
        diag['harmonic_explained'] = (harmonic_explained(t, y, fit)
                                      if (diag['harmonic_snr'] or 0.) >= 5 else None)
        match = catalog_match(objects, fit, absolute_start + fit['epoch_offset_days'],
                              absolute_start + np.median(t), float(np.ptp(t)))
    return {'fit': fit, 'diagnostics': diag, 'match': match}


def trial_rows(data, parity, index, record):
    stars = [row for row in BASE.load_manifest(data) if row['cohort'] == 'benchmark']
    rows = []
    for ordinal, star in enumerate(stars):
        time, flux, error, mag, coverage, channels, crowd = vet.read_channels(data, star)
        start = float(time[0])
        t = time - start
        p, _, d, mask, count = BASE.inject(t, star['tic'], ordinal)
        objects = index.get(star['tic'], ())
        null = evaluate_one(t, flux, error, channels, crowd, parity, start, objects)
        injected = evaluate_one(t, flux * (1 - BASE.DEPTH * mask), error,
                                vet.transform_sap(channels, crowd, mask), crowd, parity, start, objects)
        match, overlap = NATIVE.period_match(t, p, mask, injected['fit'])
        row = {'tic': star['tic'], 'sector': star['sector'], 'tess_mag': mag,
               'coverage_fraction': coverage, 'injected_period_days': p, 'duration_hours': d * 24,
               'evaluable': count >= BASE.MIN_EVENTS, 'matches_injection': match, 'overlap': overlap,
               'unmodified': null, 'injected': injected}
        record('evaluate_disposition_features', 'succeeded', **row)
        rows.append(row)
        if len(rows) % 25 == 0:
            print(f'{data.name}: {len(rows)}/{len(stars)} stars scored', flush=True)
    return rows


def classify(case, prior_rule, rule):
    diag, match = case['diagnostics'], case['match']
    if diag is None:
        return 'no_alert', []
    if match is not None:
        return match['kind'], [match['name']]
    reasons = vet.veto(diag, prior_rule)
    amplitude_limit, curvature_limit, weak_secondary_limit = rule
    harmonic_snr = diag['harmonic_snr'] or 0.
    harmonic_ratio = diag['harmonic_ratio'] or 0.
    if amplitude_limit is not None and harmonic_snr >= 7 and harmonic_ratio >= amplitude_limit:
        reasons.append('coherent_stellar_modulation')
    if (curvature_limit is not None and harmonic_snr >= 5
            and (diag['harmonic_explained'] or 0.) >= curvature_limit):
        reasons.append('harmonic_model_explains_dip')
    if (weak_secondary_limit is not None and (diag['secondary_snr'] or 0.) >= 7
            and (diag['secondary_ratio'] or 0.) >= weak_secondary_limit
            and (harmonic_snr >= 5 and harmonic_ratio >= .10
                 or max(abs(diag[k] or 0.) for k in ('mom_centr1_snr','mom_centr2_snr')) >= 4)):
        reasons.append('corroborated_secondary')
    return ('vetoed' if reasons else 'unresolved_alert'), reasons


def scored(rows, prior, rule):
    result = []
    for r in rows:
        disposition, reasons = classify(r['unmodified'], prior, rule)
        injection, injection_reasons = classify(r['injected'], prior, rule)
        accepted_injection = injection in ('unresolved_alert', 'known_planet')
        result.append({**r, 'unmodified_disposition': disposition, 'unmodified_reasons': reasons,
                       'injected_disposition': injection, 'injected_reasons': injection_reasons,
                       'unmodified_alert': disposition == 'unresolved_alert',
                       'recovered': bool(r['evaluable'] and r['matches_injection'] and accepted_injection)})
    return result


def summarize(rows):
    summary = BASE.tally(rows)
    count = summary['trials']
    unresolved = summary['unmodified_alerts']
    rate = summary['recovered'] / count
    upper = NATIVE.exact_upper(unresolved, count)
    categories = Counter(r['unmodified_disposition'] for r in rows)
    return {**summary, 'recovery_fraction': rate, 'unresolved_upper_95': upper,
            'known_planets': categories['known_planet'], 'cataloged_false_signals': categories['cataloged_false_signal'],
            'physically_vetoed': categories['vetoed'], 'categories': dict(categories),
            'passes_gate': rate >= NATIVE.TARGET_RECOVERY and upper < NATIVE.TARGET_ALERT_UPPER}


def checksums(path):
    return {name: NATIVE.file_sha(path / name) for name in SNAPSHOTS}


def model_hashes():
    return {Path(__file__).name: NATIVE.file_sha(Path(__file__)), **vet.model_hashes()}


def replay_development(paths, index, cached, record):
    before = json.loads((cached / 'development/vetting_calibration.json').read_text())
    later = json.loads((cached / 'holdout/tess_benchmark.json').read_text())
    manifests = [vet.cohort_digest(p) for p in paths]
    if (before['development_manifests'] != manifests[:2] or later['manifest_sha256'] != manifests[2]
            or before['model_hashes'] != vet.model_hashes() or later['model_hashes'] != vet.model_hashes()):
        raise ValueError('Archived development features do not match the baseline code and manifests')
    files = [cached / 'development/vetting_trials.json', cached / 'holdout/vetting_trials.json']
    old = {}
    for path in files:
        for row in json.loads(path.read_text()):
            if row['tic'] in old:
                raise ValueError('A development TIC appears twice in archived features')
            old[row['tic']] = row
    result = []
    for data in paths:
        stars = [r for r in BASE.load_manifest(data) if r['cohort'] == 'benchmark']
        for ordinal, star in enumerate(stars):
            row = old.pop(star['tic'])
            if row['sector'] != star['sector']:
                raise ValueError('Archived sector disagrees with the development manifest')
            cases = {}
            needs_flux = False
            objects = index.get(star['tic'], ())
            for mode in ('unmodified','injected'):
                diagnostics = row[mode + '_checks']
                if diagnostics is not None:
                    diagnostics = {**diagnostics, 'harmonic_explained': None}
                    needs_flux |= bool(objects or (diagnostics['harmonic_snr'] or 0.) >= 5)
                cases[mode] = {'fit': row[mode], 'diagnostics': diagnostics, 'match': None}
            if needs_flux:
                time, flux, _, _, _ = BASE.checked_curve(data, star)
                start = float(time[0])
                t = time - start
                p, _, _, mask, _ = BASE.inject(t, star['tic'], ordinal)
                if p != row['injected_period_days']:
                    raise ValueError('Archived injection does not match the frozen seed')
                for mode, values in [('unmodified', flux), ('injected', flux * (1 - BASE.DEPTH * mask))]:
                    case = cases[mode]
                    diag = case['diagnostics']
                    if diag is None:
                        continue
                    fit = case['fit']
                    if (diag['harmonic_snr'] or 0.) >= 5:
                        diag['harmonic_explained'] = harmonic_explained(t, values, fit)
                    case['match'] = catalog_match(objects, fit, start + fit['epoch_offset_days'],
                                                  start + np.median(t), float(np.ptp(t)))
            period_matches = abs(row['injected']['period_days'] / row['injected_period_days'] - 1) <= .01
            result.append({**{key: row[key] for key in ('tic','sector','tess_mag','coverage_fraction',
                                                      'injected_period_days','evaluable','overlap')},
                           'matches_injection': bool(period_matches and row['overlap'] >= .5), **cases})
            if len(result) % 25 == 0:
                record('replay_development_checkpoint', 'succeeded', stars=len(result), last_tic=star['tic'])
                print(f'{len(result)}/900 archived development stars verified', flush=True)
    if old:
        raise ValueError('Unmatched archived development features')
    record('verify_development_replay','succeeded', stars=len(result),
           feature_hashes={str(p.parent.name): NATIVE.file_sha(p) for p in files})
    return result


def develop(archive, snapshots, prior_file, cached, output, record):
    paths = [archive / folder for folder in DEVELOPMENT]
    vet.cohort_ids(paths)
    locked = json.loads(prior_file.read_text())
    index = load_catalog(snapshots)
    record('snapshot_catalog_for_development','succeeded', files=checksums(snapshots), matched_tics=len(index))
    rows = replay_development(paths, index, cached, record)
    grid = []
    for rule in GRID:
        result = summarize(scored(rows, locked['chosen']['rule'], rule))
        grid.append({'rule': rule, **result})
    passed = [r for r in grid if r['passes_gate']]
    viable = [r for r in grid if r['recovery_fraction'] >= NATIVE.TARGET_RECOVERY]
    choice = min(passed or viable or grid, key=lambda r: (r['unmodified_alerts'], -r['recovered']))
    report = {'chosen': choice, 'parity': locked['parity'], 'prior_rule': locked['chosen']['rule'],
              'prior_sha256': NATIVE.file_sha(prior_file), 'model_hashes': model_hashes(),
              'catalog_hashes': checksums(snapshots),
              'development_manifests': {p.name: vet.cohort_digest(p) for p in paths}}
    csv_output(output / 'stellar_vetting_grid.csv', grid)
    write_json(output / 'development_trials.json', scored(rows, report['prior_rule'], choice['rule']))
    write_json(output / 'disposition_calibration.json', report)
    record('freeze_disposition_rules', 'succeeded', **report)


def verify_frozen(calibration, snapshots):
    frozen = json.loads(calibration.read_text())
    if frozen['model_hashes'] != model_hashes() or frozen['catalog_hashes'] != checksums(snapshots):
        raise ValueError('Model or catalog snapshot does not match frozen calibration')
    return frozen


def holdout(data, archive, snapshots, calibration, output, record):
    previous = [archive / folder for folder in DEVELOPMENT]
    vet.cohort_ids([*previous, data])
    frozen = verify_frozen(calibration, snapshots)
    if frozen['development_manifests'] != {p.name: vet.cohort_digest(p) for p in previous}:
        raise ValueError('Development manifests do not match calibration')
    record('start_frozen_holdout', 'succeeded', manifest_sha256=vet.cohort_digest(data),
           calibration_sha256=NATIVE.file_sha(calibration))
    rows = trial_rows(data, frozen['parity'], load_catalog(snapshots), record)
    prior = summarize(scored(rows, frozen['prior_rule'], (None, None, None)))
    final = scored(rows, frozen['prior_rule'], frozen['chosen']['rule'])
    report = {**summarize(final), 'before_stellar_vetoes': prior,
              'recovery_gate': NATIVE.TARGET_RECOVERY, 'unresolved_upper_gate': NATIVE.TARGET_ALERT_UPPER,
              'model_hashes': model_hashes(), 'catalog_hashes': checksums(snapshots),
              'manifest_sha256': vet.cohort_digest(data), 'calibration_sha256': NATIVE.file_sha(calibration)}
    write_json(output / 'disposition_trials.json', final)
    csv_output(output / 'tess_strata.csv', BASE.stratify(final))
    write_json(output / 'tess_benchmark.json', report)
    record('disposition_release_gate', 'succeeded', **report)


def candidates(data, snapshots, calibration, gate, output, record):
    frozen = verify_frozen(calibration, snapshots)
    report = json.loads(gate.read_text())
    if (report['model_hashes'] != model_hashes() or report['catalog_hashes'] != checksums(snapshots)
            or report['manifest_sha256'] != vet.cohort_digest(data)
            or report['calibration_sha256'] != NATIVE.file_sha(calibration)):
        raise ValueError('Gate does not match the frozen catalog, code, rules or candidate cohort')
    if (not report['passes_gate'] or report['recovery_fraction'] < NATIVE.TARGET_RECOVERY
            or report['unresolved_upper_95'] >= NATIVE.TARGET_ALERT_UPPER):
        outcome = {'outcome': 'skipped', 'searched': 0, 'reason': 'benchmark_gate_failed'}
    else:
        index = load_catalog(snapshots)
        rows = []
        for star in BASE.load_manifest(data):
            if star['cohort'] != 'candidate':
                continue
            t, y, e, _, _, channels, crowd = vet.read_channels(data, star)
            result = evaluate_one(t-t[0], y, e, channels, crowd, frozen['parity'], float(t[0]),
                                  index.get(star['tic'], ()))
            disposition, reasons = classify(result, frozen['prior_rule'], frozen['chosen']['rule'])
            row = {'tic': star['tic'], 'sector': star['sector'], 'disposition': disposition,
                   'reasons': reasons, 'epoch_btjd': float(t[0] + result['fit']['epoch_offset_days']), **result}
            rows.append(row)
            record('score_reserved_target', 'succeeded', **row)
        write_json(output / 'candidate_scores.json', rows)
        outcome = {'outcome': 'succeeded', 'searched': len(rows),
                   'known_planets': [r for r in rows if r['disposition']=='known_planet'],
                   'unvetted_alerts': [r for r in rows if r['disposition']=='unresolved_alert']}
    write_json(output / 'tess_candidates.json', outcome)
    record('candidate_search_decision', 'succeeded', **outcome)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('acquire', 'develop', 'holdout', 'candidates'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--archive', type=Path, default=Path('/archive'))
    parser.add_argument('--catalog', type=Path, default=Path('/catalog'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--prior', type=Path, default=Path('/prior/vetting_calibration.json'))
    parser.add_argument('--cached', type=Path, default=Path('/cached'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration/disposition_calibration.json'))
    parser.add_argument('--gate', type=Path, default=Path('/gate/tess_benchmark.json'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', f'tess_disposition_{args.stage}') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'acquire':
                old = vet.cohort_ids([args.archive / name for name in DEVELOPMENT])
                record('exclude_prior_targets','succeeded', count=len(old))
                BASE.acquire(args.data, args.output, record, exclude=old)
            elif args.stage == 'develop':
                develop(args.archive, args.catalog, args.prior, args.cached, args.output, record)
            elif args.stage == 'holdout':
                holdout(args.data, args.archive, args.catalog, args.calibration, args.output, record)
            else:
                candidates(args.data, args.catalog, args.calibration, args.gate, args.output, record)
        record('resource_monitor','succeeded', **metrics)


if __name__ == '__main__':
    main()
