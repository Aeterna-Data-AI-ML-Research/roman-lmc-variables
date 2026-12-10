"""Verify the paired cadence experiment against the archived stars, pixels and trials."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from kepler_native_transits import usable_events
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_cadence import windows
from roman_lmc_repeat_field import sample
from roman_repeat_mask_audit import read_times
from roman_repeated_transits import sha


def read_csv(path):
    with path.open(newline='') as source:
        return list(csv.DictReader(source))


def load(path):
    return json.loads(path.read_text())


def prepare(data, base, previous, output, record):
    old, new = (load(p / 'manifest.json') for p in (base, data))
    if new['parent_manifest_sha256'] != sha(base / 'manifest.json'):
        raise ValueError('Parent manifest changed')
    digests = {r['product']: r['cutout_sha256'] for r in new['verified']}
    if not all(digests.get(r['product']) == r['cutout_sha256'] for r in old['verified']):
        raise ValueError('One or more baseline cutouts changed')
    table = 'lmc_repeat_qualified_fluxes.csv'
    baseline = read_csv(previous / table)
    expanded = {(row['star'], row['visit']): row for row in read_csv(output / table)}
    for row in baseline:
        if expanded.get((row['star'], row['visit'])) != row:
            raise ValueError('Original photometry, mask or target changed in the cadence experiment')
    parent = previous / 'lmc_repeat_mask_audit.json'
    audit = load(parent)
    if audit['qualified_fluxes_sha256'] != sha(previous / table):
        raise ValueError('Baseline mask audit has changed')
    schedule = dict(viable_ephemerides=audit['viable_ephemerides'], draws=audit['draws'],
                    parent_audit_sha256=sha(parent), manifest_sha256=sha(data / 'manifest.json'),
                    qualified_fluxes_sha256=sha(output / table))
    write_json(output / 'paired_schedule.json', schedule)
    record('confirm_original_pixels_flux_masks_and_pairs', 'succeeded', original_rows=len(baseline),
           pairs=sum(map(len, schedule['viable_ephemerides'].values())), original_products=len(old['verified']))


def event_sampling(data, output, regions):
    t, width, masks, _, _ = read_times(data, output)
    values = []
    for star, centers, duration in regions:
        idx = masks[star]
        distance = abs(t[idx, None] - centers)
        fraction = np.clip(((duration + width[idx, None]) / 2 - distance) / width[idx, None], 0, 1)
        values.append(fraction.sum(axis=0))
    values = np.asarray(values)
    return np.median(values, axis=0).tolist()


def confirmed_clock(data, output, draws):
    t, widths, _, _, _ = read_times(data, output)
    return sum(usable_events(t, widths, *truth) >= 3 for truth in zip(*draws, strict=True))


def verify(data, base, previous, output, record):
    manifest = load(data / 'manifest.json')
    preflight = load(output / 'preflight.json')
    if manifest['failed'] or len(manifest['verified']) != len(manifest['requested']):
        raise ValueError('Expanded acquisition incomplete')
    reports = {}
    control_tables = []
    for label, prefix in [('random', 'lmc_repeat'), ('paired', 'lmc_repeat_covered')]:
        name = prefix + '_injected_trials.csv'
        old, new = (read_csv(p / name) for p in (previous, output))
        keys = ('trial', 'star', 'period_days', 'duration_hours', 'epoch_days')
        if len(old) != len(new) or any(any(a[k] != b[k] for k in keys) for a, b in zip(old, new)):
            raise ValueError('The trials differ between cadences')
        report_name = prefix + '_native_transit_report.json'
        report = load(output / report_name)
        original = load(previous / report_name)
        if original['freeze_sha256'] != report['freeze_sha256'] or report['overall']['trials'] != len(new):
            raise ValueError('Frozen benchmark inputs or trial count changed')
        if label == 'paired' and not all(r['usable'] == 'True' for r in new):
            raise ValueError('A previously covered ephemeris lost coverage')
        fields = ['overall', 'duration_30_to_60_minutes', 'duration_60_to_120_minutes']
        if label == 'paired':
            fields += ['above_threshold_with_exact_ephemeris', 'ephemeris_matches']
        reports[label] = {arm: {k: r[k] for k in fields} for arm, r in [('before', original), ('after', report)]}
        if label == 'paired':
            threshold = load(Path('/freeze.json'))['score_threshold']
            for arm, rows in [('before', old), ('after', new)]:
                exact = [float(r['exact_ephemeris_score']) for r in rows if r['exact_ephemeris_score']]
                reports[label][arm]['exact_score_count'] = len(exact)
                reports[label][arm]['median_exact_score'] = float(np.median(exact)) if exact else None
                reports[label][arm]['exact_threshold_count_by_duration'] = [
                    sum(bool(r['exact_ephemeris_score']) and float(r['exact_ephemeris_score']) >= threshold
                        for r in rows if (float(r['duration_hours']) < 1.) == shorter)
                    for shorter in (True, False)]
            fitted = [r for r in new if r['exact_fitted_depth'] and r['exact_control_depth']]
            if fitted:
                reports[label]['after']['median_paired_depth_change'] = float(np.median([
                    float(r['exact_fitted_depth']) - float(r['exact_control_depth']) for r in fitted]))
                reports[label]['after']['median_exact_depth_uncertainty'] = float(np.median([
                    float(r['exact_depth_uncertainty']) for r in fitted]))
        control_tables.append(read_csv(output / (prefix + '_controls.csv')))
    if control_tables[0] != control_tables[1]:
        raise ValueError('Paired and random controls differ')
    def identities(rows):
        return {(r['star'], r['ra'], r['dec']) for r in rows}

    if identities(control_tables[0]) != identities(read_csv(previous / 'lmc_repeat_controls.csv')):
        raise ValueError('Unmodified control cohort changed')
    _, regions = windows(base, previous)
    controls = load(output / 'lmc_repeat_native_transit_report.json')
    clock_draws = sample(preflight['original_clock']['all']['trials'], preflight['validation_seed'])
    actual_clock = {name: confirmed_clock(p, o, clock_draws) for name, p, o in
                    [('before', base, previous), ('after', data, output)]}
    results = dict(actual_three_event_clock=actual_clock, added=preflight['added_visits'], verified=len(manifest['verified']),
                   science_visits=controls['analysis_exposures'], coverage=preflight,
                   median_in_transit_exposure_equivalents_per_original_event={
                       'before': event_sampling(base, previous, regions), 'after': event_sampling(data, output, regions)},
                   trials=reports, controls={k: controls[k] for k in ('controls_searched', 'raw_control_alerts',
                       'raw_alert_upper_95', 'controls_with_fitted_candidate', 'control_alert_stars')})
    write_json(output / 'cadence_comparison.json', results)
    record('verify_paired_cadence_results', 'succeeded', **results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'verify'))
    args = parser.parse_args()
    output = Path('/output')
    with progress_run(output / 'progress.sqlite3', 'cadence_' + args.stage) as record:
        with resource_log(output / (args.stage + '_resources.csv'), working_set_guard=True) as metrics:
            run = prepare if args.stage == 'prepare' else verify
            run(Path('/data'), Path('/base'), Path('/previous'), output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
