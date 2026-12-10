"""Screen public Roman visit schedules before downloading a transit holdout field."""

import argparse
import csv
from collections import defaultdict
from datetime import datetime
import json
from pathlib import Path
import re

import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_repeated_transits import DEPTH, DURATIONS, SHORT_PERIOD, sha


TRIALS = 65_536
SEED = 81210
FILTER_COUNT = re.compile(r'\bF146×(\d+)')
SECONDS_PER_DAY = 86_400

# Keep separate sky regions apart, while allowing overlap everywhere within each
# entry. Combined fields are optimistic even where their true footprints differ.
FIELDS = {
    'Orion': ('C:1083',),
    'Kepler tiling': ('E:1087',),
    'Gum 31': ('F:1059',),
    'Fornax A': ('F:1060',),
    'Abell 3128': ('F:1061',),
    'Galactic Bulge': ('J:1054',),
    'Ecliptic field': ('K:1083',),
    'M13': ('L:1055',),
    'LMC': ('M:1018',),
    'Euclid Deep Field North calibration': ('N:1042',),
    'NGC 6811 calibration': ('N:1043',),
    'Kepler tiling and NGC 6811 calibration': ('E:1087', 'N:1043'),
    'Standard-star fields': ('P:1009', 'P:1093'),
    'LMC calibration': ('Q:1006',),
    'LMC and LMC calibration': ('M:1018', 'Q:1006'),
}


def visit_windows(directory):
    visits = defaultdict(lambda: defaultdict(list))
    paths = sorted(directory.glob('visits_?.csv'))
    if {p.stem[-1] for p in paths} != set('ABCDEFGHIJKLMNOPQR'):
        raise ValueError('Expected every public commissioning visit list from A through R')
    for path in paths:
        dataset = path.stem[-1]
        with path.open(encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                count = FILTER_COUNT.search(row['filters'])
                if row['exposure_type'] != 'WFI_IMAGE' or count is None:
                    continue
                program = int(row['visit_id'][:5])
                start = datetime.fromisoformat(row['start_utc']).timestamp() / SECONDS_PER_DAY
                visits[f'{dataset}:{program}'][row['car_execution']].append((start, int(count[1])))

    windows = defaultdict(list)
    for observation, executions in visits.items():
        for execution, rows in sorted(executions.items()):
            first, last = min(rows)[0], max(rows)[0]
            # Two hours covers a deliberately generous tail for multi-exposure
            # visits. In M/Q every F146 visit is a single 60–66 s exposure.
            tail_hours = {'E': .15, 'M': 2 / 60, 'Q': 2 / 60}.get(observation[0], 2.)
            windows[observation].append({
                'execution': execution, 'start_unix_days': first,
                'end_unix_days': last + tail_hours / 24,
                'f146_visits': len(rows), 'listed_f146_exposures': sum(count for _, count in rows),
            })
    expected = {key for keys in FIELDS.values() for key in keys}
    if set(windows) != expected:
        raise ValueError(f'Public F146 program list changed: {sorted(expected.symmetric_difference(windows))}')
    return windows, {p.name: sha(p) for p in paths}


def possible_events(windows, period, phase, duration):
    """Count centers in generous windows, allowing baselines to bridge short gaps."""
    first = windows[0][0]
    original = np.zeros(len(period), dtype=int)
    gap_counts = np.zeros(len(period), dtype=int)
    previous_stop = first
    normalized_phase = phase * period
    for start, stop in windows:
        start, stop = start - first, stop - first
        gap_stop = start
        previous_stop_relative = previous_stop - first
        if gap_stop > previous_stop_relative:
            # Each event baseline extends 1.5 durations to either side.
            across = (gap_stop - previous_stop_relative) <= 3 * duration
            before_gap = np.floor((previous_stop_relative - normalized_phase) / period)
            before_window = np.ceil((gap_stop - normalized_phase) / period) - 1
            gap_counts += across * np.maximum(0, before_window - before_gap).astype(int)
        left = np.ceil((start - normalized_phase) / period)
        right = np.floor((stop - normalized_phase) / period)
        original += np.maximum(0, right - left + 1).astype(int)
        previous_stop = stop + first
    return original + gap_counts


def summarize(name, windows, period, phase, duration, minimum):
    merged = []
    for start, stop in sorted((r['start_unix_days'], r['end_unix_days']) for r in windows):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], stop))
        else:
            merged.append((start, stop))
    events = possible_events(merged, period, phase, duration)
    covered = events >= minimum
    short = duration < 1 / 24
    return {
        'field': name, 'f146_visits': sum(r['f146_visits'] for r in windows),
        'listed_f146_exposures': sum(r['listed_f146_exposures'] for r in windows),
        'optimistic_windows': len(merged), 'span_days': merged[-1][1] - merged[0][0],
        'max_possible_events_seen': int(events.max()),
        'all': {'trials': len(events), 'three_possible_events': int(covered.sum())},
        'duration_under_1h': {'trials': int(short.sum()), 'three_possible_events': int((covered & short).sum())},
        'duration_at_least_1h': {'trials': int((~short).sum()),
                                 'three_possible_events': int((covered & ~short).sum())},
    }


def audit(metadata, freeze_path, calibration_path, output, record):
    freeze = json.loads(freeze_path.read_text())
    calibration = json.loads(calibration_path.read_text())
    search = Path(__file__).with_name('roman_repeated_transits.py')
    if (sha(search) != freeze['search_source_sha256'] or sha(calibration_path) != freeze['calibration_sha256']
            or list(SHORT_PERIOD) != freeze['period_days'] or DEPTH != freeze['injected_depth']
            or calibration[freeze['calibration_arm']]['threshold'] != freeze['score_threshold']):
        raise ValueError('The search or calibration differs from the frozen configuration')
    record('verify_search_freeze', 'succeeded', freeze_sha256=sha(freeze_path), threshold=freeze['score_threshold'])
    windows, digests = visit_windows(metadata)
    record('read_official_visit_metadata', 'succeeded', files=digests)
    rng = np.random.default_rng(SEED)
    period = np.exp(rng.uniform(*np.log(SHORT_PERIOD), TRIALS))
    phase = rng.random(TRIALS)
    duration = np.exp(rng.uniform(*np.log(DURATIONS[[0, -1]]), TRIALS))
    findings = []
    for field, keys in FIELDS.items():
        rows = [row for key in keys for row in windows[key]]
        result = summarize(field, rows, period, phase, duration, freeze['minimum_usable_events'])
        findings.append(result)
        record('screen_visit_coverage', 'succeeded', **result)
    write_json(output / 'roman_repeat_coverage.json', {
        'coverage_only': True, 'recovery_measured': False, 'false_alerts_measured': False,
        'freeze_sha256': sha(freeze_path), 'visit_lists_sha256': digests, 'trial_seed': SEED,
        'assumption': 'Continuous common-footprint coverage within each padded execution window. '
                      'No pixel masks, sampling losses, or event baseline requirements are applied.',
        'execution_windows': windows, 'fields': findings,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path('/metadata'))
    parser.add_argument('--freeze', type=Path, default=Path('/freeze.json'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration.json'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    with progress_run(args.output / 'progress.sqlite3', 'roman_repeat_coverage') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            audit(args.metadata, args.freeze, args.calibration, args.output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
