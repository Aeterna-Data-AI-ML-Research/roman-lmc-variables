"""Find independent ephemerides with three events after native photometry masks."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import json
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from kepler_native_transits import usable_events
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_repeat_field import good_events, sample
from roman_repeated_transits import sha


SEED = 680013
CHUNKS = 32
CHUNK_SIZE = 16_384


def read_times(data, output):
    path = data / 'manifest.json'
    manifest = json.loads(path.read_text())
    originals = manifest['verified']
    refs = set(manifest['qualification_visits'])
    origin = datetime.fromisoformat(originals[0]['utc']).timestamp()
    science = [row for row in originals if row['visit'] not in refs]
    widths = np.array([row['exposure_seconds'] for row in science]) / 86400
    times = (np.array([datetime.fromisoformat(row['utc']).timestamp() for row in science]) - origin) / 86400 + widths / 2
    visits = {row['visit']: idx for idx, row in enumerate(science)}
    by_star = defaultdict(list)
    flux_path = output / 'lmc_repeat_qualified_fluxes.csv'
    with flux_path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['visit'] not in visits or not row['calibrated_flux'] or not row['calibrated_error']:
                continue
            if float(row['calibrated_flux']) > 0 and float(row['calibrated_error']) > 0:
                by_star[int(row['star'])].append(visits[row['visit']])
    return times, widths, by_star, sha(path), sha(flux_path)


def audit(data, output, record):
    t, widths, by_star, manifest_sha, flux_sha = read_times(data, output)
    metrics = {star: Counter() for star in by_star}
    eligible = {star: [] for star in by_star}
    whole_clock = 0
    for iteration in range(CHUNKS):
        draws = sample(CHUNK_SIZE, SEED + iteration)
        _, screened = good_events(t, draws)
        for i in np.flatnonzero(screened.sum(axis=1) >= 3):
            truth = tuple(values[i] for values in draws)
            if usable_events(t, widths, *truth) < 3:
                continue
            whole_clock += 1
            for star, indices in by_star.items():
                count = usable_events(t[indices], widths[indices], *truth)
                metrics[star][count] += 1
                if count >= 3:
                    eligible[star].append(dict(zip(('p', 'epoch', 'duration'), map(float, truth), strict=True)))
        if (iteration + 1) % 8 == 0:
            record('sample_masked_native_coverage', 'succeeded', draws=(iteration + 1) * CHUNK_SIZE,
                   full_clock=whole_clock)
    report = {'draws': CHUNKS * CHUNK_SIZE, 'full_clock_covered': whole_clock,
              'star_event_counts': metrics, 'viable_ephemerides': eligible,
              'manifest_sha256': manifest_sha, 'qualified_fluxes_sha256': flux_sha}
    write_json(output / 'lmc_repeat_mask_audit.json', report)
    record('report_masked_native_coverage', 'succeeded', draws=report['draws'], full_clock=whole_clock,
           star_events=metrics, eligible_ephemerides=sum(map(len, eligible.values())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    with progress_run(args.output / 'progress.sqlite3', 'roman_repeat_mask_audit') as record:
        with resource_log(args.output / 'mask_audit_resources.csv', working_set_guard=True) as metrics:
            audit(args.data, args.output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
