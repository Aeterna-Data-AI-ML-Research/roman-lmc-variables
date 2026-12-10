"""Screen independent commissioning footprints on the frozen transit clock."""
import csv
from datetime import datetime
from itertools import chain
import json
from pathlib import Path
import re

import numpy as np

from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_repeat_field import coverage, sample
from roman_repeated_transits import sha

SEED = 731298
PRESCREEN_SEED = 1340298
TRIALS = 65_536
F146 = re.compile(r'\bF146×(\d+)')
FIELDS = {
    'Galactic Bulge': [('J', 1054)],
    'Ecliptic': [('K', 1083)],
    'M13': [('L', 1055)],
    'NGC 6811 and Kepler': [('N', 1043), ('E', 1087)],
    'Euclid Deep Field North': [('N', 1042)],
    'Standard-star programs': [('P', 1009), ('P', 1093)]
}


def read_visits(folder, label, pid):
    with (folder / f'visits_{label}.csv').open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            count = F146.search(row['filters'])
            if row['visit_id'].startswith(f'{pid:05d}') and row['exposure_type'] == 'WFI_IMAGE' and count:
                yield dict(row, dataset=label, count=int(count[1]),
                           utc=datetime.fromisoformat(row['start_utc']).timestamp(),
                           position=np.array([float(row['wfi_cen_ra']), float(row['wfi_cen_dec'])]))


def screen_field(rows, detectors):
    # Grid near every pointing. A coarse nominal search is a triage tool.
    start = rows[0]['utc']
    # Multiple spacings bracket the durations used by these observing patterns.
    spacings = (66., 90., 116.)
    catalog = np.array([r['position'] for r in rows])
    masks = {}
    axis = np.arange(-1_300., 1301., 80.)
    offsets = np.column_stack([a.ravel() for a in np.meshgrid(axis, axis)])
    for origin in np.unique(catalog.round(2), axis=0):
        scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1.])
        near = np.flatnonzero(np.max(abs((catalog-origin)*scale), axis=1) <= 2600.)
        if sum(rows[i]['count'] for i in near) < 15:
            continue
        margins = np.vstack([nominal_margins(rows[i], detectors, offsets, sky_origin=origin,
                                             sky_scale=scale).max(axis=0) for i in near])
        actual = margins >= 38.
        for active in np.unique(actual.T, axis=0):
            indices = tuple(near[active])
            if indices in masks or sum(rows[i]['count'] for i in indices) < 15:
                continue
            clock = np.array([rows[i]['utc'] for i in indices])
            splits = np.split(np.asarray(indices), np.flatnonzero(np.diff(clock) > 6*3600+2400) + 1)
            event_ceiling = sum(min(sum(rows[i]['count'] for i in group)//5,
                                    1+int((rows[group[-1]]['utc']-rows[group[0]]['utc']+2400)/(86400*.8)))
                                for group in splits)
            if event_ceiling >= 3:
                grid_index = np.flatnonzero(np.all(actual == active[:,None], axis=0))[0]
                masks[indices] = (origin + offsets[grid_index] / scale).tolist()

    best = []
    quick = sample(2048, PRESCREEN_SEED)
    finalists = []
    for indices, sky in masks.items():
        # Preserve all visits overlapping this patch. Estimate exposure offsets
        # within visits, then validate finalists with real Level 2 metadata.
        for spacing in spacings:
            clock = sorted(chain.from_iterable(
                ((rows[i]['utc'] - start + 33. + j*spacing)/86400 for j in range(rows[i]['count']))
                for i in indices))
            time = np.asarray(clock)
            n = coverage(time, quick)['all']['three_events']
            finalists.append((n, len(clock), time, spacing, sky, indices))
    # Carry through the strongest cases and the densest plausible clocks even
    # when none of the short preliminary samples hit a rare three-event phase.
    draws = sample(TRIALS, SEED)
    for _, _, time, spacing, sky, indices in sorted(finalists, key=lambda c: c[:2], reverse=True)[:12]:
        result = coverage(time, draws)
        best.append(dict(coverage=result, exposure_spacing_seconds=spacing, sky_deg=sky,
                         visit_ids=[rows[i]['visit_id'] for i in indices]))
    best.sort(key=lambda x: x['coverage']['all']['three_events'], reverse=True)
    return dict(visit_rows=len(rows), geometries_with_three_potential_events=len(masks),
                best_nominal=best[0] if best else None)


def main():
    metadata, output = Path('/metadata'), Path('/output')
    with progress_run(output/'progress.sqlite3', 'roman_depth_independent_coverage') as record:
        with resource_log(output/'coverage_resources.csv', working_set_guard=True) as metrics:
            fields = {}
            detectors = apertures(Path('/siaf.xml'))
            for name, programs in FIELDS.items():
                rows = sorted(chain.from_iterable(read_visits(metadata, *program) for program in programs),
                              key=lambda r: r['utc'])
                result = screen_field(rows, detectors)
                fields[name] = result
                record('screen_independent_nominal_footprints', 'succeeded', field=name,
                       visits=result['visit_rows'], plausible=result['geometries_with_three_potential_events'],
                       best=result['best_nominal'])
            write_json(output/'independent_coverage.json', dict(
                sampled_ephemerides=TRIALS, seed=SEED, nominal_footprint=True, fields=fields,
                visit_sha256={p.name: sha(p) for p in metadata.glob('visits_?.csv')}))
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
