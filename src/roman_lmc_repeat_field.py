"""Screen a fresh LMC overlap in visit clocks and headers before acquiring pixels."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime
import json
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from kepler_overlap_cutouts import (PATCH_HALF, acquire, apertures, basename, nominal_margins,
                                   patch_margin, probe)
from progress import progress_run
from real_photometry import resource_log
from roman_repeated_transits import DURATIONS, SHORT_PERIOD, sha


ORIGIN = np.array([80.37, -69.54])
SCALE = 3600 * np.array([np.cos(np.deg2rad(ORIGIN[1])), 1.])
DESIGN_TRIALS = 40_000
VALIDATION_TRIALS = 65_536
DESIGN_SEED = 104318
VALIDATION_SEED = 915620
EXPOSURE = 66 / 86400
SCIENCE_BUDGET = 96
TRIALS = 20_000


def clock_rows(metadata):
    out = []
    for label in 'QM':
        with (metadata / f'visits_{label}.csv').open(encoding='utf-8-sig', newline='') as source:
            for row in csv.DictReader(source):
                if row['exposure_type'] != 'WFI_IMAGE' or row['filters'] != 'F146×1':
                    continue
                ra, dec = (float(row[key]) for key in ('wfi_cen_ra', 'wfi_cen_dec'))
                if np.linalg.norm((np.array([ra, dec]) - ORIGIN) * SCALE) > 1600:
                    continue
                out.append(dict(row, dataset=label, t=datetime.fromisoformat(row['start_utc']).timestamp() / 86400))
    return sorted(out, key=lambda row: row['t'])


def sample(size, seed):
    rng = np.random.default_rng(seed)
    periods = np.exp(rng.uniform(*np.log(SHORT_PERIOD), size))
    durations = np.exp(rng.uniform(*np.log(DURATIONS[[0, -1]]), size))
    return periods, rng.random(size) * periods, durations


def good_events(t, draws):
    period, phase, duration = draws
    cycles = np.arange(int(t[-1] / SHORT_PERIOD[0]) + 1)
    center = phase[:, None] + period[:, None] * cycles
    half = duration[:, None] / 2
    low = center - half
    high = center + half
    left = np.searchsorted(t, center - 3 * half)
    before = np.searchsorted(t, low - EXPOSURE / 2, side='right')
    after = np.searchsorted(t, high + EXPOSURE / 2)
    right = np.searchsorted(t, center + 3 * half, side='right')
    start = np.searchsorted(t, low + EXPOSURE / 2)
    stop = np.searchsorted(t, high - EXPOSURE / 2, side='right')
    li, ri = np.clip(start - 1, 0, len(t) - 1), np.clip(stop, 0, len(t) - 1)
    lo = np.clip((duration[:, None] + EXPOSURE) / 2 - abs(center - t[li]), 0, EXPOSURE) / EXPOSURE
    hi = np.clip((duration[:, None] + EXPOSURE) / 2 - abs(center - t[ri]), 0, EXPOSURE) / EXPOSURE
    fraction = np.maximum(stop - start, 0) + np.where(start > 0, lo, 0)
    fraction += np.where((stop < len(t)) & ((ri != li) | (start == 0)), hi, 0)
    good = (before - left >= 2) & (right - after >= 2) & (fraction >= .75)
    return center, good


def coverage(t, draws):
    _, good = good_events(t, draws)
    count = good.sum(axis=1)
    duration = draws[2]
    return {name: {'trials': int(mask.sum()), 'three_events': int((mask & (count >= 3)).sum())}
            for name, mask in (('all', np.ones(len(duration), bool)), ('under_60_minutes', duration < 1 / 24),
                               ('60_minutes_or_longer', duration >= 1 / 24))}


def design(t, budget, draws):
    centers, good = good_events(t, draws)
    possible = good.sum(axis=1) >= 3
    if not possible.any():
        raise ValueError('The real visit clock has no possible repeated transit in the design draw')
    mask = good[possible]
    center = centers[possible]
    width = draws[2][possible, None] * 1.5
    left = np.searchsorted(t, (center - width)[mask])
    right = np.searchsorted(t, (center + width)[mask], side='right')
    weight = np.zeros(len(t) + 1, dtype=int)
    np.add.at(weight, left, 1)
    np.add.at(weight, right, -1)
    support = np.cumsum(weight[:-1])
    conditional = tuple(values[possible] for values in draws)
    q1, q2, early, late = np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .25) + 1)
    blocks = (np.r_[q1, q2], early, late)
    choices = []
    for minutes in (6, 8, 10, 12, 14, 16):
        for offset in (0., .33, .67):
            bins = np.floor(t * 1440 / minutes + offset).astype(int)
            grids = [np.array([max(block[bins[block] == group], key=lambda i: support[i])
                               for group in np.unique(bins[block])]) for block in blocks]
            for q_limit, early_limit in ((13, 23), (17, 27), (20, 32), (23, 35)):
                limits = (q_limit, early_limit, budget - q_limit - early_limit)
                selected = np.sort(np.concatenate([
                    grid[np.argsort(-support[grid], kind='stable')[:limit]]
                    for grid, limit in zip(grids, limits, strict=True)]))
                _, sample_good = good_events(t[selected], conditional)
                choices.append((int((sample_good.sum(axis=1) >= 3).sum()), len(selected), selected))
    return max(choices, key=lambda item: item[:2])[2].tolist()


def patch_choice(rows, detector_model, time, draws):
    t = np.array([r['t'] for r in rows])
    visits = np.split(np.arange(len(rows)), np.flatnonzero(np.diff(t) > .25) + 1)
    axis = np.arange(-850., 851., 30.)
    grid = np.column_stack([v.ravel() for v in np.meshgrid(axis, axis)])
    names = np.array(list(detector_model))
    masks, by_visit = [], {}
    detectors = np.full((len(rows), len(grid)), '', dtype='<U5')
    all_margins = np.zeros((len(rows), len(grid)))
    _, full_good = good_events(time, draws)
    possible = full_good.sum(axis=1) >= 3
    conditional = tuple(values[possible] for values in draws)
    for block in visits:
        values = [rows[i] for i in block]
        row = values[len(values) // 2]
        if row['dataset'] == 'M':
            margins = nominal_margins(row, detector_model, grid, sky_origin=ORIGIN, sky_scale=SCALE)
            margins[names == 'WFI09'] = -np.inf
            masks.append(margins.max(axis=0))
            detectors[block] = names[margins.argmax(axis=0)]
            all_margins[block] = margins.max(axis=0)
        else:
            for i in block:
                margins = nominal_margins(rows[i], detector_model, grid, sky_origin=ORIGIN, sky_scale=SCALE)
                detectors[i] = names[margins.argmax(axis=0)]
                all_margins[i] = margins.max(axis=0)
    common = np.min(masks, axis=0)
    defensible = []
    for i in np.flatnonzero(common >= 78):
        usable = all_margins[:, i] >= 55
        if any(np.count_nonzero(usable[block]) < 5 for block in visits):
            continue
        _, good = good_events(time[usable], conditional)
        defensible.append((int((good.sum(axis=1) >= 3).sum()), int(usable.sum()), float(common[i]), int(i)))
    if not defensible:
        raise ValueError('No fresh non-WFI09 patch covers all four visit groups')
    best = max(defensible)[-1]
    keep = np.flatnonzero(all_margins[:, best] >= 55)
    sky = (ORIGIN + grid[best] / SCALE).tolist()
    return sky, detectors[keep, best], keep


def plan(metadata, siaf_path, data, record):
    rows = clock_rows(metadata)
    t = np.array([row['t'] for row in rows])
    t -= t[0] - EXPOSURE / 2
    draws = sample(DESIGN_TRIALS, DESIGN_SEED)
    sky, detector, keep = patch_choice(rows, apertures(siaf_path), t, draws)
    t = t[keep]
    rows = [rows[i] for i in keep]
    blocks = np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > .25) + 1)
    validation = sample(VALIDATION_TRIALS, VALIDATION_SEED)
    full = coverage(t, validation)
    indices = design(t, SCIENCE_BUDGET, draws)
    scheduled = coverage(t[indices], validation)
    record('screen_before_pixel_download', 'succeeded', sky_deg=sky, blocks=[len(b) for b in blocks],
           full_clock=full, proposed_science_clock=scheduled, proposed_science_visits=len(indices))
    if scheduled['all']['three_events'] == 0:
        raise ValueError('No independently sampled triple-transit coverage on the proposed clock')

    reserves = [i for i in blocks[-1] if i not in indices][-4:]
    if len(reserves) != 4:
        raise ValueError('Need four distinct qualification visits outside the science set')
    chosen = sorted(indices + reserves)
    headers = data / 'headers'
    headers.mkdir(exist_ok=True)
    probes = []
    for block in blocks:
        subset = [int(i) for i in block if i in chosen]
        if subset:
            probes.extend(subset if rows[block[0]]['dataset'] == 'Q'
                          else sorted({subset[0], subset[len(subset) // 2], subset[-1]}))
    rejected = set()
    with ThreadPoolExecutor(max_workers=4) as workers:
        jobs = [(rows[i], detector[i]) for i in probes]
        for i, (row, label, wcs, failure) in zip(probes, workers.map(lambda item: probe(item, headers), jobs), strict=True):
            margin = float(patch_margin(wcs, sky)) if wcs is not None else None
            if margin is None or not np.isfinite(margin) or margin < PATCH_HALF:
                rejected.add(i)
                record('exclude_failed_overlap_header', 'succeeded', visit=row['visit_id'], detector=label,
                       failure=failure or 'WCS excludes the patch', margin=margin)
            else:
                record('verify_planned_overlap_header', 'succeeded', visit=row['visit_id'], detector=label, margin=margin)
    indices = [i for i in indices if i not in rejected]
    scheduled = coverage(t[indices], validation)
    record('rescreen_verified_clock', 'succeeded', coverage=scheduled, retained_science_visits=len(indices))
    if scheduled['all']['three_events'] == 0:
        raise ValueError('The header-checked clock lost all repeated-transit coverage')
    selection = []
    for i in chosen:
        if i in rejected:
            continue
        row = rows[i]
        selection.append(dict(visit=row['visit_id'], detector=detector[i], exposure=1, dataset=row['dataset'],
                              execution=row['car_execution'], product=basename(row['visit_id'], detector[i], 1)))
    result = dict(sky_deg=sky, half_patch_pixels=PATCH_HALF, requested=selection,
                  qualification_visits=[rows[i]['visit_id'] for i in reserves],
                  siaf_sha256=sha(siaf_path), trials=TRIALS, coverage_full_clock=full,
                  coverage_independent_screen=scheduled, coverage_validation_seed=VALIDATION_SEED,
                  dataset_labels=['M', 'Q'])
    write_json(data / 'selection.json', result)
    record('freeze_verified_lmc_overlap', 'succeeded', exposures=dict(Counter(r['dataset'] for r in selection)),
           devices=sorted({r['detector'] for r in selection}), verified_headers=len(probes) - len(rejected))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path('/metadata'))
    parser.add_argument('--siaf', type=Path, default=Path('/siaf.xml'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--logs', type=Path, default=Path('/logs'))
    parser.add_argument('--acquire', action='store_true')
    args = parser.parse_args()
    path = args.data / 'selection.json'
    with progress_run(args.logs / 'progress.sqlite3', 'lmc_repeated_field') as record:
        with resource_log(args.logs / ('lmc_acquisition_resources.csv' if args.acquire else 'lmc_screen_resources.csv'),
                          working_set_guard=True) as metrics:
            selection = json.loads(path.read_text()) if path.exists() else plan(args.metadata, args.siaf, args.data, record)
            if args.acquire:
                acquire(selection, args.data, record, workers_count=3)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
