"""Fill the archived three-event LMC windows using visit times and actual WCS."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
import json
from pathlib import Path
import time

import numpy as np

from expanded_sample import write_json
from kepler_overlap_cutouts import (PATCH_HALF, acquire, apertures, basename, nominal_margins,
                                   patch_margin, read_header)
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_repeat_field import ORIGIN, SCALE, clock_rows, coverage, sample
from roman_repeat_mask_audit import read_times
from roman_repeated_transits import sha


def windows(data, previous):
    t, widths, masks, manifest_hash, flux_hash = read_times(data, previous)
    audit = json.loads((previous / 'lmc_repeat_mask_audit.json').read_text())
    if (audit['manifest_sha256'], audit['qualified_fluxes_sha256']) != (manifest_hash, flux_hash):
        raise ValueError('Previous coverage audit does not match the archived measurements')
    regions = []
    for star, entries in audit['viable_ephemerides'].items():
        keep = masks[int(star)]
        for entry in entries:
            period, epoch, duration = (entry[k] for k in ('p', 'epoch', 'duration'))
            centers = []
            for c in np.arange(epoch, t[-1] + period, period):
                dt = t[keep] - c
                h = duration / 2
                inside = np.abs(dt) <= 3 * h
                frac = np.clip((h + widths[keep] / 2 - abs(dt)) / widths[keep], 0, 1)
                if (((dt < -h) & inside & (frac == 0)).sum() >= 2
                        and ((dt > h) & inside & (frac == 0)).sum() >= 2
                        and frac[inside].sum() >= .75):
                    centers.append(c)
            if len(centers) != 3:
                raise ValueError('Archived three-event mask changed')
            regions.append((int(star), centers, duration))
    return t, regions


def membership(t, regions):
    hits = np.zeros((len(t), 3), dtype=bool)
    for _, centers, duration in regions:
        hits |= np.abs(t[:, None] - centers) <= 1.5 * duration
    return hits


def plan(base, previous, data, output, record):
    manifest = json.loads((base / 'manifest.json').read_text())
    original = {row['visit'] for row in manifest['verified']}
    origin = datetime.fromisoformat(manifest['verified'][0]['utc']).timestamp() / 86400
    t, regions = windows(base, previous)
    sky = manifest['sky_deg']
    grid = (np.asarray([sky]) - ORIGIN) * SCALE
    detectors = apertures(Path('/siaf.xml'))
    names = list(detectors)
    widths = {label: np.median([r['exposure_seconds'] for r in manifest['verified'] if r['dataset'] == label])
              for label in manifest['dataset_labels']}
    rows = [row for row in clock_rows(Path('/metadata')) if row['visit_id'] not in original]
    mid = np.asarray([r['t'] - origin + widths[r['dataset']] / 172800 for r in rows])
    hits = membership(mid, regions)
    candidates = []
    for i in np.flatnonzero(hits.any(axis=1)):
        row = rows[i]
        margins = nominal_margins(row, detectors, grid, sky_origin=ORIGIN, sky_scale=SCALE)[:, 0]
        detector = names[np.argmax(margins)]
        if max(margins) < 0:
            continue
        visit = row['visit_id']
        candidates.append((dict(visit=visit, detector=detector, dataset=row['dataset'], exposure=1,
                                product=basename(visit, detector, 1), execution=row['car_execution']),
                           mid[i], hits[i]))
    if not candidates:
        raise ValueError('No unused visits in the archived event windows')
    record('screen_archive_times_before_headers', 'succeeded', matched_pairs=len(regions),
           unused_candidates=len(candidates))
    headers = data / 'headers'
    headers.mkdir(exist_ok=True)

    def check(item):
        row = item[0]
        for attempt in range(3):
            try:
                wcs = read_header(row['product'], headers)
                return float(patch_margin(wcs, sky))
            except (ValueError, OSError, RuntimeError):
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)

    accepted = []
    with ThreadPoolExecutor(max_workers=4) as workers:
        for candidate, margin in zip(candidates, workers.map(check, candidates), strict=True):
            row = candidate[0]
            valid = np.isfinite(margin) and margin > PATCH_HALF
            record('screen_product_wcs', 'succeeded', product=row['product'], covers=bool(valid),
                   margin_pixels=margin if np.isfinite(margin) else None)
            if valid:
                accepted.append(candidate)
    added = np.array([item[1] for item in accepted])
    group = np.asarray([item[2] for item in accepted])
    # Use a new random clock sample independently of the archived design ephemerides.
    draws = sample(65536, 731298)
    old_counts = membership(t, regions).sum(axis=0)
    report = dict(paired_trials=len(regions), baseline_science_visits=len(t),
                  new_header_checked=len(candidates), added_visits=len(accepted),
                  previous_window_visits=old_counts.tolist(), extra_window_visits=group.sum(axis=0).tolist(),
                  validation_seed=731298, original_clock=coverage(t, draws),
                  expanded_clock=coverage(np.sort(np.r_[t, added]), draws),
                  selection_basis='union of the three original complete-event windows with both shoulders')
    if not group.any(axis=0).all():
        raise ValueError('At least one event window has no new coverage')
    write_json(output / 'preflight.json', report)
    requested = manifest['requested'] + [item[0] for item in accepted]
    selection = {k: manifest[k] for k in ('sky_deg','half_patch_pixels','qualification_visits',
                                          'trials','dataset_labels','siaf_sha256')}
    selection.update(requested=requested, reference_products=[r['product'] for r in manifest['verified']],
                     parent_manifest_sha256=sha(base / 'manifest.json'),
                     timing_origin_utc=manifest['verified'][0]['utc'])
    write_json(data / 'selection.json', selection)
    record('freeze_cadence_before_pixel_download', 'succeeded', **report)
    print(json.dumps(report), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('screen', 'acquire'))
    args = parser.parse_args()
    data, output = Path('/data'), Path('/output')
    with progress_run(output / 'progress.sqlite3', 'lmc_cadence_' + args.stage) as record:
        with resource_log(output / (args.stage + '_resources.csv'), working_set_guard=True) as metrics:
            if args.stage == 'screen':
                plan(Path('/base'), Path('/previous'), data, output, record)
            else:
                selection = json.loads((data / 'selection.json').read_text())
                preflight = json.loads((output / 'preflight.json').read_text())
                if len(selection['requested']) != len(selection['reference_products']) + preflight['added_visits']:
                    raise ValueError('Inconsistent preflight and acquisition plan')
                path = data / 'manifest.json'
                manifest = json.loads(path.read_text()) if path.exists() else {}
                cached = (manifest.get('complete') and not manifest.get('failed') and
                          all(manifest.get(k) == v for k, v in selection.items()) and
                          {r['product'] for r in manifest['verified']} ==
                          {r['product'] for r in selection['requested']})
                if cached:
                    for row in manifest['verified']:
                        if sha(data / row['product']) != row['cutout_sha256']:
                            raise ValueError(f"Corrupt cached cutout {row['product']}")
                    record('verify_completed_acquisition', 'succeeded', products=len(manifest['verified']))
                else:
                    manifest = acquire(selection, data, record, workers_count=3)
                if manifest['failed'] or len(manifest['verified']) != len(selection['requested']):
                    raise ValueError('Some scheduled cutouts still need retry')
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
