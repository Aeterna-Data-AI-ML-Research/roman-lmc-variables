"""Measure aperture depth response on disjoint Roman development stars."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import signal

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
import roman_dense_photometry as dense
from roman_dense_cutouts import REFERENCE_VISIT, existing_products, sha
from roman_depth_precision import cut_stamp
from roman_precision_followup import CUT, ORIGIN, PATCH, read_rows
from roman_repeated_transits import DEPTH, EXPOSURE, fit_events, overlap
from roman_visit_precision import aperture, differential
from validate_source import csv_output

RADII = (3., 4.25)
CENTERS_MINUTES = (35, 55, 75, 95, 115)
DURATIONS_MINUTES = (30, 45, 60)
TARGET = .00115
SPLIT_SEED = 81941
PERIOD = 2.  # Days. A single transit falls in the observed sequence.


def cohort(ids, groups, isolated, brightness):
    candidates = np.r_[groups[3], groups[4][groups[4] < isolated]]
    assert len(np.unique(candidates)) == len(candidates)
    candidates = candidates[np.argsort(-brightness[candidates], kind='stable')]
    rng = np.random.default_rng(SPLIT_SEED)
    split = {}
    for i in range(0, len(candidates), 2):
        pair = rng.permutation(candidates[i:i+2])
        split[int(ids[pair[0]])] = 'calibration'
        if len(pair) == 2:
            split[int(ids[pair[1]])] = 'held_out'
    return candidates, split


def measure(data, archive, manifest, record):
    rows, seconds = read_rows(data, manifest, 2*CUT, record)
    widths = np.array([row['exposure_seconds'] for row in rows]) / 86400
    time = (seconds-seconds[0])/86400 + widths/2
    product = existing_products(archive)[REFERENCE_VISIT]['path']
    with datamodels.open(archive/product) as model:
        ref = model.meta.wcs
    xy, ids, _, groups, isolated, brightness = dense.reference_catalog(archive, ref, PATCH, record,
                                                                         patch_origin=ORIGIN)
    targets, split = cohort(ids, groups, isolated, brightness)
    if len(targets) < 20:
        raise ValueError('Insufficient isolated stars for the fixed calibration and evaluation split')
    ensemble = groups[2]
    record('lock_brightness_balanced_star_split', 'succeeded', seed=SPLIT_SEED, stars=split,
           reference_path=product, input_sha256=sha(manifest))
    fit, truth = dense.independent_psfs(data, rows[:CUT], ref, PATCH, xy, ids, groups, record)
    schedule = [(c/1440, d/1440) for d in DURATIONS_MINUTES for c in CENTERS_MINUTES]
    fractions = np.array([overlap(time, PERIOD, center, duration, widths) for center, duration in schedule])
    raw = np.full((len(RADII), len(rows), len(ids), 3), np.nan)
    deltas = np.full((len(RADII), len(schedule), len(rows), len(ids)), np.nan)
    for i, row in enumerate(rows):
        frame, wcs, bounds, _ = dense.load_patch(data/row['cutout'], PATCH)
        _, catalog, _, _, _ = dense.geometry(frame, bounds, ref, wcs, xy, ids)
        fixed = catalog[ids]
        for j in np.r_[ensemble, targets]:
            for m, radius in enumerate(RADII):
                raw[m, i, j] = aperture(frame, fixed[j], fit, radius)
            rate, _, response = raw[1, i, j]
            if j in ensemble or not (rate > 0 and response > 0):
                continue
            stamp, center = cut_stamp(frame, fixed[j])
            y, x = np.indices(stamp[0].shape)
            offset = .06 if i%2 else -.06
            template = np.maximum(truth.evaluate(x, y, 1., center[0]+offset, center[1]-offset), 0.)
            if template.sum() <= 0:
                continue
            model = np.where(stamp[3], 0., template/template.sum() * DEPTH * rate/response)
            for k in np.flatnonzero(fractions[:, i] > 0):
                image = stamp[0] - model*fractions[k, i]
                for m, radius in enumerate(RADII):
                    modified = aperture((image, *stamp[1:]), center, fit, radius)[0]
                    if np.isfinite(modified):
                        deltas[m, k, i, j] = modified - raw[m, i, j, 0]
        if (i+1) % 12 == 0:
            record('measure_and_inject_holdout_apertures', 'succeeded', visits=i+1)
    output = []
    for m, radius in enumerate(RADII):
        flux, error, _ = differential(raw[m], ensemble, np.arange(CUT), True)
        for j in targets:
            star = int(ids[j])
            f, e = flux[:, j], error[:, j]
            usable = np.isfinite(f) & (f > 0) & np.isfinite(e) & (e > 0)
            for k, (center, duration) in enumerate(schedule):
                take = usable & (np.isfinite(deltas[m,k,:,j]) | (fractions[k] == 0))
                t = time[take]
                in_transit = float(fractions[k,take].sum())
                result = dict(star=star, split=split[star], radius=radius, trial=k,
                              duration_minutes=DURATIONS_MINUTES[k//len(CENTERS_MINUTES)],
                              center_minutes=CENTERS_MINUTES[k%len(CENTERS_MINUTES)],
                              usable_visits=int(take.sum()), in_transit_equivalents=in_transit,
                              control_depth=None, injection_depth=None, response=None, formal_error=None)
                if len(t) < 5 or in_transit < .65 * duration / np.median(np.diff(time)):
                    output.append(result)
                    continue
                scale = np.median(f[take])
                delta = np.nan_to_num(deltas[m,k,take,j]) * f[take] / raw[m,take,j,0]
                _, before, _ = fit_events(t, f[take]/scale, e[take]/scale, PERIOD, center, duration, EXPOSURE)
                _, after, uncertainty = fit_events(t, (f[take]+delta)/scale, e[take]/scale,
                                                     PERIOD, center, duration, EXPOSURE)
                if len(after) == len(before) == 1:
                    result.update(control_depth=float(before[0]), injection_depth=float(after[0]),
                                  response=float((after[0]-before[0])/DEPTH), formal_error=float(uncertainty[0]))
                output.append(result)
    return output, split


def summarize(rows, split):
    response = {}
    for radius in RADII:
        for duration in DURATIONS_MINUTES:
            vals = [r['response'] for r in rows if r['radius'] == radius and r['duration_minutes'] == duration
                    and r['split'] == 'calibration' and r['response'] is not None]
            if not vals or np.median(vals) <= 0:
                raise ValueError('No positive depth response available to calibrate')
            response[radius, duration] = float(np.median(vals))

    # Use identical star/event pairs for the primary comparison.
    counts = {}
    for r in rows:
        r['training_response'] = response[r['radius'], r['duration_minutes']]
        key = r['star'], r['trial']
        counts[key] = counts.get(key, 0) + (r['response'] is not None)
    for r in rows:
        r['common'] = counts[r['star'], r['trial']] == len(RADII)
        r['corrected_formal_error'] = (r['formal_error']/r['training_response']
                                       if r['formal_error'] is not None else None)
    table = {}
    for radius in RADII:
        table[str(radius)] = {}
        for duration in DURATIONS_MINUTES:
            item = table[str(radius)][str(duration)] = {}
            for label in ('calibration','held_out'):
                trials = [r for r in rows if r['split'] == label and r['radius'] == radius
                          and r['duration_minutes'] == duration]
                common = [r for r in trials if r['common']]
                errors = []
                rms = []
                for star, role in split.items():
                    if role != label:
                        continue
                    usable = [r for r in common if r['star'] == star]
                    if not usable:
                        continue
                    errors.append(np.median([r['corrected_formal_error'] for r in usable]))
                    rms.append(np.sqrt(np.mean([(r['control_depth']/r['training_response'])**2 for r in usable])))
                item[label] = dict(scheduled=len(trials), covered=sum(r['response'] is not None for r in trials),
                                   paired=len(common), paired_stars=len(errors),
                                   training_response=response[radius, duration],
                                   median_corrected_depth=float(DEPTH*np.median(
                                       [r['response']/r['training_response'] for r in common])) if common else None,
                                   median_star_formal_error=float(np.median(errors)) if errors else None,
                                   median_star_control_rms=float(np.median(rms)) if rms else None,
                                   stars_meeting_empirical_target=sum(float(x) <= TARGET for x in rms),
                                   stars_meeting_formal_and_empirical_target=sum(
                                       max(float(e), float(s)) <= TARGET for e, s in zip(errors, rms, strict=True)))
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=Path('/manifest.json'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    output = Path('/output')
    with progress_run(output/'progress.sqlite3', 'roman_aperture_holdout') as record:
        with resource_log(output/'holdout_resources.csv', working_set_guard=True) as metrics:
            rows, split = measure(Path('/dense'), Path('/archive'), args.manifest, record)
            summary = summarize(rows, split)
            csv_output(output/'aperture_holdout_trials.csv', rows)
            result = dict(exposures=2*CUT, events_per_trial=1, target=TARGET, stars=split, methods=summary)
            write_json(output/'aperture_holdout_report.json', result)
            record('score_held_out_depth_precision', 'succeeded', **result)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
