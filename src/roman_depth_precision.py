"""Test repeated-event depth precision on the previously examined LMC development field."""
from collections import defaultdict
from datetime import datetime
import json
from pathlib import Path
import signal

import numpy as np

from expanded_sample import stop, write_json
from kepler_native_transits import (configuration, frame_at, lmc_differential, source_cohorts,
                                    registered_centers, usable_events)
from progress import progress_run
from real_photometry import resource_log
from roman_dense_photometry import fit_rate, median_epsf, psf_samples
from roman_repeated_transits import DEPTH, EXPOSURE, combine, fit_events, overlap, sha
from roman_visit_precision import aperture, differential
from validate_source import csv_output

GOAL = .00127
METHODS = ('aperture_4p25', 'weighted_4p25', 'weighted_3p0', 'weighted_psf')


def extract(method, frame, center, psf, i):
    if method == 'weighted_psf':
        return fit_rate(frame, center, (), psf, psf, i)
    return aperture(frame, center, psf, 3. if method == 'weighted_3p0' else 4.25)


def event_fit(t, y, error, truth):
    _, depth, uncertainty = fit_events(t, y, error, *truth, EXPOSURE)
    return combine(depth, uncertainty) if len(depth) >= 3 else (None, None)


def cut_stamp(frame, center):
    x, y = np.rint(center).astype(int)
    bounds = np.s_[y-11:y+12, x-11:x+12]
    return (*[a[bounds].copy() for a in frame[:4]], frame[4]), center - [x-11, y-11]


def prepare_profiles(data, visits, sky, trainers, references, record):
    stamps = defaultdict(list)
    geometry = []
    for i, row in enumerate(visits):
        frame, wcs = frame_at(data, row)
        predicted, tracked, _ = registered_centers(frame, wcs, row, sky)
        geometry.append(predicted)
        if row['product'] in references:
            for j in trainers:
                sample = psf_samples(frame, tracked[j]) if np.isfinite(tracked[j]).all() else None
                if sample is not None:
                    stamps[configuration(row)].append((j, sample))
        if (i+1) % 24 == 0 or i+1 == len(visits):
            record('register_development_frames', 'succeeded', visits=i+1, total=len(visits))

    models = []
    for suffix, cohort in (('baseline', trainers), ('fit', trainers[::2]), ('inject', trainers[1::2])):
        keep = set(cohort)
        profiles = {}
        for key in sorted({configuration(row) for row in visits}):
            groups = [[key], [k for k in stamps if k[0] == key[0]], list(stamps)]
            for group in groups:
                entries = [(j, x) for k in group for j, x in stamps[k] if j in keep]
                stars = {j for j, _ in entries}
                if len(entries) >= 25 and len(stars) >= 5:
                    break
            profiles[key] = median_epsf([x for _, x in entries], stars, record, '/'.join((*key, suffix)))
        models.append(profiles)
    return geometry, models


def evaluate(data, archive, output, record):
    manifest_path = data / 'manifest.json'
    parent_path = archive / 'paired_schedule.json'
    manifest = json.loads(manifest_path.read_text())
    previous = json.loads(parent_path.read_text())
    if previous['manifest_sha256'] != sha(manifest_path):
        raise ValueError('The registered development schedule does not match the native pixels')
    visits = manifest['verified']
    for row in visits:
        if sha(data / row['product']) != row['cutout_sha256']:
            raise ValueError(f"Corrupt development cutout {row['product']}")
    pairs = [(int(star), entry['p'], entry['epoch'], entry['duration'])
             for star, entries in previous['viable_ephemerides'].items() for entry in entries]
    record('verify_development_inputs', 'succeeded', cutouts=len(visits), pairs=len(pairs),
           manifest_sha256=sha(manifest_path), schedule_sha256=sha(parent_path))
    references = set(manifest['reference_products'])
    ref = next(r for r in reversed(visits) if r['visit'] in manifest['qualification_visits'])
    sky, _, trainers, comparison, _ = source_cohorts(data, ref, 'lmc_repeat')
    geometry, (baseline_profiles, profiles, truth_profiles) = prepare_profiles(
        data, visits, sky, trainers, references, record)
    targets = sorted({star for star, *_ in pairs})
    wanted = np.r_[targets, comparison]
    target_map = {star: i for i, star in enumerate(targets)}
    ensemble = np.arange(len(targets), len(wanted))
    times = np.array([datetime.fromisoformat(row['utc']).timestamp() / 86400 for row in visits])
    times -= datetime.fromisoformat(manifest['timing_origin_utc']).timestamp() / 86400
    widths = np.array([row['exposure_seconds'] for row in visits]) / 86400
    times += widths / 2
    science = np.array([row['visit'] not in manifest['qualification_visits'] for row in visits])
    calibration = np.flatnonzero([row['dataset'] == 'M' and row['product'] in references for row in visits])
    amplitudes = np.array([overlap(times, p, epoch, duration, widths) for _, p, epoch, duration in pairs])
    raw = np.full((len(METHODS), len(visits), len(wanted), 3), np.nan)
    changes = np.full((len(METHODS), len(pairs), len(visits)), np.nan)
    for i, visit in enumerate(visits):
        frame, _ = frame_at(data, visit)
        key = configuration(visit)
        baseline, psf, truth = baseline_profiles[key], profiles[key], truth_profiles[key]
        for j, star in enumerate(wanted):
            center = geometry[i][star]
            if not np.isfinite(center).all():
                continue
            raw[0, i, j] = aperture(frame, center, baseline, 4.25)
            raw[1, i, j] = raw[0, i, j]
            raw[2, i, j] = aperture(frame, center, psf, 3.)
            raw[3, i, j] = extract(METHODS[3], frame, center, psf, i)
            if star not in target_map or not science[i]:
                continue
            selected = [(k, f) for k, ((sid, *_), f) in enumerate(zip(pairs, amplitudes[:, i], strict=True))
                        if sid == star and f > 0.]
            rate, _, response = raw[0, i, j]
            if not selected or not (rate > 0 and response > 0):
                continue
            stamp, xy = cut_stamp(frame, center)
            y, x = np.indices(stamp[0].shape)
            shift = .06 if i % 2 else -.06
            model = np.maximum(truth.evaluate(x, y, 1., xy[0]+shift, xy[1]-shift), 0.)
            total = model.sum()
            if total <= 0:
                continue
            signal = np.where(stamp[3], 0., model / total) * (DEPTH * rate / response)
            for k, f in selected:
                injected = (stamp[0] - f * signal, *stamp[1:])
                for m, label in enumerate(METHODS):
                    fit = baseline if m < 2 else psf
                    modified = extract(label, injected, xy, fit, i)[0]
                    if np.isfinite(modified):
                        changes[m, k, i] = modified - raw[m, i, j, 0]
        if (i+1) % 12 == 0 or i+1 == len(visits):
            record('extract_and_inject_development_pixels', 'succeeded', visits=i+1, total=len(visits))

    rows = []
    for m, label in enumerate(METHODS):
        signal, error = (lmc_differential(raw[m], ensemble, calibration) if m == 0
                         else differential(raw[m], ensemble, calibration, True)[:2])
        for k, (star, *truth) in enumerate(pairs):
            j = target_map[star]
            f, s = signal[:, j], error[:, j]
            valid = science & (f > 0) & np.isfinite(f) & (s > 0) & np.isfinite(s)
            valid &= np.isfinite(changes[m, k]) | (amplitudes[k] == 0)
            t, w = times[valid], widths[valid]
            events = usable_events(t, w, *truth) if len(t) else 0
            row = dict(method=label, trial=k, star=star, events=events, duration_minutes=truth[-1]*1440,
                       control_depth=None, injected_depth=None, response_depth=None, fitted_uncertainty=None,
                       reaches_goal=False)
            if events >= 3:
                norm = np.median(f[valid])
                delta = np.nan_to_num(changes[m, k, valid]) * f[valid] / raw[m, valid, j, 0]
                control, _ = event_fit(t, f[valid]/norm, s[valid]/norm, truth)
                injected, uncertainty = event_fit(t, (f[valid]+delta)/norm, s[valid]/norm, truth)
                if injected is not None and control is not None:
                    row.update(control_depth=control, injected_depth=injected, response_depth=injected-control,
                               fitted_uncertainty=uncertainty, reaches_goal=bool(uncertainty <= GOAL))
            rows.append(row)
    report = {}
    for label in METHODS:
        cohort = [r for r in rows if r['method'] == label]
        metrics = {}
        for star in [*targets, 'all']:
            scheduled = [r for r in cohort if star == 'all' or r['star'] == star]
            fitted = [r for r in scheduled if r['fitted_uncertainty'] is not None]
            quant = lambda key: np.array([r[key] for r in fitted])
            metrics[str(star)] = dict(
                scheduled=len(scheduled), fitted=len(fitted), meets_formal_target=sum(r['reaches_goal'] for r in fitted),
                median_uncertainty=float(np.median(quant('fitted_uncertainty'))) if fitted else None,
                median_response=float(np.median(quant('response_depth'))) if fitted else None,
                unmodified_depth_rms=float(np.sqrt(np.mean(quant('control_depth')**2))) if fitted else None)
        report[label] = metrics
    csv_output(output / 'development_depth_trials.csv', rows)
    write_json(output / 'development_depth_report.json', dict(
        target=GOAL, repeated_development_pairs=len(pairs), stars=targets,
        native_injection=True, formal_error_and_control_rms_share_phases=True, methods=report))
    record('compare_development_depth_precision', 'succeeded', target=GOAL, methods=report)


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, stop)
    output = Path('/output')
    with progress_run(output/'progress.sqlite3', 'roman_depth_precision_development') as record:
        with resource_log(output/'development_resources.csv', working_set_guard=True) as metrics:
            evaluate(Path('/data'), Path('/cadence'), output, record)
        record('resource_monitor', 'succeeded', **metrics)
