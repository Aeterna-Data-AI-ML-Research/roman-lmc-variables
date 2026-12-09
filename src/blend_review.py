"""Inject variability into real pixels and review the isolation-only Roman exclusions."""

import argparse
import csv
import hashlib
import itertools
import json
import math
import signal
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from compare_photometry import read_run
from crowded_psf import PSF_RADIUS, fit_crowded_scene
from photometry_smoke_test import SIZE, build_psf, photon_psf
from progress import progress_run
from real_photometry import (common_neighbors, map_positions, psf_training_stars, read_patch,
                             resource_log, shared_epsf, sources)


AMPLITUDES = (0.10, 0.30)
STAMP_HALF_SIZE = 24
CENTROID_TEST = 0.08
PAIRS = ((0, 1), (0, 2), (1, 2))


@dataclass
class Epoch:
    image: np.ndarray
    error: np.ndarray
    mask: np.ndarray
    positions: np.ndarray
    neighbors: np.ndarray
    injection_psf: object


@dataclass
class Stamp:
    image: np.ndarray
    error: np.ndarray
    mask: np.ndarray
    positions: np.ndarray
    neighbors: np.ndarray
    injection_psf: object

    def fit(self, psf, *, image=None, shift=0.0):
        xy = self.positions.copy()
        xy[0] += [shift, -shift]
        measurement, _ = fit_crowded_scene(self.image if image is None else image, self.error,
                                           self.mask, psf, xy, self.neighbors)
        return measurement


def target_cohort(report, fields):
    reference = np.column_stack((fields['detector_x'][:, 1], fields['detector_y'][:, 1]))
    distances, neighbors = cKDTree(reference).query(reference, k=2)
    flux, error, chi2 = (fields[name] for name in ('flux', 'flux_error', 'reduced_chi2'))
    clean = np.all(np.isfinite(flux) & np.isfinite(error) & (flux > 0) & (error > 0)
                   & (fields['fit_flags'] == 0) & (fields['dq_core'] == 0)
                   & np.isfinite(chi2) & (chi2 < 5), axis=1)
    targets = np.flatnonzero(clean & (distances[:, 1] <= 9))
    expected = report['clean_sources'] - report['isolated_clean_sources']
    if expected != 34 or len(targets) != expected:
        raise ValueError(f'Expected the archived isolation-only cohort of 34, found {len(targets)}')
    return targets, neighbors[:, 1], distances[:, 1]


def prepare(data, report, fields, record):
    if (report['fit_mode'], report['psf_mode'], report['neighbor_mode']) != ('crowded', 'shared', 'common'):
        raise ValueError('The review requires the archived shared-scene fit')
    visits = [entry['visit'] for entry in report['epochs']]
    if [visit[-4:] for visit in visits] != ['2194', '2195', '2196']:
        raise ValueError('The input visits differ from the three approved exposures')
    paths = [data / f'r{visit}_0001_wfi09_f146_cal.asdf' for visit in visits]
    record('verify_inputs', 'started')
    for path in paths:
        with path.open('rb') as stream:
            if hashlib.file_digest(stream, 'sha256').hexdigest() != report['input_sha256'][path.name]:
                raise ValueError(f'Unexpected checksum for {path.name}')
    record('verify_inputs', 'succeeded', visits=visits, hashes=report['input_sha256'])
    origin = np.array(report['patch_origin_xy'])
    with datamodels.open(paths[1]) as model:
        image, _, _, mask, scatter, reference = read_patch(model, origin)
    _, xy = sources(image, mask, scatter)
    positions = xy[np.all((xy > 22) & (xy < SIZE - 22), axis=1)]
    psf, _ = shared_epsf(paths, origin, record)
    neighbors = common_neighbors(paths, origin, reference, positions, record)
    world = reference(*(positions + origin).T)

    epochs = []
    for index, (path, metadata) in enumerate(zip(paths, report['epochs'], strict=True)):
        visit = metadata['visit']
        record('prepare_epoch', 'started', visit=visit)
        with datamodels.open(path) as model:
            image, error, _, mask, scatter, wcs = read_patch(model, origin)
            offset = metadata['offset_xy']
            mapped = map_positions(reference, wcs, positions, origin) + offset
            saved = np.column_stack((fields['detector_x'][:, index], fields['detector_y'][:, index])) - origin
            np.testing.assert_allclose(mapped, saved, rtol=0, atol=1e-6)
            extra = map_positions(reference, wcs, neighbors, origin) + offset
        catalog, detections = sources(image, mask, scatter)
        injection_psf, stars = build_psf(image, mask, catalog, detections,
                                         isolated=psf_training_stars(mask, catalog, detections))
        epochs.append(Epoch(image, error, mask, saved, extra, photon_psf(injection_psf)))
        record('prepare_epoch', 'succeeded', visit=visit, injection_psf_stars=stars)
    return epochs, psf, world


def cutout(epoch, target, neighbor):
    x, y = np.round(epoch.positions[target]).astype(int)
    left, bottom = max(x - STAMP_HALF_SIZE, 0), max(y - STAMP_HALF_SIZE, 0)
    right, top = min(x + STAMP_HALF_SIZE + 1, SIZE), min(y + STAMP_HALF_SIZE + 1, SIZE)
    region = np.s_[bottom:top, left:right]
    window = np.array([left, bottom])
    dimensions = np.array([right - left, top - bottom])
    science = epoch.positions[[target, neighbor]] - window
    other = np.vstack((np.delete(epoch.positions, [target, neighbor], axis=0), epoch.neighbors)) - window
    # Include PSF wings from sources just outside the cutout.
    inside = np.all((other >= -PSF_RADIUS) & (other < dimensions + PSF_RADIUS), axis=1)
    return Stamp(epoch.image[region], epoch.error[region], epoch.mask[region], science, other[inside],
                 epoch.injection_psf)


def scale_flux(flux, error, scale, floor):
    calibrated = np.asarray(flux) / scale
    variance = (np.asarray(error) / scale)**2 + (floor * calibrated)**2
    return calibrated, variance


def pairwise_score(flux, error, scale, floor):
    values, variance = scale_flux(flux, error, scale, floor)
    if not (np.all(np.isfinite(values)) and np.all(np.isfinite(variance) & (variance > 0))):
        return None, None
    scores = [abs(values[a] - values[b]) / math.sqrt(variance[a] + variance[b]) for a, b in PAIRS]
    best = int(np.argmax(scores))
    return float(scores[best]), PAIRS[best]


def signed_event_score(flux, error, epoch, scale, floor):
    values, variance = scale_flux(flux, error, scale, floor)
    if not (np.all(np.isfinite(values)) and np.all(np.isfinite(variance) & (variance > 0))):
        return None
    other = np.arange(3) != epoch
    weights = 1 / variance[other]
    baseline = np.average(values[other], weights=weights)
    return float((values[epoch] - baseline) / math.sqrt(variance[epoch] + 1 / weights.sum()))


def injection_trial(stamp, baseline, baselines, psf, epoch, fraction, sign, scale, floor):
    x, y = stamp.positions[0]
    yy, xx = np.indices(stamp.image.shape)
    # Use a visit-specific empirical profile and a small position offset to avoid exact PSF closure.
    profile = stamp.injection_psf.evaluate(xx, yy, 1, x + CENTROID_TEST, y - CENTROID_TEST)
    support = (np.abs(xx - round(x)) <= PSF_RADIUS) & (np.abs(yy - round(y)) <= PSF_RADIUS)
    profile = np.where(support, np.maximum(profile, 0), 0)
    profile /= profile.sum()
    expected = sign * fraction * baseline['flux_fit'][0]
    simulated = stamp.fit(psf, image=stamp.image + expected * profile)
    measured = simulated['flux_fit'] - baseline['flux_fit']
    fraction_error = abs(measured[0] - expected) / abs(expected)
    leakage = abs(measured[1]) / abs(expected)
    all_flux = [item['flux_fit'][0] for item in baselines]
    all_error = [item['flux_err'][0] for item in baselines]
    baseline_score = signed_event_score(all_flux, all_error, epoch, scale, floor)
    all_flux[epoch], all_error[epoch] = simulated['flux_fit'][0], simulated['flux_err'][0]
    score = signed_event_score(all_flux, all_error, epoch, scale, floor)
    recovered = bool(expected * measured[0] > 0 and fraction_error <= 0.20
                     and leakage <= 0.20 and simulated['flags'][0] == 0)
    return {'amplitude_fraction': fraction, 'event': 'flare' if sign > 0 else 'dip',
            'injected_delta_flux': float(expected), 'recovered_delta_flux': float(measured[0]),
            'neighbor_delta_flux': float(measured[1]), 'fractional_amplitude_error': float(fraction_error),
            'neighbor_leakage_fraction': float(leakage), 'baseline_signed_score': baseline_score,
            'injected_signed_score': score, 'recovered': recovered,
            'detected_at_5sigma': bool(score is not None and sign * score >= 5
                                      and baseline_score is not None and abs(baseline_score) < 5)}


def summarize_injections(injections):
    groups = []
    for amplitude, event in itertools.product(AMPLITUDES, ('flare', 'dip')):
        trials = [r for r in injections if r['amplitude_fraction'] == amplitude and r['event'] == event]
        groups.append({'amplitude_fraction': amplitude, 'event': event, 'trials': len(trials),
                       'recovered': sum(r['recovered'] for r in trials),
                       'detected_at_5sigma': sum(r['detected_at_5sigma'] for r in trials),
                       'recovered_and_detected': sum(r['recovered'] and r['detected_at_5sigma'] for r in trials),
                       'median_amplitude_error': float(np.median([r['fractional_amplitude_error'] for r in trials])),
                       'max_neighbor_leakage': max(r['neighbor_leakage_fraction'] for r in trials)})
    return groups


def finite(value):
    return float(value) if value is not None and np.isfinite(value) else None


def review_source(target, neighbor, distance, stamps, baselines, fields, world, psf, scale, floor):
    production, pair = pairwise_score(fields['flux'][target], fields['flux_error'][target], scale, floor)
    local_flux = [item['flux_fit'][0] for item in baselines]
    local_error = [item['flux_err'][0] for item in baselines]
    local, local_pair = pairwise_score(local_flux, local_error, scale, floor)
    neighbor_flux = [item['flux_fit'][1] for item in baselines]
    neighbor_error = [item['flux_err'][1] for item in baselines]
    neighbor_score, neighbor_pair = pairwise_score(neighbor_flux, neighbor_error, scale, floor)
    shifted_scores = []
    for shift in (-CENTROID_TEST, CENTROID_TEST):
        shifted = [stamp.fit(psf, shift=shift) for stamp in stamps]
        score, _ = pairwise_score([fit['flux_fit'][0] for fit in shifted],
                                  [fit['flux_err'][0] for fit in shifted], scale, floor)
        shifted_scores.append(score)
    local_chi2 = [finite(item['reduced_chi2'][0]) for item in baselines]
    local_flags = [int(item['flags'][0]) for item in baselines]
    candidate = bool(production is not None and production >= 5 and local is not None and local >= 5
                     and local_pair == pair and (neighbor_score is None or neighbor_score < 5
                                                 or neighbor_pair != pair)
                     and all(score is not None and score >= 5 for score in shifted_scores)
                     and all(chi2 is not None and chi2 < 5 for chi2 in local_chi2) and not any(local_flags))
    if candidate:
        disposition = 'preliminary excursion'
    elif max(score for score in (production, local) if score is not None) < 5:
        disposition = 'below 5σ in production and local fits'
    else:
        disposition = 'fails blend or fit robustness checks'
    return {'source_id': int(target + 1), 'neighbor_id': int(neighbor + 1),
            'separation_px': float(distance), 'ra_deg': float(world[0][target]),
            'dec_deg': float(world[1][target]), 'production_score': production, 'production_pair': pair,
            'local_score': local, 'local_pair': local_pair, 'nearest_neighbor_score': neighbor_score,
            'nearest_neighbor_pair': neighbor_pair, 'shifted_local_scores': shifted_scores,
            'production_flux': fields['flux'][target].tolist(), 'local_flux': [finite(v) for v in local_flux],
            'local_flux_error': [finite(v) for v in local_error], 'local_reduced_chi2': local_chi2,
            'local_fit_flags': local_flags, 'candidate': candidate, 'disposition': disposition}


def write_outputs(directory, stem, rows, summary, text):
    with TemporaryDirectory(dir=directory, prefix='.report-') as folder:
        folder = Path(folder)
        with (folder / f'{stem}.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        (folder / f'{stem}.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
        (folder / 'SUMMARY.md').write_text(text)
        for name in (f'{stem}.csv', f'{stem}.json', 'SUMMARY.md'):
            (folder / name).replace(directory / name)


def run(args, record, resource):
    report, keys, fields = read_run(args.previous)
    if [int(key[0]) for key in keys[::3]] != list(range(1, report['detected_sources'] + 1)):
        raise ValueError('Archived source IDs are not consecutive')
    targets, neighbors, distances = target_cohort(report, fields)
    record('select_isolation_only_cohort', 'succeeded', sources=[int(i + 1) for i in targets])
    epochs, psf, world = prepare(args.data, report, fields, record)
    scale, floor = np.asarray(report['relative_epoch_scale']), report['fractional_repeatability_floor']
    visits = [item['visit'] for item in report['epochs']]
    prepared = []
    injections = []
    with progress_run(args.simulation_output / 'progress.sqlite3', 'blended_variability_injections') as sim:
        sim('injection_plan', 'succeeded', sources=len(targets), visits=visits, amplitudes=AMPLITUDES,
            profile='visit-specific empirical PSF', centroid_offset_px=CENTROID_TEST)
        for target in targets:
            neighbor = neighbors[target]
            stamps = [cutout(epoch, target, neighbor) for epoch in epochs]
            baselines = [stamp.fit(psf) for stamp in stamps]
            prepared.append((target, neighbor, stamps, baselines))
            trials = []
            for epoch, (stamp, baseline) in enumerate(zip(stamps, baselines, strict=True)):
                for amplitude, sign in itertools.product(AMPLITUDES, (1, -1)):
                    result = injection_trial(stamp, baseline, baselines, psf, epoch, amplitude, sign, scale, floor)
                    trials.append({'source_id': int(target + 1), 'neighbor_id': int(neighbor + 1),
                                   'separation_px': float(distances[target]), 'visit': visits[epoch], **result})
            injections.extend(trials)
            sim('injection_source', 'succeeded', source_id=int(target + 1), trials=trials)
        groups = summarize_injections(injections)
        text = ('# Blended variability injection test\n\n'
                'Added one flare or dip at a time to native pixels from the three real visits. '
                'The injected PSF was fit per visit and offset by 0.08 pixels in each axis. '
                'The refits used the shared PSF, unchanged masks, and existing variance. '
                'No shot noise was added to injected flux. Each local cutout contains the target and its modeled neighbors.\n\n'
                '| Amplitude | Shape | Trials | Recovered | Detected at 5σ | Both |\n'
                '| --- | --- | ---: | ---: | ---: | ---: |\n' + '\n'.join(
                    f'| {row["amplitude_fraction"]:.0%} | {row["event"]} | {row["trials"]} | '
                    f'{row["recovered"]} | {row["detected_at_5sigma"]} | {row["recovered_and_detected"]} |'
                    for row in groups) + '\n\n'
                'Recovery requires the correct sign, amplitude error of at most 20%, nearest-neighbor '
                'leakage of at most 20%, and a valid fit. Detection is a signed five-sigma change '
                'from the other two visits using the archived calibration and scatter floor.\n')
        write_outputs(args.simulation_output, 'injections', injections, {'groups': groups}, text)
        sim('write_injection_report', 'succeeded', groups=groups)

    record('review_blends', 'started', sources=len(targets))
    reviews = []
    for target, neighbor, stamps, baselines in prepared:
        row = review_source(target, neighbor, distances[target], stamps, baselines, fields, world, psf, scale, floor)
        reviews.append(row)
        record('source_review', 'succeeded', **row)
    reviews.sort(key=lambda row: row['production_score'], reverse=True)
    record('review_blends', 'succeeded', reviewed=len(reviews))
    top = reviews[0]
    candidates = [row['source_id'] for row in reviews if row['candidate']]
    summary = {'reviewed': len(reviews), 'candidate_ids': candidates, 'highest_production_score': top['production_score'],
               'highest_production_source': top['source_id'], 'visits': visits, 'resources': resource.copy()}
    text = (f'# Review of the 34 isolation-only sources\n\n'
            f'Found **{len(candidates)} preliminary candidates** among {len(reviews)} sources. '
            f'The largest corrected production score was {top["production_score"]:.2f}σ '
            f'for source {top["source_id"]}. All positions and fluxes in `review.csv` refer to the same '
            'three WFI09/F146 visits.\n\n'
            'Each source was refit jointly with neighbors in a native-pixel cutout. The review compared '
            'the production and local scores, checked the nearest neighbor for a coincident '
            'excursion, and repeated the local fit after moving the target by ±0.08 pixels in each axis. '
            'A candidate needs a consistent five-sigma event and acceptable local fit across the checks. '
            'Three visits spanning under four minutes cannot establish variability.\n\n'
            '[Per-source review](review.csv) · [SQLite stage log](progress.sqlite3) · [Resources](resources.csv)\n')
    write_outputs(args.output, 'review', reviews, summary, text)
    record('write_review_report', 'succeeded', **summary)
    print(f'{len(injections)} injection trials, {len(reviews)} real sources reviewed, {len(candidates)} preliminary candidates')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--simulation-output', type=Path, default=Path('/simulation-output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop_work)
    with progress_run(args.output / 'progress.sqlite3', 'review_blended_sources') as record:
        record('resource_monitor', 'started')
        with resource_log(args.output / 'resources.csv') as resources:
            run(args, record, resources)
        record('resource_monitor', 'succeeded', **resources)


def stop_work(*_):
    raise InterruptedError('Blend review was stopped')


if __name__ == '__main__':
    main()
