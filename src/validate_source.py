"""Compare blend hypotheses on held-out Roman pixels and test the 33-visit cadence."""

import argparse
import csv
import itertools
import json
import signal
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from roman_datamodels import datamodels
from scipy.linalg import lstsq
from scipy.spatial import cKDTree
from scipy.stats import chi2

from crowded_psf import PSF_RADIUS, scene_matrix
from expanded_followup import load_archive
from expanded_photometry import (SIZE, common_catalog, fit_block_models, locate_patch, read_frame,
                                 sources, to_epoch)
from expanded_sample import stop, write_json
from photometry_smoke_test import photon_psf
from progress import progress_run
from real_photometry import footprints, resource_log


FOLDS = 5
HALF = 23
HEIGHT = 2 * HALF + 1
GAIN = 1.67  # Representative IPC-corrected electrons per DN from the Roman ETC.
AMPLITUDES = (0.10, 0.20, 0.30)
CLASSES = ('pulsation', 'eclipse', 'flare')
HYPOTHESES = {'constant': (False, False), 'target_variable': (True, False),
              'neighbor_variable': (False, True), 'both_variable': (True, True)}


def csv_output(path, rows, *, fields=None):
    with TemporaryDirectory(dir=path.parent, prefix='.validation-') as temp:
        staged = Path(temp) / path.name
        with staged.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if fields is None else fields)
            writer.writeheader()
            writer.writerows(rows)
        staged.replace(path)


def sites_for_injections(positions, ref_flux, primary):
    sites = [{'ids': primary, 'group': '1272_blend'}]
    distances, indexes = cKDTree(positions).query(positions, k=2)
    used = set(primary)
    for low, high in ((2, 4), (4, 6), (6, 9)):
        for group in ('similar', 'unequal'):
            prospects = []
            for i in np.flatnonzero((distances[:, 1] >= low) & (distances[:, 1] < high)):
                j = indexes[i, 1]
                flux = ref_flux[[i, j]]
                if i + 1 in used or j + 1 in used or not np.all(np.isfinite(flux) & (flux > 12)):
                    continue
                ratio = float(flux.max() / flux.min())
                if (ratio < 1.7 if group == 'similar' else 2.5 <= ratio <= 7):
                    prospects.append((abs(float(flux.min()) - 40), int(i) + 1, int(j) + 1))
            if prospects:
                _, i, j = min(prospects)
                used.update((i, j))
                sites.append({'ids': (i, j), 'group': f'{low}-{high}px_{group}'})
    for site in sites:
        i, j = (key - 1 for key in site['ids'])
        site['separation_px'] = float(np.linalg.norm(positions[i] - positions[j]))
        site['neighbor_to_target_flux'] = float(ref_flux[j] / ref_flux[i])
    return sites


def profile_fit(target, nuisance, data):
    """Profile sky and other stars out of the two-star weighted fit."""
    response = np.column_stack((data, target))
    coefficients = lstsq(nuisance, response, cond=1e-9, lapack_driver='gelsy')[0]
    profiled = response - nuisance @ coefficients
    stamp = profiled[:, 1:]
    normal = stamp.T @ stamp
    inverse = np.linalg.inv(normal)
    return normal, stamp.T @ profiled[:, 0], coefficients, inverse @ stamp.T, inverse


def make_cutout(frame, xy, extras, psf, inject_psf, scale, exposure, epoch_number, *,
                folds=False, native_samples=False):
    image, error, dq, mask, _ = frame
    center = np.round(xy[:2].mean(axis=0)).astype(int)
    left, bottom = (center - HALF).tolist()
    right, top = (center + HALF + 1).tolist()
    if left < 0 or bottom < 0 or right > image.shape[1] or top > image.shape[0]:
        raise ValueError('Validation stamp crosses the native window')
    region = np.s_[bottom:top, left:right]
    shift = np.array([left, bottom])
    near = np.vstack((xy[2:], extras)) - shift
    radius = getattr(psf, 'fit_radius', PSF_RADIUS)
    inside = np.all((near >= -radius) & (near < HEIGHT + radius), axis=1)
    centers = xy[:2] - shift
    if hasattr(psf, 'shifted'):
        psf = psf.shifted(shift)
    matrix = scene_matrix((HEIGHT, HEIGHT), np.vstack((centers, near[inside])), psf).toarray()
    good = ~mask[region].ravel()
    sig = error[region].ravel()[good] / scale
    weights = 1 / sig
    model = matrix[good] * weights[:, None]
    data = image[region].ravel()[good] * weights / scale
    target, nuisance = model[:, :2], model[:, 2:]
    normal, rhs, coefficients, influence, covariance = profile_fit(target, nuisance, data)
    flux = np.linalg.solve(normal, rhs)
    residual = data - target @ flux - nuisance @ (coefficients[:, 0] - coefficients[:, 1:] @ flux)
    yy, xx = np.indices((HEIGHT, HEIGHT))
    focus = np.array([((xx-x)**2 + (yy-y)**2 <= 4**2).ravel()[good] for x, y in centers])
    pixel_chi2 = np.array([np.mean(residual[in_core]**2) for in_core in focus])
    pixel_dq = footprints(dq[region], centers)
    stamp = {'flux': flux, 'error': np.sqrt(np.diag(covariance)), 'pixel_chi2': pixel_chi2,
             'dq': pixel_dq}
    if native_samples:
        stamp.update(native_rates=image[region].ravel()[good] / scale,
                     native_region=(left, bottom, right, top), native_mask=good)
    if inject_psf is not None:
        sign = 1 if epoch_number % 2 == 0 else -1
        injected = []
        for x, y in centers:
            template = inject_psf.evaluate(xx, yy, 1, x + sign*0.08, y - sign*0.08)
            template = np.maximum(template, 0)
            injected.append((template / template.sum()).ravel()[good])
        stamp.update(influence=influence * weights[None, :], profiles=np.array(injected),
                     normalized_electrons_per_rate=GAIN * exposure * scale)
    if folds:
        # Each native pixel is withheld once. All amplitudes are inferred from training pixels.
        index = ((xx + 2 * yy) % FOLDS).ravel()[good]
        stamp['folds'] = []
        for fold in range(FOLDS):
            training = index != fold
            test = (index == fold) & np.any(focus, axis=0)
            h, v, nuisance_fit, _, _ = profile_fit(target[training], nuisance[training], data[training])
            stamp['folds'].append((h, v, target[test], nuisance[test], nuisance_fit, data[test]))
    return stamp


def four_models(stamps, blocks, output, record):
    rows = []
    for name, variable in HYPOTHESES.items():
        for fold in range(FOLDS):
            keys = [[(star, epoch if variable[star] else block) for star in range(2)]
                    for epoch, block in enumerate(blocks)]
            unique = {key: j for j, key in enumerate(sorted({k for pair in keys for k in pair}))}
            normal = np.zeros((len(unique), len(unique)))
            rhs = np.zeros(len(unique))
            indices = [[unique[k] for k in pair] for pair in keys]
            for stamp, ix in zip(stamps, indices, strict=True):
                h, v, *_ = stamp['folds'][fold]
                normal[np.ix_(ix, ix)] += h
                rhs[ix] += v
            amplitudes = np.linalg.solve(normal, rhs)
            for epoch, (stamp, ix, block) in enumerate(zip(stamps, indices, blocks, strict=True)):
                _, _, target, nuisance, fit, data = stamp['folds'][fold]
                flux = amplitudes[ix]
                prediction = target @ flux + nuisance @ (fit[:, 0] - fit[:, 1:] @ flux)
                rows.append({'model': name, 'fold': fold, 'epoch': epoch, 'block': int(block),
                             'test_pixels': len(data), 'weighted_squared_error': float(np.sum((data-prediction)**2))})
        record('pixel_model', 'succeeded', model=name, folds=FOLDS, epochs=len(stamps))
    metrics = {}
    for name in HYPOTHESES:
        by_block = {}
        for block in (1, 2):
            parts = [r for r in rows if r['model'] == name and r['block'] == block]
            by_block[str(block)] = sum(r['weighted_squared_error'] for r in parts) / sum(r['test_pixels'] for r in parts)
        metrics[name] = by_block
    csv_output(output / 'heldout_pixels.csv', rows)
    write_json(output / 'heldout_models.json', metrics)
    record('compare_pixel_models', 'succeeded', weighted_rms_squared=metrics)
    return metrics


def eligible_stars(core_ok, blocks, minimum=22, min_per_block=7):
    return [bool(good.sum() >= minimum and all((good & (blocks == b)).sum() >= min_per_block
                                             for b in np.unique(blocks)))
            for good in core_ok.T]


def temporal_screen(values, errors, core_ok, blocks, floors, eligible):
    flags = []
    for star in range(2):
        good = core_ok[:, star]
        if not eligible[star]:
            flags.append(False)
            continue
        z = []
        for b in np.unique(blocks):
            use = good & (blocks == b)
            f = values[use, star]
            variance = errors[use, star]**2 + (floors[str(b)] * np.abs(f))**2
            weights = 1 / variance
            z.extend((f - np.average(f, weights=weights)) / np.sqrt(variance))
        z = np.asarray(z)
        flags.append(bool(chi2.sf(np.sum(z**2), len(z)-len(np.unique(blocks))) < 0.01/416
                          and (np.abs(z) >= 3).sum() >= 2))
    return flags


def curve(kind, phase, times, blocks):
    hour = (times-times[0]) / 3600
    if kind == 'pulsation':
        return np.sin(2*np.pi*(hour/3.5 + phase))
    if kind == 'eclipse':
        orbital_phase = (hour/3.5 + phase + 0.5) % 1 - 0.5
        return -(np.abs(orbital_phase) < 0.075).astype(float)
    observed_blocks = np.unique(blocks)
    block = observed_blocks[min(int(len(observed_blocks)*phase), len(observed_blocks)-1)]
    window = hour[blocks == block]
    fractional = (len(observed_blocks)*phase) % 1
    onset = window.min() + fractional * np.ptp(window)
    dt = hour - onset
    return np.exp(-np.maximum(dt, 0)/0.65) * (dt >= 0) * (blocks == block)


def cadence_experiment(sites, all_stamps, times, blocks, floors, output, record, *, min_visits=22,
                       min_per_block=7, injection_flux_baselines=None):
    rng = np.random.default_rng(1018)
    rows, controls = [], []
    for site_index, (site, stamps) in enumerate(zip(sites, all_stamps, strict=True)):
        flux = np.array([stamp['flux'] for stamp in stamps])
        local_chi2 = np.array([stamp['pixel_chi2'] for stamp in stamps])
        # Preserve real epoch-to-epoch image-fit residuals. Remove the pre-existing
        # variability of each component with a centered three-visit running median.
        # Thus the null checks condition on the residuals of this decomposition.
        background = flux.copy()
        for b in np.unique(blocks):
            indices = np.flatnonzero(blocks == b)
            for j, epoch in enumerate(indices):
                background[epoch] = np.median(flux[indices[max(0, j-1):j+2]], axis=0)
        baseline = np.vstack([np.median(flux[blocks == b], axis=0) for b in blocks])
        if injection_flux_baselines is None:
            injection_baseline = baseline
        else:
            injection_baseline = np.asarray(injection_flux_baselines[site_index])
            if injection_baseline.shape != baseline.shape:
                raise ValueError('Shared injection baseline does not match the visit grid')
        values = baseline + flux - background
        errors = np.array([stamp['error'] for stamp in stamps]) * np.sqrt(np.maximum(local_chi2, 1))
        good = (np.array([stamp['dq'] for stamp in stamps]) == 0) & (local_chi2 < 40) & (flux > 0)
        eligible = eligible_stars(good, blocks, min_visits, min_per_block)
        passed = temporal_screen(values, errors, good, blocks, floors, eligible)
        controls.append({'ids': site['ids'], 'flagged': passed, 'eligible': eligible,
                         'usable': good.sum(axis=0).tolist()})
        for star, kind, amplitude, phase in itertools.product(range(2), CLASSES, AMPLITUDES, np.arange(8)/8):
            template = curve(kind, phase, times, blocks)
            expected = amplitude * injection_baseline[:, star] * template
            simulated = values.copy()
            for epoch, stamp in enumerate(stamps):
                if expected[epoch] == 0:
                    continue
                rate = expected[epoch] * stamp['profiles'][star]
                factor = stamp['normalized_electrons_per_rate']
                if expected[epoch] > 0:
                    electrons = rate * factor
                    rate = rng.poisson(electrons) / factor
                simulated[epoch] += stamp['influence'] @ rate
            detected = temporal_screen(simulated, errors, good, blocks, floors, eligible)
            observed = good[:, star] & (np.abs(template) > 0.01)
            denom = np.dot(expected[observed], expected[observed])
            ratio = (float(np.dot((simulated-values)[observed, star], expected[observed]) / denom)
                     if denom > 0 else None)
            rows.append({'target_id': site['ids'][star], 'other_id': site['ids'][1-star],
                         'blend_group': site['group'], 'separation_px': site['separation_px'],
                         'kind': kind, 'amplitude': amplitude, 'phase': float(phase),
                         'visits_with_signal': int(observed.sum()), 'measured_to_injected': ratio,
                         'amplitude_recovered': bool(ratio is not None and abs(ratio-1) <= .20),
                         'correct_only': detected[star] and not detected[1-star],
                         'quiet_eligible_pair': all(eligible) and not any(passed),
                         'other_flagged': detected[1-star], 'injected_flagged': detected[star],
                         'both_flagged': all(detected), 'other_only': detected[1-star] and not detected[star],
                         'pair_usable_visits': good.sum(axis=0).tolist()})
        record('injection_site', 'succeeded', site=site, trials=2*len(CLASSES)*len(AMPLITUDES)*8,
               null_flags=passed)
    groups = []
    for kind, amp in itertools.product(CLASSES, AMPLITUDES):
        group = [row for row in rows if row['kind'] == kind and row['amplitude'] == amp]
        quiet = [row for row in group if row['quiet_eligible_pair']]
        groups.append({'kind': kind, 'amplitude': amp, 'trials': len(group),
                       **{key: sum(r[key] for r in group) for key in
                          ('amplitude_recovered', 'correct_only', 'other_flagged', 'other_only', 'both_flagged')},
                       'missed_by_cadence': sum(r['visits_with_signal'] == 0 for r in group),
                       'quiet_eligible_pair_trials': len(quiet),
                       'quiet_eligible_pair_correct_only': sum(r['correct_only'] for r in quiet),
                       'quiet_eligible_pair_other_flagged': sum(r['other_flagged'] for r in quiet)})
    csv_output(output / 'cadence_injections.csv', rows)
    report = {'sites': sites, 'controls': controls, 'groups': groups, 'trials': len(rows),
              'nominal_gain_e_per_dn': GAIN, 'folded_period_hours': 3.5,
              'preexisting_control_flags': sum(sum(c['flagged']) for c in controls)}
    write_json(output / 'cadence_injections.json', report)
    record('write_cadence_results', 'succeeded', trials=len(rows), sites=len(sites))
    return report


def run(args, record):
    report, ranked, rows = load_archive(args.previous)
    visits = report['visits']
    by_visit = defaultdict(dict)
    for row in rows:
        by_visit[row['visit']][int(row['source_id'])] = row
    primary = (int(ranked['source_id']), int(ranked['neighbor_id']))
    ri, ref, origin, wcs, bounds = locate_patch(args.data, visits, record)
    frame = read_frame(args.data / visits[ri]['path'], bounds[ri])
    _, detections = sources(frame[0], frame[3], frame[4])
    detections += bounds[ri][:2]
    positions = detections[np.all((detections >= origin+22) & (detections < origin+SIZE-22), axis=1)]
    reference_rows = by_visit[visits[ri]['visit']]
    ref_flux = np.array([float(reference_rows[i]['flux']) for i in range(1, len(positions)+1)])
    sites = sites_for_injections(positions, ref_flux, primary)
    record('select_blends', 'succeeded', sites=sites)
    psfs, representatives = fit_block_models(args.data, visits, bounds, wcs, ref, positions, record)
    alt_psfs = {b: photon_psf(psf) for b, psf in psfs.items()}
    extras_ref = common_catalog(detections, positions, representatives)
    all_stamps = [[] for _ in sites]
    for epoch, row in enumerate(visits):
        key, block = row['visit'], row['block']
        record('prepare_native_stamps', 'started', visit=key)
        current = by_visit[key]
        actual = np.array([[float(current[i][col]) for col in ('detector_x', 'detector_y')]
                           for i in range(1, len(positions)+1)])
        offset = report['epoch_diagnostics'][epoch]['offset_xy']
        expected = to_epoch(ref, wcs[epoch], positions) + offset
        np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=0)
        local_origin = np.array(bounds[epoch][:2])
        frame = read_frame(args.data / row['path'], bounds[epoch])
        with datamodels.open(args.data / row['path']) as model:
            exposure = float(model.meta.exposure.effective_exposure_time)
        if not np.isfinite(exposure) or exposure <= 0:
            raise ValueError(f'Invalid effective exposure time for {key}')
        extra_xy = to_epoch(ref, wcs[epoch], extras_ref) + offset - local_origin
        scale = float(current[primary[0]]['flux'])/float(current[primary[0]]['scaled_flux'])
        for i, site in enumerate(sites):
            ids = np.array(site['ids'])-1
            catalog = np.vstack((actual[ids], np.delete(actual, ids, axis=0))) - local_origin
            stamp = make_cutout(frame, catalog, extra_xy, psfs[block], alt_psfs[block], scale,
                                exposure, epoch, folds=(i == 0))
            all_stamps[i].append(stamp)
        record('prepare_native_stamps', 'succeeded', visit=key, stamps=len(sites), effective_seconds=exposure)
        print(f'{epoch+1}/33 native epochs prepared', flush=True)
    blocks = np.array([row['block'] for row in visits])
    times = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    four_models(all_stamps[0], blocks, args.output, record)
    args.simulation.mkdir(parents=True, exist_ok=True)
    with progress_run(args.simulation / 'progress.sqlite3', 'lmc_33_cadence_injection') as sim:
        simulated = cadence_experiment(sites, all_stamps, times, blocks, report['block_scatter_floors'],
                                       args.simulation, sim)
    record('cadence_control_completed', 'succeeded', trials=simulated['trials'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--simulation', type=Path, default=Path('/simulation'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', 'validate_source_1272') as record:
        with resource_log(args.output / 'validation_resources.csv', working_set_guard=True) as resources:
            run(args, record)
        record('resource_monitor', 'succeeded', **resources)


if __name__ == '__main__':
    main()
