"""Measure catalogued short-period M13 variables with a patch-local Roman PSF."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import signal

import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree
from scipy.stats import chi2

from expanded_photometry import SIZE, to_epoch
from expanded_sample import stop, write_json
from m13_comparison import aperture_controls, aperture_scale
from m13_focus import as_psf, focus_models, measure_mode, pool, profile_samples
from m13_known_variables import CLEMENT, digest, parse_clement
from m13_local_psf import registered_neighbors
from m13_sample import check_manifest
from m13_sparse_patch import new_catalog, patch_bounds
from m13_variables import finite, named_components, native_fold
from patch_comparison import read_patches
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output

ORIGIN = np.array([1728, 2272])
MIN_VISITS = 6
MIN_CORE = 25
RESIDUAL_CUT = 15
ALPHA = 0.01
# Deras et al. (2019), Table 2, retains more precision than the Clement export.
DERAS = 'https://doi.org/10.1093/mnras/stz642'
SX_PERIODS = {'V46': 0.052186, 'V56': 0.024140}


def period_basis(days, target):
    phase = days / target['period_days']
    # Contact binaries may repeat a similar eclipse twice per orbital cycle.
    angle = 2*np.pi*phase
    design = [np.ones(len(days)), np.cos(angle), np.sin(angle)]
    if target['class'] in {'EC', 'EW'}:
        design.extend([np.cos(2*angle), np.sin(2*angle)])
    return np.column_stack(design), phase % 1


def fit_period(design, phase, flux, error):
    result = {'usable_visits': len(flux), 'max_phase_gap_cycles': None, 'p': None}
    if len(flux) < MIN_VISITS:
        return result
    gap = float(np.max(np.diff(np.r_[np.sort(phase), np.min(phase)+1])))
    result['max_phase_gap_cycles'] = gap
    weighted = design / error[:, None]
    coefficients, _, rank, _ = np.linalg.lstsq(weighted, flux/error, rcond=None)
    if gap > 0.5 or rank != design.shape[1] or np.linalg.cond(weighted) > 30:
        return result
    const = np.average(flux, weights=1/error**2)
    statistic = float(np.sum(((flux-const)/error)**2))
    period_stat = float(np.sum(((flux-design@coefficients)/error)**2))
    improvement = max(0., statistic-period_stat)
    result.update(p=float(chi2.sf(improvement, rank-1)), delta_chi2=improvement,
                  constant_chi2=statistic, periodic_chi2=period_stat,
                  fitted_peak_to_peak_fraction=finite(float(np.ptp(design@coefficients)/const)))
    return result


def count_core(mask, center):
    x, y = center
    ix, iy = np.rint(center).astype(int)
    yy, xx = np.mgrid[iy-5:iy+6, ix-5:ix+6]
    return int(np.count_nonzero(~mask[yy, xx] & ((xx-x)**2+(yy-y)**2 <= 16)))


def pixel_prediction(stamps, basis):
    # Profile out all other stars and sky on training pixels in each epoch.
    # The target shares constant or fixed-period coefficients across epochs.
    outputs = {}
    for name, x in [('constant', basis[:, :1]), ('published_period', basis)]:
        loss, pixels = 0., 0
        for folds in zip(*stamps, strict=True):
            h = np.array([fold[0][0, 0] for fold in folds])
            b = np.array([fold[1][0] for fold in folds])
            coefficients, _, rank, _ = np.linalg.lstsq(x.T @ (h[:, None]*x), x.T @ b, rcond=1e-9)
            if rank != x.shape[1]:
                return {}
            for flux, (_, _, target, nuisance, coef, observed) in zip(x @ coefficients, folds, strict=True):
                prediction = target[:, 0]*flux + nuisance @ (coef[:, 0]-coef[:, 1]*flux)
                residual = observed-prediction
                loss += float(residual @ residual)
                pixels += len(observed)
        outputs[name] = loss/pixels if pixels else None
    return {**outputs, 'test_pixels': pixels}


def prepare(data, catalog, record):
    manifest = data / 'm13-f146/manifest.json'
    visits = sorted(json.loads(manifest.read_text()), key=lambda r: r['utc'])
    check_manifest(visits, 'WFI14')
    record('verify_m13_manifest', 'succeeded', sha256=digest(manifest), exposures=[v['uid'] for v in visits])
    ri = len(visits)//2
    wcs, shapes = [], []
    for row in visits:
        with datamodels.open(data / row['path']) as model:
            wcs.append(model.meta.wcs)
            shapes.append(model.data.shape[::-1])
    ref = wcs[ri]
    bounds = patch_bounds(ORIGIN, ref, wcs, shapes)
    if bounds is None:
        raise ValueError('Period-recovery patch must be covered by all 12 visits')
    published = parse_clement(catalog.read_text())
    coordinates = np.column_stack(ref.invert([r['ra_deg'] for r in published],
                                              [r['dec_deg'] for r in published], with_bounding_box=False))
    candidates = [(row, xy) for row, xy in zip(published, coordinates, strict=True)
                  if row['catalog_status'] == 'published_variable' and 0 < (row['period_days'] or 0) <= 0.5
                  and np.all(xy >= ORIGIN+22) and np.all(xy < ORIGIN+SIZE-22)]
    candidates = [
        ({**row, 'catalog_period_days': row['period_days'],
          'period_days': SX_PERIODS.get(row['external_id'], row['period_days']),
          'period_reference': DERAS if row['external_id'] in SX_PERIODS else CLEMENT}, xy)
        for row, xy in candidates]
    if len(candidates) < 2:
        raise ValueError('Expected multiple published targets in this patch')
    record('select_confirmed_variable_patch', 'succeeded', catalog_url=CLEMENT, sha256=digest(catalog),
           reference=visits[ri]['uid'], origin_xy=ORIGIN.tolist(), size_px=SIZE,
           targets=[{**row, 'catalog_xy': xy.tolist()} for row, xy in candidates])
    frames = []
    for row, bound in zip(visits, bounds, strict=True):
        images, _ = read_patches(data / row['path'], {'period': bound})
        frames.append(images['period'])
        record('read_native_frame', 'succeeded', exposure=row['uid'], bounds=list(bound))
    positions, neighbors, aligned = new_catalog(frames, bounds, wcs, ref, ORIGIN, ri, record)
    targets = []
    # Force a catalogue position if a unique native detection is unavailable
    # within 1.4 px. Keep more distant detected objects in the joint scene.
    base_count = len(positions)
    for row, center in candidates:
        matches = cKDTree(positions[:base_count]).query_ball_point(center, 1.4)
        raw_nearest, _ = cKDTree(positions[:base_count]).query(center)
        if len(matches) == 1:
            index = matches[0]
            mode = 'matched_detection'
        elif not matches:
            index = len(positions)
            positions = np.vstack((positions, center))
            aligned = [(np.vstack((xy, to_epoch(ref, wcs[j], center[None, :])-bounds[j][:2]+shift)), shift)
                       for j, (xy, shift) in enumerate(aligned)]
            mode = 'forced_catalog_position'
        else:
            raise ValueError(f'Ambiguous centroids for {row["external_id"]}')
        target = {**row, 'index': int(index), 'catalog_xy': center.tolist(), 'mode': mode,
                  'nearest_detection_px': float(raw_nearest), 'fit_xy': positions[index].tolist()}
        targets.append(target)
        record('register_confirmed_target', 'succeeded', **target)
    if len({r['index'] for r in targets}) != len(targets):
        raise ValueError('Published sources resolve to the same fitted component')
    neighbors = neighbors[cKDTree(positions).query(neighbors)[0] > 1.4]
    exclusion_distance = cKDTree(coordinates).query(positions)[0]
    excluded = set(np.flatnonzero(exclusion_distance <= 20).tolist())
    excluded.update(t['index'] for t in targets)
    sites = [{'ids': [i+1]} for i in excluded]
    nearby = registered_neighbors(ref, wcs, neighbors, bounds, aligned)
    observations, training, validation, indicators = profile_samples(
        frames, aligned, positions, nearby, sites, visits, record, set())
    if (training | validation) & excluded or training & validation:
        raise ValueError('The fit, validation and published variable samples must be disjoint')
    fixed, _ = pool(observations, range(len(visits)), training)
    models, truth = focus_models(observations, training, validation, indicators, as_psf(fixed), record)
    isolated = cKDTree(positions).query(positions, k=2)[0][:, 1] > 9
    controls = np.array([i for i in np.flatnonzero(isolated) if i not in excluded])
    aperture = [aperture_controls(frame, aligned[j][0][controls]) for j, frame in enumerate(frames)]
    try:
        scale, measured_floor = aperture_scale(aperture, record)
    except ValueError as exc:
        record('small_aperture_calibration_unavailable', 'succeeded', reason=str(exc))
        # The independent PSF-validation stars have native, masked 12-pixel
        # profile aperture sums. Use these when too few 4.5-pixel cores are intact.
        profile_aperture = [[p[i][4] if i in p else np.nan for i in sorted(validation)]
                            for p in observations]

        def profile_calibration_log(stage, status, **details):
            record(stage, status, **{**details, 'method': 'held-out masked profile aperture'})

        scale, measured_floor = aperture_scale(profile_aperture, profile_calibration_log)
    floor = max(0.034261153413043595, measured_floor)
    record('exclude_variables_from_training', 'succeeded', excluded=len(excluded),
           assigned_training=len(training), assigned_validation=len(validation),
           aperture_control_pool=len(controls), applied_floor=floor)
    return dict(frames=frames, bounds=bounds, visits=visits, wcs=wcs, ref=ref, positions=positions,
                neighbors=neighbors, aligned=aligned, models={'local': models['focus_pooled']},
                truth=truth, indicators=indicators, scale=scale, floor=floor), targets


def evaluate(scene, target, epochs, days):
    index = target['index']
    design, phase = period_basis(days, target)
    rows = []
    for j, (fit, dq, positions, _) in enumerate(epochs):
        center = positions[index]-scene['bounds'][j][:2]
        core = count_core(scene['frames'][j][3], center)
        scale = scene['scale'][j]
        flux, sigma = fit['flux_fit'][index]/scale, fit['flux_err'][index]/scale
        residual = fit['reduced_chi2'][index]
        error = np.hypot(sigma*np.sqrt(np.maximum(residual, 1)), flux*scene['floor'])
        supported = (core >= MIN_CORE and fit['flags'][index] == 0 and flux > 0 and error > 0
                     and np.all(np.isfinite([flux, error, residual])))
        acceptable = bool(supported and residual < RESIDUAL_CUT)
        rows.append({'target': target['external_id'], 'exposure': scene['visits'][j]['uid'],
                     'utc': scene['visits'][j]['utc'], 'phase': float(phase[j]), 'flux': finite(flux),
                     'uncertainty': finite(error), 'reduced_chi2': finite(residual), 'dq_core': int(dq[index]),
                     'unmasked_core_pixels': core, 'strict': acceptable and dq[index] == 0,
                     'masked_core': acceptable, 'diagnostic': bool(supported)})
    stats = {}
    for mode in ('strict', 'masked_core', 'diagnostic'):
        keep = [j for j, row in enumerate(rows) if row[mode]]
        result = fit_period(design[keep], phase[keep], np.array([rows[j]['flux'] for j in keep]),
                            np.array([rows[j]['uncertainty'] for j in keep]))
        if result['p'] is not None:
            # Always fit every nearby catalog component independently per visit
            # as a nuisance in held-out pixels, alongside other stars and sky.
            stamps = [native_fold(scene, epochs[j], j, [index]) for j in keep]
            result['pixel_prediction'] = pixel_prediction(stamps, design[keep])
        stats[mode] = result
    _, labels, distances = named_components(scene, index)
    return rows, {'target': target['external_id'], 'period_days': target['period_days'],
                  'modeled_neighbors_within_9px': labels[1:], 'nearest_scene_neighbor_px': float(
                      np.min(np.delete(distances, index))), 'statistics': stats}


def run(args, record):
    scene, targets = prepare(args.data, args.catalog, record)
    visits = scene['visits']
    csv_output(args.output/'focus_indicator.csv', scene['indicators'])
    epochs = []
    measure_mode(scene['frames'], scene['bounds'], visits, scene['wcs'], scene['ref'], scene['positions'],
                 scene['neighbors'], scene['aligned'], scene['models']['local'], scene['truth'],
                 scene['indicators'], [], 'focus_pooled', scene['scale'], scene['floor'], args.output,
                 record, on_epoch=epochs.append)
    dates = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    days = (dates-dates[0])/86400
    measurements, scores = [], []
    for target in targets:
        record('test_published_period', 'started', target=target['external_id'])
        rows, result = evaluate(scene, target, epochs, days)
        measurements.extend(rows)
        for mode, stats in result['statistics'].items():
            p = stats['p']
            pixel = stats.get('pixel_prediction', {})
            improvement = (pixel.get('published_period') is not None and
                           pixel['published_period'] < pixel['constant'])
            stats['adjusted_p'] = min(1., p*len(targets)) if p is not None else None
            stats['recovered'] = bool(mode != 'diagnostic' and stats['adjusted_p'] is not None
                                      and stats['adjusted_p'] <= ALPHA and improvement)
        scores.append(result)
        record('test_published_period', 'succeeded', **result)
    csv_output(args.output/'target_light_curves.csv', measurements)
    write_json(args.output/'period_recovery.json', {
        'catalog': CLEMENT, 'origin_xy': ORIGIN.tolist(), 'span_hours': float(days[-1]*24),
        'exposures': [row['uid'] for row in visits], 'targets': targets, 'scores': scores,
        'calibration_floor': scene['floor'], 'sources': len(scene['positions'])})
    record('write_period_recovery', 'succeeded', targets=len(scores), measures=len(measurements))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--catalog', type=Path, default=Path('/data/m13-variable-catalogs/clement.txt'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'm13_published_period_recovery') as record:
        with resource_log(args.output/'resources.csv', working_set_guard=True) as metrics:
            run(args, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
