"""Compare locally trained and transferred focus-aware PSFs on the outer M13 patch."""

import argparse
import json
import signal
from datetime import datetime
from pathlib import Path

import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from expanded_photometry import to_epoch
from expanded_sample import stop, write_json
from m13_comparison import aperture_controls, aperture_scale
from m13_focus import PATCH_ORIGIN, focus_models, measure_mode, original_catalog, profile_samples
from m13_sample import check_manifest
from m13_sparse_patch import new_catalog, patch_bounds, recovery
from patch_comparison import read_patches, scene_positions
from progress import progress_run
from real_photometry import resource_log
from validate_source import cadence_experiment, csv_output


MODELS = ('transferred', 'local')
OUTER = 'less_crowded'


def epoch_geometry(data, visits, outer_origin):
    wcs, shapes = [], []
    for row in visits:
        with datamodels.open(data / row['path']) as model:
            wcs.append(model.meta.wcs)
            shapes.append(model.data.shape[::-1])
    reference_index = len(visits) // 2
    reference = wcs[reference_index]
    bounds = {
        'original': patch_bounds(PATCH_ORIGIN, reference, wcs, shapes),
        OUTER: patch_bounds(outer_origin, reference, wcs, shapes),
    }
    if any(geometry is None for geometry in bounds.values()):
        raise ValueError('An archived M13 patch is outside the current common footprint')
    return reference_index, reference, wcs, bounds


def registered_neighbors(reference, wcs, extras, bounds, aligned):
    return [to_epoch(reference, wcs[j], extras) - bounds[j][:2] + aligned[j][1]
            for j in range(len(bounds))]


def pixel_summary(rows):
    indexed = {
        name: {(row['exposure'], row['match_id']): row for row in rows
               if row['model'] == name and row['pixels'] > 0}
        for name in MODELS
    }
    shared = indexed['transferred'].keys() & indexed['local'].keys()
    if not shared:
        raise ValueError('No shared usable fit residuals')
    return {name: {'pair_visits': len(shared),
                   'median_weighted_mse': float(np.median([index[key]['weighted_mse'] for key in shared])),
                   'scored_pixels': sum(index[key]['pixels'] for key in shared)}
            for name, index in indexed.items()}


def prepare(args, record, *, select_additional_targets=None, additional_visits=()):
    data, out = args.data, args.output
    visits = json.loads((data / 'm13-f146/manifest.json').read_text())
    check_manifest(visits, 'WFI14')
    visits.sort(key=lambda row: row['utc'])
    prior = json.loads((args.comparison / 'm13_sparse_comparison.json').read_text())
    previous = json.loads((args.previous / 'm13_lmc_comparison.json').read_text())
    outer_origin = np.array(prior['patches'][OUTER]['origin_xy'])
    sites = prior['sites'][OUTER]
    ri, ref, wcs, bounds = epoch_geometry(data, visits, outer_origin)
    frames = {name: [] for name in bounds}
    for j, row in enumerate(visits):
        images, _ = read_patches(data / row['path'], {n: bounds[n][j] for n in bounds})
        for name in bounds:
            frames[name].append(images[name])
        record('read_archived_patches', 'succeeded', exposure=row['uid'])

    def transfer_log(stage, status, **details):
        record(stage, status, training_patch='original', **details)

    positions, neighbors, alignment, baseline, old_ids = original_catalog(
        frames['original'], bounds['original'], wcs, ref, transfer_log)
    if len(positions) != prior['patches']['original']['stars']:
        raise ValueError('Original catalog differs from the saved benchmark')
    near = registered_neighbors(ref, wcs, neighbors, bounds['original'], alignment)
    profiles, trained, withheld, indicators = profile_samples(
        frames['original'], alignment, positions, near, previous['sites']['m13'], visits, transfer_log, old_ids)
    transferred, _ = focus_models(profiles, trained, withheld, indicators, baseline, transfer_log)
    del profiles, frames['original']

    outer_pos, outer_extra, outer_aligned = new_catalog(
        frames[OUTER], bounds[OUTER], wcs, ref, outer_origin, ri, record)
    if len(outer_pos) != prior['patches'][OUTER]['stars']:
        raise ValueError('Outer catalog differs from the saved benchmark')

    def local_log(stage, status, **details):
        record(stage, status, training_patch=OUTER, **details)

    extra_sites = (select_additional_targets(outer_pos, frames[OUTER], outer_aligned, sites)
                   if select_additional_targets is not None else [])
    withheld_sites = sites + extra_sites
    for row in additional_visits:
        with datamodels.open(data / row['path']) as model:
            extra_wcs = model.meta.wcs
            shape = model.data.shape[::-1]
        extra_bounds = patch_bounds(outer_origin, ref, [extra_wcs], [shape])
        if extra_bounds is None or tuple(row['patch_bounds']) != extra_bounds[0]:
            raise ValueError(f'Unexpected outer-patch footprint for {row["uid"]}')
        bound = extra_bounds[0]
        images, _ = read_patches(data / row['path'], {OUTER: bound})
        frame = images[OUTER]
        _, _, center, shift, count, residual = scene_positions(frame, bound, ref, extra_wcs, outer_pos)
        frames[OUTER].append(frame)
        bounds[OUTER].append(bound)
        wcs.append(extra_wcs)
        outer_aligned.append((center, shift))
        visits.append(row)
        record('register_probe_frame', 'succeeded', exposure=row['uid'], matches=count, residual_px=residual)
    if additional_visits:
        order = sorted(range(len(visits)), key=lambda j: visits[j]['utc'])
        visits = [visits[j] for j in order]
        wcs = [wcs[j] for j in order]
        frames[OUTER] = [frames[OUTER][j] for j in order]
        bounds[OUTER] = [bounds[OUTER][j] for j in order]
        outer_aligned = [outer_aligned[j] for j in order]
    near = registered_neighbors(ref, wcs, outer_extra, bounds[OUTER], outer_aligned)
    profiles, trained, withheld, local_indicators = profile_samples(
        frames[OUTER], outer_aligned, outer_pos, near, withheld_sites, visits, local_log, set())
    local_models, truth = focus_models(profiles, trained, withheld, local_indicators, baseline, local_log)
    del profiles
    csv_output(out / 'outer_focus_indicator.csv', local_indicators)
    excluded = {star-1 for site in withheld_sites for star in site['ids']}
    if (trained | withheld) & excluded or trained & withheld:
        raise ValueError('Benchmark stars, fit stars, and injection stars must be disjoint')
    record('verify_disjoint_samples', 'succeeded', benchmark_stars=len(excluded),
           training_ids=len(trained), photon_template_ids=len(withheld))

    isolated = cKDTree(outer_pos).query(outer_pos, k=2)[0][:, 1] > 9
    if extra_sites:
        isolated[list(excluded)] = False
    apertures = [aperture_controls(frame, outer_aligned[j][0][isolated])
                 for j, frame in enumerate(frames[OUTER])]
    scale, measured_floor = aperture_scale(apertures, record)
    floor = max(measured_floor, prior['injection_floor'])
    model_by_name = {'transferred': transferred['focus_pooled'], 'local': local_models['focus_pooled']}
    return {'frames':frames[OUTER], 'bounds':bounds[OUTER], 'visits':visits, 'wcs':wcs, 'ref':ref,
            'positions':outer_pos, 'neighbors':outer_extra, 'aligned':outer_aligned,
            'models':model_by_name, 'truth':truth, 'indicators':local_indicators if additional_visits else indicators, 'sites':sites,
            'scale':scale, 'floor':floor, 'aperture_floor':measured_floor, 'extra_sites':extra_sites}


def run(args, record):
    out, sim = args.output, args.simulation
    scene = prepare(args, record)
    visits, sites = scene['visits'], scene['sites']
    floor = scene['floor']
    times = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    blocks = np.ones(len(visits), dtype=int)
    all_rows, summary, stamps = [], {}, {}
    for name in MODELS:
        def model_log(stage, status, **details):
            record(stage, status, variant=name, **details)

        # Hold the previously measured centroid correction fixed for both models.
        # Only the PSF profiles and their focus interpolation differ.
        info, rows, local = measure_mode(scene['frames'], scene['bounds'], visits, scene['wcs'], scene['ref'],
              scene['positions'], scene['neighbors'], scene['aligned'], scene['models'][name],
              scene['truth'], scene['indicators'], sites, 'focus_pooled', scene['scale'], floor,
              out, model_log)
        for row in rows:
            row['model'] = name
        all_rows.extend(rows)
        summary[name], stamps[name] = info, local
        print(f'{name} fits complete',flush=True)

    injection_rates = []
    for a, b in zip(stamps['transferred'], stamps['local'], strict=True):
        reference_flux = np.median([s['flux'] for s in a], axis=0)
        injection_rates.append(np.broadcast_to(reference_flux, (len(visits), 2)))
        for first, second in zip(a, b, strict=True):
            np.testing.assert_array_equal(first['profiles'], second['profiles'])
            if first['normalized_electrons_per_rate'] != second['normalized_electrons_per_rate']:
                raise ValueError('Changed electron conversion within a paired injection')
    record('verify_identical_injection_inputs', 'succeeded', pairs=len(sites), visits=len(visits))
    for name in MODELS:
        folder = sim / name
        folder.mkdir(parents=True, exist_ok=True)
        with progress_run(folder / 'progress.sqlite3', 'm13_outer_psf_injections') as log:
            result = cadence_experiment(sites, stamps[name], times, blocks, {'1':floor}, folder, log,
                     min_visits=6, min_per_block=6, injection_flux_baselines=injection_rates)
        record('injection_model_complete', 'succeeded', variant=name, sites=len(sites), trials=result['trials'])

    residuals = pixel_summary(all_rows)
    csv_output(out / 'heldout_residuals.csv', all_rows)
    write_json(out / 'local_vs_transferred.json', {'residuals':residuals,'results':summary,
               'outer_patch':prior['patches'][OUTER], 'injection_floor':floor, 'pairs':len(sites)})
    write_json(sim / 'paired_recovery.json', recovery(sim, {name:sites for name in MODELS}, labels=MODELS))
    record('outer_local_psf_complete', 'succeeded', pairs=len(sites), residuals=residuals,
           quality={name:result['field_quality'] for name,result in summary.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--comparison', type=Path, default=Path('/comparison'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--simulation', type=Path, default=Path('/simulation'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', 'm13_outer_psf_comparison') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            run(args, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
