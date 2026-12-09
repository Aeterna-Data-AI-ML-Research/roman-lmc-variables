"""Joint WFI09 photometry and a two-block variability screen for the 33-visit sample."""

import argparse
import csv
import json
import signal
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.nddata import NDData
from astropy.stats import mad_std, sigma_clipped_stats
from astropy.table import Table
from photutils.psf import EPSFBuilder, extract_stars
from roman_datamodels import datamodels
from scipy.spatial import cKDTree
from scipy.stats import chi2

from crowded_psf import additional_detections, fit_crowded_scene
from expanded_sample import stop
from progress import progress_run
from real_photometry import align, footprints, psf_training_stars, resource_log, sources, stage


SIZE = 512
MARGIN = 18
REFERENCE_VISIT = '0101802001001002195'


def to_epoch(reference, epoch, xy):
    return np.column_stack(epoch.invert(*reference(*xy.T)))


def read_frame(path, bounds):
    left, bottom, right, top = bounds
    patch = np.s_[bottom:top, left:right]
    with datamodels.open(path) as model:
        image = np.array(model.data[patch], dtype=float)
        error = np.array(model.err[patch], dtype=float)
        dq = np.array(model.dq[patch])
    mask = (dq != 0) | ~np.isfinite(image) | ~np.isfinite(error) | (error <= 0)
    _, sky, scatter = sigma_clipped_stats(image, mask=mask)
    return np.where(mask, 0, image - sky), error, dq, mask, float(scatter)


def locate_patch(data, manifest, record):
    done = stage(record, 'common_footprint')
    geometry = []
    for row in manifest:
        with datamodels.open(data / row['path']) as model:
            geometry.append((model.meta.wcs, model.data.shape))
    reference_index = next(i for i, row in enumerate(manifest) if row['visit'] == REFERENCE_VISIT)
    reference = geometry[reference_index][0]
    corners = np.array([[0, 0], [0, SIZE - 1], [SIZE - 1, 0], [SIZE - 1, SIZE - 1]])
    for origin in ((512, 512), (768, 768), (1024, 1024), (1536, 1536), (1788, 1788)):
        bounds = []
        for wcs, (height, width) in geometry:
            mapped = to_epoch(reference, wcs, corners + origin)
            if not np.all(np.isfinite(mapped)):
                break
            left, bottom = np.floor(mapped.min(axis=0)).astype(int) - MARGIN
            right, top = np.ceil(mapped.max(axis=0)).astype(int) + MARGIN + 1
            if left < 0 or bottom < 0 or right > width or top > height:
                break
            if max(right - left, top - bottom) > 680:
                break
            bounds.append((int(left), int(bottom), int(right), int(top)))
        if len(bounds) == len(manifest):
            done(reference_visit=REFERENCE_VISIT, origin_xy=origin, bounds_by_epoch=bounds)
            return reference_index, reference, np.array(origin), [item[0] for item in geometry], bounds
    raise ValueError('No common 512-pixel WFI09 patch found within the bounded native windows')


def fit_block_models(data, manifest, bounds, models, reference, positions, record, *, block_ids=(1, 2)):
    pooled = {}
    representative = []
    for block in block_ids:
        done = stage(record, 'train_block_psf', block=block)
        indexes = [i for i, row in enumerate(manifest) if row['block'] == block]
        sampled = np.linspace(0, len(indexes) - 1, 4, dtype=int)
        frames, tables, visits = [], [], []
        for index in [indexes[j] for j in sampled]:
            row = manifest[index]
            image, _, _, mask, scatter = read_frame(data / row['path'], bounds[index])
            catalog, xy = sources(image, mask, scatter)
            origin = np.array(bounds[index][:2])
            predicted = to_epoch(reference, models[index], positions) - origin
            offset, _, _ = align(predicted, catalog, xy)
            representative.append((block, to_epoch(models[index], reference, xy + origin - offset)))
            isolated = psf_training_stars(mask, catalog, xy)
            bright = isolated[np.argsort(np.asarray(catalog['flux'])[isolated])[::-1]][:35]
            if len(bright) >= 6:
                frames.append(NDData(image, mask=mask))
                tables.append(Table({'x': xy[bright, 0], 'y': xy[bright, 1]}))
                visits.append(row['visit'])
        if sum(map(len, tables)) < 20:
            raise ValueError(f'Insufficient clean PSF stamps in block {block}')
        stamps = extract_stars(frames, tables, size=17)
        pooled[block], _ = EPSFBuilder(oversampling=4, maxiters=7, progress_bar=False)(stamps)
        done(block=block, visits=visits, training_stamps=len(stamps))
    return pooled, representative


def common_catalog(ref_detections, positions, representatives):
    # The reference detections supply edge neighbors. Additional centers must match
    # in at least one representative exposure from each observing block.
    fixed = np.vstack((positions, additional_detections(positions, ref_detections)))
    first = np.vstack([xy for block, xy in representatives if block == 1])
    second = np.vstack([xy for block, xy in representatives if block == 2])
    distance, indexes = cKDTree(second).query(first)
    valid = distance < 0.7
    close = (first[valid] + second[indexes[valid]]) / 2
    remaining = additional_detections(fixed, close)
    groups = []
    for point in remaining:
        if not groups or np.min(np.linalg.norm(np.asarray(groups) - point, axis=1)) >= 1.7:
            groups.append(point)
    return np.vstack((fixed[len(positions):], np.asarray(groups).reshape(-1, 2)))


def measure(path, row, bounds, model, reference, positions, neighbors, psf):
    image, error, dq, mask, scatter = read_frame(path, bounds)
    catalog, detected = sources(image, mask, scatter)
    origin = np.array(bounds[:2])
    predicted = to_epoch(reference, model, positions) - origin
    offset, matches, residual = align(predicted, catalog, detected)
    xy = predicted + offset
    if np.any((xy < 6) | (xy >= np.array(image.shape[::-1]) - 6)):
        raise ValueError(f'Fitting window crosses the native edge in visit {row["visit"]}')
    nuisance = to_epoch(reference, model, neighbors) - origin + offset
    # The sparse matrix evaluates stamps from centers within one PSF radius of the frame.
    keep = np.all((nuisance >= -8) & (nuisance < np.array(image.shape[::-1]) + 8), axis=1)
    result, diagnostics = fit_crowded_scene(image, error, mask, psf, xy, nuisance[keep])
    dq_flags = footprints(dq, xy)
    diagnostics.update({'astrometric_matches': matches, 'residual_px': residual,
                        'offset_xy': offset.tolist(), 'clean_cores': int(np.count_nonzero(dq_flags == 0))})
    return result, dq_flags, xy + origin, diagnostics


def benjamini_hochberg(p):
    order = np.argsort(p)
    adjusted = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    values = np.ones(len(p))
    values[order] = np.clip(adjusted, 0, 1)
    return values


def screen(epochs, manifest, positions, record):
    flux, error, residual, flags = [np.stack([item[0][key] for item in epochs], axis=1)
                                   for key in ('flux_fit', 'flux_err', 'reduced_chi2', 'flags')]
    dq = np.stack([item[1] for item in epochs], axis=1)
    block = np.array([row['block'] for row in manifest])
    distance, neighbor = cKDTree(positions).query(positions, k=2)
    measured = ((flags == 0) & (dq == 0) & (flux > 0) & (error > 0) & np.isfinite(flux)
                & np.isfinite(error) & np.isfinite(residual))
    valid = measured & (residual < 15)
    eff_error = error * np.sqrt(np.maximum(residual, 1))
    # Bright isolated calibration stars can show PSF model residuals at high SNR.
    # Use a separate cap and residual-inflated SNR for this robust ensemble.
    calibrates = measured & (residual < 40) & (flux > 10 * eff_error)
    control = ((distance[:, 1] > 9) & (calibrates[:, block == 1].sum(axis=1) >= 6)
               & (calibrates[:, block == 2].sum(axis=1) >= 6))
    record('quality_counts', 'succeeded', comparison_stars=int(control.sum()),
           clean_measurements_by_visit=valid.sum(axis=0).tolist(),
           comparison_measurements_by_visit=calibrates[control].sum(axis=0).tolist())
    if control.sum() < 8:
        raise ValueError(f'Only {int(control.sum())} comparison stars with usable data in both blocks')
    controls = np.where(calibrates[control], flux[control], np.nan)
    reference_flux = np.nanmedian(controls, axis=1)
    ratios = controls / reference_flux[:, None]
    ncontrol = np.isfinite(ratios).sum(axis=0)
    scale = np.array([float(np.nanmedian(ratios[:, j])) if n >= 5 else np.nan for j, n in enumerate(ncontrol)])
    calibrated, calibrated_error = flux / scale, eff_error / scale
    usable = valid & np.isfinite(scale)[None, :]
    residual_ratios = ratios / scale
    floors = {b: max(0.02, float(mad_std(residual_ratios[:, block == b].ravel(), ignore_nan=True))) for b in (1, 2)}
    if not np.all(np.isfinite(list(floors.values()))):
        raise ValueError('Insufficient calibrated comparison epochs for a finite scatter floor')
    variance = calibrated_error**2 + (calibrated * np.array([floors[b] for b in block]))**2
    eligible = (usable.sum(axis=1) >= 22) & (usable[:, block == 1].sum(axis=1) >= 7) & (usable[:, block == 2].sum(axis=1) >= 7)

    p = np.ones(len(positions))
    n_excursions = np.zeros(len(positions), dtype=int)
    peak = np.full(len(positions), np.nan)
    deviations = np.full(flux.shape, np.nan)
    # Measure available neighbor residuals even when that neighbor lacks the complete
    # cadence required for its own candidate test.
    for i in np.flatnonzero(usable.sum(axis=1) >= 3):
        for b in (1, 2):
            selected = usable[i] & (block == b)
            if selected.sum() < 3:
                continue
            values = calibrated[i, selected]
            errors = np.sqrt(variance[i, selected])
            center = np.sum(values / errors**2) / np.sum(1 / errors**2)
            deviations[i, selected] = (values - center) / errors
        if not eligible[i]:
            continue
        z = deviations[i, usable[i]]
        p[i] = chi2.sf(np.sum(z**2), len(z) - 2)
        n_excursions[i] = (np.abs(z) >= 3).sum()
        peak[i] = np.max(np.abs(z))
    q = np.ones(len(positions))
    if eligible.any():
        q[eligible] = benjamini_hochberg(p[eligible])

    # A repeated target excursion and the absence of a coincident excursion on
    # the nearest close neighbor are required for the preliminary review list.
    candidate = eligible & (q <= 0.01) & (n_excursions >= 2)
    coincident = np.zeros(len(candidate), dtype=bool)
    neighbor_unchecked = np.zeros(len(candidate), dtype=bool)
    for i in np.flatnonzero(candidate & (distance[:, 1] <= 9)):
        other = neighbor[i, 1]
        excursions = np.abs(deviations[i]) >= 3
        shared = excursions & (np.abs(deviations[other]) >= 3)
        coincident[i] = bool(shared.any())
        neighbor_unchecked[i] = not bool(np.all(np.isfinite(deviations[other, excursions])))
    record('variability_screen', 'succeeded', comparison_stars=int(control.sum()),
           eligible=int(eligible.sum()), corrected_q_candidates=int(candidate.sum()),
           neighbor_flags=int(coincident.sum()), neighbor_unchecked=int(neighbor_unchecked.sum()),
           preliminary=int((candidate & ~coincident & ~neighbor_unchecked).sum()),
           block_floors=floors, control_counts=ncontrol.tolist())
    return {'flux': flux, 'error': error, 'chi2': residual, 'flags': flags, 'dq': dq,
            'calibrated': calibrated, 'usable': usable, 'eligible': eligible, 'peak': peak,
            'p': p, 'q': q, 'repeated': n_excursions, 'candidate': candidate, 'coincident': coincident,
            'neighbor_unchecked': neighbor_unchecked, 'separation': distance[:, 1],
            'neighbors': neighbor[:, 1], 'floors': floors,
            'comparison_count': int(control.sum()), 'controls_by_visit': ncontrol, 'scale': scale}


def save(output, manifest, positions, world, epochs, origin, results, resource):
    selected = np.flatnonzero(results['eligible'])
    selected = selected[np.argsort(results['q'][selected])]
    reviewed = []
    for i in selected:
        raw_candidate = bool(results['candidate'][i])
        neighbor_flag = bool(results['coincident'][i])
        if neighbor_flag:
            status = 'neighbor_coincident'
        elif results['neighbor_unchecked'][i]:
            status = 'neighbor_not_measurable'
        else:
            status = 'preliminary' if raw_candidate else 'below_screen'
        reviewed.append([i + 1, world[0][i], world[1][i], int(results['usable'][i].sum()),
                         results['p'][i], results['q'][i], results['peak'][i], results['repeated'][i],
                         results['neighbors'][i] + 1, results['separation'][i], status])
    preliminary = [row for row in reviewed if row[-1] == 'preliminary']
    dates = [datetime.fromisoformat(row['utc']) for row in manifest]
    report = {'patch_origin_xy': origin.tolist(), 'visits': manifest,
              'elapsed_days': (dates[-1] - dates[0]).total_seconds() / 86400,
              'sources': len(positions), 'eligible': len(selected), 'comparison_stars': results['comparison_count'],
              'block_scatter_floors': results['floors'], 'candidate_count': len(preliminary),
              'neighbor_coincident_count': int(results['coincident'].sum()),
              'neighbor_not_measurable_count': int(results['neighbor_unchecked'].sum()),
              'resources': resource.copy(), 'epoch_diagnostics': [epoch[3] for epoch in epochs]}
    with TemporaryDirectory(dir=output, prefix='.lmc-report-') as directory:
        directory = Path(directory)
        header = ['source_id', 'ra_deg', 'dec_deg', 'usable_visits', 'p_value', 'fdr_q',
                  'peak_z', 'excursions_ge_3sigma', 'neighbor_id', 'separation_px', 'status']
        for name, rows in (('variability.csv', reviewed), ('candidates.csv', preliminary)):
            with (directory / name).open('w', newline='') as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                writer.writerows(rows)
        with (directory / 'photometry.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['source_id', 'visit', 'utc', 'block', 'detector_x', 'detector_y', 'flux',
                             'flux_err', 'scaled_flux', 'reduced_chi2', 'fit_flags', 'dq_core', 'usable'])
            for i in range(len(positions)):
                for j, visit in enumerate(manifest):
                    writer.writerow([i + 1, visit['visit'], visit['utc'], visit['block'], *epochs[j][2][i],
                                     *[results[key][i, j] for key in ('flux', 'error', 'calibrated', 'chi2',
                                                                     'flags', 'dq', 'usable')]])
        (directory / 'run.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
        candidate_lines = '\n'.join(f'- Source {row[0]} at ({row[1]:.6f}, {row[2]:.6f}) degrees, '
                                    f'{row[3]} usable visits, q={row[5]:.3g}.' for row in preliminary[:10])
        (directory / 'SUMMARY.md').write_text(
            '# Roman 33-visit variability screen\n\n'
            f'Processed 15 visits in block 1 and 18 in block 2 over {report["elapsed_days"]:.2f} elapsed days. '
            f'The joint fit measured {len(positions):,} sources. **{len(selected)}** met the coverage and quality '
            f'cuts. **{len(preliminary)} preliminary candidates** survived the screen, and '
            f'{report["neighbor_coincident_count"]} otherwise significant sources had a coincident '
            'excursion on a nearby modeled neighbor. Nearby neighbor measurements were incomplete '
            f'for **{report["neighbor_not_measurable_count"]}** otherwise significant sources.\n\n'
            + (candidate_lines + '\n\n' if candidate_lines else '') +
            'The screen tests variability within each block after allowing separate block means. '
            'It uses a false-discovery-rate threshold of 1% and requires two measurements at least '
            'three sigma from their block mean. The formal errors are inflated by local fit residuals '
            'and the measured comparison-star scatter. No periods were assigned. The test can miss '
            'changes across the gap, isolated one-visit events, and sources with too few clean measurements.\n\n'
            '[Candidate table](candidates.csv) · [All screened sources](variability.csv) · '
            '[Epoch photometry](photometry.csv) · [Run details](run.json)\n')
        for name in ('photometry.csv', 'variability.csv', 'candidates.csv', 'run.json', 'SUMMARY.md'):
            (directory / name).replace(output / name)
    return report


def run(data, output, record, resource):
    manifest = json.loads((data / 'lmc-sample/manifest.json').read_text())
    if len(manifest) != 33 or {b: sum(row['block'] == b for row in manifest) for b in (1, 2)} != {1: 15, 2: 18}:
        raise ValueError('Use the fully verified 30-additional-exposure manifest')
    refidx, ref, origin, models, bounds = locate_patch(data, manifest, record)
    done = stage(record, 'source_catalog')
    frame = read_frame(data / manifest[refidx]['path'], bounds[refidx])
    _, all_reference = sources(frame[0], frame[3], frame[4])
    all_reference += bounds[refidx][:2]
    inside = np.all((all_reference >= origin + 22) & (all_reference < origin + SIZE - 22), axis=1)
    positions = all_reference[inside]
    world = ref(*positions.T)
    done(sources=len(positions))
    pooled, representatives = fit_block_models(data, manifest, bounds, models, ref, positions, record)
    done = stage(record, 'neighbor_catalog')
    neighbors = common_catalog(all_reference, positions, representatives)
    done(neighbors=len(neighbors))

    epochs = []
    for row, geometry, model in zip(manifest, bounds, models, strict=True):
        record('joint_epoch', 'started', visit=row['visit'], block=row['block'])
        epoch = measure(data / row['path'], row, geometry, model, ref, positions, neighbors, pooled[row['block']])
        epochs.append(epoch)
        record('joint_epoch', 'succeeded', visit=row['visit'], block=row['block'], **epoch[3])
        print(f'{len(epochs)}/33 joint fits complete', flush=True)
    record('variability_screen', 'started')
    results = screen(epochs, manifest, positions, record)
    done = stage(record, 'write_results')
    report = save(output, manifest, positions, world, epochs, origin, results, resource)
    done(eligible=report['eligible'], candidates=report['candidate_count'])
    print(f'{report["candidate_count"]} preliminary candidates among {report["eligible"]} screened sources')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', 'lmc_33_photometry') as record:
        record('resource_monitor', 'started')
        with resource_log(args.output / 'photometry_working_set.csv', working_set_guard=True) as resource:
            run(args.data, args.output, record, resource)
        record('resource_monitor', 'succeeded', **resource)


if __name__ == '__main__':
    main()
