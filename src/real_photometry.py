"""Measure preliminary three-epoch flux excursions on the real WFI09 pilot."""

import argparse
import csv
import hashlib
import json
import os
import signal
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.nddata import NDData
from astropy.stats import mad_std, sigma_clipped_stats
from astropy.table import Table
from photutils import __version__ as photutils_version
from photutils.background import LocalBackground, MedianBackground
from photutils.psf import EPSFBuilder, extract_stars
from roman_datamodels import datamodels
from scipy.ndimage import binary_dilation
from scipy.spatial import cKDTree

from crowded_psf import additional_detections, fit_crowded_scene
from photometry_smoke_test import SIZE, build_psf, detect, fit
from progress import progress_run
from roman_pilot import PRODUCTS


def stage(record, name, **details):
    record(name, 'started', **details)
    return lambda **result: record(name, 'succeeded', **result)


def sources(image, mask, scatter):
    catalog = detect(image, mask, 5 * scatter)
    if catalog is None:
        raise ValueError('No detected sources in the selected patch')
    return catalog, np.column_stack((catalog['x_centroid'], catalog['y_centroid']))


def read_patch(model, origin):
    x, y = origin
    region = np.s_[y:y + SIZE, x:x + SIZE]
    image = np.array(model.data[region], dtype=float)
    error = np.array(model.err[region], dtype=float)
    dq = np.array(model.dq[region])
    valid = (dq == 0) & np.isfinite(image) & np.isfinite(error) & (error > 0)
    _, sky, scatter = sigma_clipped_stats(image, mask=~valid)
    return np.where(valid, image - sky, 0), error, dq, ~valid, float(scatter), model.meta.wcs


def map_positions(reference_wcs, wcs, reference_xy, origin):
    world = reference_wcs(*(reference_xy + origin).T)
    return np.column_stack(wcs.invert(*world)) - origin


def align(predicted, catalog, xy):
    distance, match = cKDTree(xy).query(predicted)
    bright = np.asarray(catalog['flux'])[match] > np.median(catalog['flux'])
    selected = (distance < 2) & bright
    if np.count_nonzero(selected) < 8:
        raise ValueError('Fewer than eight bright matches for the local astrometric correction')
    corrections = xy[match[selected]] - predicted[selected]
    median = np.median(corrections, axis=0)
    clean = np.linalg.norm(corrections - median, axis=1) < 0.4
    if np.count_nonzero(clean) < 8:
        raise ValueError('Fewer than eight consistent matches for the local astrometric correction')
    offset = np.median(corrections[clean], axis=0)
    residual = float(np.median(np.linalg.norm(corrections[clean] - offset, axis=1)))
    return offset, int(np.count_nonzero(clean)), residual


def footprints(dq, xy):
    flags = []
    for x, y in np.round(xy).astype(int):
        flags.append(int(np.bitwise_or.reduce(dq[y-3:y+4, x-3:x+4].ravel())))
    return np.array(flags, dtype=np.uint32)


def psf_training_stars(mask, catalog, xy):
    flux = np.asarray(catalog['flux'])
    pixels = np.round(xy).astype(int)
    clean = ~binary_dilation(mask, structure=np.ones((7, 7)), border_value=1)
    tree = cKDTree(xy)
    selected = []
    height, width = mask.shape
    for index in np.argsort(flux)[-250:]:
        x, y = pixels[index]
        if not (10 <= x < width - 10 and 10 <= y < height - 10 and clean[y, x]):
            continue
        neighbors = tree.query_ball_point(xy[index], 10)
        neighbors.remove(index)
        if np.sum(flux[neighbors]) < 0.20 * flux[index]:
            selected.append(index)
    return np.asarray(selected, dtype=int)


def shared_epsf(paths, origin, record):
    done = stage(record, 'shared_epsf')
    patches, tables, counts = [], [], []
    for path in paths:
        with datamodels.open(path) as model:
            image, _, _, mask, scatter, _ = read_patch(model, origin)
        catalog, xy = sources(image, mask, scatter)
        isolated = psf_training_stars(mask, catalog, xy)
        order = np.argsort(np.asarray(catalog['flux'])[isolated])[::-1]
        bright = xy[isolated[order[:40]]]
        patches.append(NDData(image, mask=mask))
        tables.append(Table({'x': bright[:, 0], 'y': bright[:, 1]}))
        counts.append(len(bright))
    if min(counts) < 8:
        raise ValueError(f'Too few clean stars for pooled PSF training: {counts}')
    stamps = extract_stars(patches, tables, size=17)
    psf, _ = EPSFBuilder(oversampling=4, maxiters=7, progress_bar=False)(stamps)
    done(stamps=len(stamps), by_visit=counts)
    return psf, len(stamps)


def common_neighbors(paths, origin, reference, positions, record):
    done = stage(record, 'common_neighbor_catalog')
    candidates = []
    for path in paths:
        with datamodels.open(path) as model:
            image, _, _, mask, scatter, wcs = read_patch(model, origin)
        catalog, detected = sources(image, mask, scatter)
        mapped = map_positions(reference, wcs, positions, origin)
        offset, _, _ = align(mapped, catalog, detected)
        reference_xy = map_positions(wcs, reference, detected - offset, origin)
        candidates.append(additional_detections(positions, reference_xy))
    # Retain the middle-visit detections, including sources outside the comparison border.
    # Add sources absent from that visit only if the two other visits agree.
    first, middle, last = candidates
    distance, index = cKDTree(last).query(first)
    matched = np.flatnonzero(distance < 1.0)
    # Resolve duplicate nearest matches using the closest pair.
    matched = matched[np.argsort(distance[matched])]
    _, unique = np.unique(index[matched], return_index=True)
    matched = matched[unique]
    extra = (first[matched] + last[index[matched]]) / 2
    extra = additional_detections(np.vstack((positions, middle)), extra)
    neighbors = np.vstack((middle, extra))
    done(nuisance_sources=len(neighbors), novel_two_visit_matches=len(extra))
    return neighbors


def measure_epoch(path, visit, origin, reference, positions, record, fit_mode, shared, neighbors):
    done = stage(record, 'epoch', visit=visit)
    with datamodels.open(path) as model:
        image, error, dq, mask, scatter, wcs = read_patch(model, origin)
        catalog, detected = sources(image, mask, scatter)
        corrected = stage(record, 'astrometry', visit=visit)
        mapped = map_positions(reference, wcs, positions, origin)
        offset, matches, residual = align(mapped, catalog, detected)
        corrected(dx=float(offset[0]), dy=float(offset[1]), matches=matches, residual_px=residual)
        if neighbors is not None:
            neighbors = map_positions(reference, wcs, neighbors, origin) + offset
    xy = mapped + offset
    if np.any((xy < 6) | (xy >= SIZE - 6)):
        raise ValueError('The common source list would cross a native patch edge')
    psf_done = stage(record, 'epsf', visit=visit)
    if shared is None:
        psf, stars = build_psf(image, mask, catalog, detected,
                               isolated=psf_training_stars(mask, catalog, detected))
    else:
        psf, stars = shared
    psf_done(stars=stars, shared=shared is not None)
    fit_done = stage(record, 'forced_photometry', visit=visit, mode=fit_mode)
    if fit_mode == 'crowded':
        extra = additional_detections(xy, detected) if neighbors is None else neighbors
        result, diagnostics = fit_crowded_scene(image, error, mask, psf, xy, extra)
    else:
        local_sky = LocalBackground(7, 10, bkg_estimator=MedianBackground())
        result = fit(image, error, mask, psf, xy, forced=True, local_bkg_estimator=local_sky)
        result['valid_fit_pixels'] = result['n_pixels_fit']
        diagnostics = {}
    dq_flags = footprints(dq, xy)
    fit_done(sources=len(xy), unflagged_cores=int(np.count_nonzero(dq_flags == 0)), **diagnostics)
    done()
    return result, xy, dq_flags, {'visit': visit, 'offset_xy': offset.tolist(),
                                  'sky_match_count': matches, 'astrometric_residual_px': residual,
                                  'epsf_stars': stars, **diagnostics}


def compare(epochs, positions, record):
    flux = np.stack([np.asarray(result['flux_fit']) for result, *_ in epochs], axis=1)
    err = np.stack([np.asarray(result['flux_err']) for result, *_ in epochs], axis=1)
    chi2 = np.stack([np.asarray(result['reduced_chi2']) for result, *_ in epochs], axis=1)
    qfit = np.stack([np.asarray(result['qfit']) for result, *_ in epochs], axis=1)
    flags = np.stack([np.asarray(result['flags']) for result, *_ in epochs], axis=1)
    dq = np.stack([item[2] for item in epochs], axis=1)
    usable = np.all(np.isfinite(flux) & np.isfinite(err) & (flux > 0) & (err > 0)
                    & (flags == 0) & (dq == 0), axis=1)
    valid = usable & np.all(np.isfinite(chi2) & (chi2 < 5), axis=1)
    isolated = cKDTree(positions).query(positions, k=2)[0][:, 1] > 9
    # The flux-normalization ensemble can tolerate modest ePSF residuals;
    # the candidate screen still requires reduced chi-squared below five.
    comparison_pool = np.flatnonzero(usable & isolated & np.all((flux > 10 * err)
                                                               & np.isfinite(qfit), axis=1))
    ranked = comparison_pool[np.argsort(np.max(qfit[comparison_pool], axis=1))]
    controls = np.zeros(len(positions), dtype=bool)
    controls[ranked[:30]] = True
    record('quality_counts', 'succeeded', usable=int(usable.sum()), clean=int(valid.sum()),
           isolated_usable=int((isolated & usable).sum()), comparison_stars=int(controls.sum()))
    reliable_ensemble = np.count_nonzero(controls) >= 10
    scale = (np.median(flux[controls] / flux[controls, 1:2], axis=0)
             if reliable_ensemble else np.ones(len(epochs)))
    calibrated, calibrated_err = flux / scale, err / scale
    # Use the scatter of relative epoch-to-reference offsets as a conservative floor.
    floor = (float(np.max(mad_std(calibrated[controls] / calibrated[controls, 1:2], axis=0)))
             if reliable_ensemble else None)
    left, right = [0, 0, 1], [1, 2, 2]
    raw_error = np.hypot(err[:, left], err[:, right])
    with np.errstate(invalid='ignore', divide='ignore'):
        raw = np.max(np.abs(flux[:, left] - flux[:, right]) / raw_error, axis=1)
        if reliable_ensemble:
            variance = calibrated_err**2 + (floor * calibrated)**2
            scores = np.max(np.abs(calibrated[:, left] - calibrated[:, right])
                            / np.sqrt(variance[:, left] + variance[:, right]), axis=1)
        else:
            scores = np.full(len(positions), np.nan)
    candidates = np.flatnonzero(valid & isolated & (scores >= 5))
    candidates = candidates[np.argsort(scores[candidates])[::-1]]
    return flux, err, calibrated, chi2, flags, dq, valid, isolated, controls, scale, floor, raw, scores, candidates


@contextmanager
def resource_log(path, *, working_set_guard=False):
    stop = threading.Event()
    values = {'peak_memory_bytes': 0, 'peak_cpu_cores': 0.0, 'samples': 0}
    if working_set_guard:
        values['peak_working_set_bytes'] = 0
    with path.open('a', newline='') as stream:
        writer = csv.writer(stream)
        if stream.tell() == 0:
            columns = ['utc', 'memory_bytes', 'cpu_cores']
            if working_set_guard:
                columns.append('working_set_bytes')
            writer.writerow(columns)

        def monitor():
            root = Path('/sys/fs/cgroup')
            maximum = (root / 'memory.max').read_text().strip()
            limit = None if maximum == 'max' else int(maximum)
            previous = None
            while not stop.is_set():
                now = time.monotonic()
                memory = int((root / 'memory.current').read_text())
                guarded_memory = memory
                if working_set_guard:
                    # Docker's Linux memory-usage metric excludes inactive file cache.
                    stats = dict(line.split() for line in (root / 'memory.stat').read_text().splitlines())
                    guarded_memory = max(0, memory - int(stats.get('inactive_file', 0)))
                    values['peak_working_set_bytes'] = max(values['peak_working_set_bytes'], guarded_memory)
                cpu = int(dict(line.split() for line in (root / 'cpu.stat').read_text().splitlines())['usage_usec'])
                cores = 0 if previous is None else (cpu - previous[1]) / (1e6 * (now - previous[0]))
                previous = now, cpu
                values['peak_memory_bytes'] = max(values['peak_memory_bytes'], memory)
                values['peak_cpu_cores'] = max(values['peak_cpu_cores'], cores)
                values['samples'] += 1
                sample = [time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), memory, round(cores, 3)]
                if working_set_guard:
                    sample.append(guarded_memory)
                writer.writerow(sample)
                stream.flush()
                if limit is not None and guarded_memory >= 0.90 * limit:
                    print('Stopping real photometry at 90% of the container memory limit', flush=True)
                    os.kill(os.getpid(), signal.SIGTERM)
                    break
                stop.wait(0.5)

        worker = threading.Thread(target=monitor, daemon=True)
        worker.start()
        try:
            yield values
        finally:
            stop.set()
            worker.join()


def write_tables(output, origin, positions, epochs, comparison, world):
    flux, err, calibrated, chi2, flags, dq, valid, isolated, controls, scale, floor, raw, scores, candidates = comparison
    with (output / 'epoch_photometry.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['source_id', 'visit', 'detector_x', 'detector_y', 'flux', 'flux_error',
                         'corrected_flux', 'reduced_chi2', 'qfit', 'valid_fit_pixels',
                         'fit_flags', 'dq_core', 'clean_all_epochs'])
        for i in range(len(positions)):
            for j, (result, xy, _, metadata) in enumerate(epochs):
                writer.writerow([i + 1, metadata['visit'], *(xy[i] + origin), flux[i, j], err[i, j],
                                 calibrated[i, j], chi2[i, j], result['qfit'][i], result['valid_fit_pixels'][i],
                                 flags[i, j], dq[i, j], bool(valid[i])])
    with (output / 'candidates.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['source_id', 'ra_deg', 'dec_deg', 'raw_score', 'corrected_score', 'status'])
        for i in candidates:
            writer.writerow([i + 1, world[0][i], world[1][i], raw[i], scores[i], 'preliminary'])
    clean_scores = scores[valid & isolated & np.isfinite(scores)]
    return {'comparison_stars': int(controls.sum()), 'clean_sources': int(valid.sum()),
            'isolated_clean_sources': int((valid & isolated).sum()), 'relative_epoch_scale': scale.tolist(),
            'fractional_repeatability_floor': floor, 'candidate_count': len(candidates),
            'highest_clean_isolated_score': float(clean_scores.max()) if len(clean_scores) else None,
            'candidate_ids': [int(i + 1) for i in candidates]}


def run(data, output, record, resource, fit_mode, psf_mode, neighbor_mode):
    manifest = json.loads(PRODUCTS.read_text())
    visits = manifest['visits']
    paths = [data / f'r{visit}_0001_wfi09_f146_cal.asdf' for visit in visits]
    done = stage(record, 'inputs')
    hashes = {}
    for path in paths:
        with path.open('rb') as stream:
            hashes[path.name] = hashlib.file_digest(stream, 'sha256').hexdigest()
    done(hashes=hashes)

    done = stage(record, 'reference_patch')
    origin = np.array([512, 512])
    with datamodels.open(paths[1]) as model:
        image, _, _, mask, scatter, wcs = read_patch(model, origin)
        _, xy = sources(image, mask, scatter)
    positions = xy[np.all((xy > 22) & (xy < SIZE - 22), axis=1)]
    world = wcs(*(positions + origin).T)
    done(origin_xy=origin.tolist(), sources=len(positions), usable_pixels=int((~mask).sum()))
    shared = shared_epsf(paths, origin, record) if psf_mode == 'shared' else None
    neighbors = (common_neighbors(paths, origin, wcs, positions, record)
                 if fit_mode == 'crowded' and neighbor_mode == 'common' else None)
    epochs = [measure_epoch(path, visit, origin, wcs, positions, record, fit_mode, shared, neighbors)
              for path, visit in zip(paths, visits, strict=True)]

    done = stage(record, 'candidate_screen')
    comparison = compare(epochs, positions, record)
    done(candidates=len(comparison[-1]), corrected_score_cut=5)
    done = stage(record, 'write_results')
    with TemporaryDirectory(dir=output, prefix='.results-') as temporary:
        staged = Path(temporary)
        results = write_tables(staged, origin, positions, epochs, comparison, world)
        report = {'input_sha256': hashes, 'reference_visit': visits[1], 'patch_origin_xy': origin.tolist(),
                  'fit_mode': fit_mode, 'psf_mode': psf_mode, 'neighbor_mode': neighbor_mode,
                  'detected_sources': len(positions), 'epochs': [item[3] for item in epochs],
                  'numpy_version': np.__version__, 'photutils_version': photutils_version,
                  'resources': resource.copy(), **results}
        (staged / 'run.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
        count = results['candidate_count']
        highest = results['highest_clean_isolated_score']
        floor = results['fractional_repeatability_floor']
        if floor is None:
            assessment = ('Fewer than ten comparison stars met the calibration requirements. '
                          'The flux repeatability and corrected excursion scores are undetermined.\n\n')
        elif highest is None:
            assessment = (f'The comparison ensemble implies a {100 * floor:.2f}% repeatability floor. '
                          'No isolated sources passed every candidate quality cut.\n\n')
        else:
            assessment = (f'The comparison ensemble implies a {100 * floor:.2f}% repeatability floor. '
                          f'The largest corrected score among clean isolated stars was {highest:.2f}.\n\n')
        (staged / 'SUMMARY.md').write_text(
            '# Three-exposure Roman photometry results\n\n'
            f'Found **{count} preliminary excursions** above a corrected 5-sigma score after '
            'screening for fit quality, blending, and detector flags.\n\n'
            f'The 512 × 512 patch contained {len(positions)} fitted sources, including '
            f'{results["clean_sources"]} clean three-epoch light curves and '
            f'{results["comparison_stars"]} comparison stars. ' + assessment +
            f'Only {results["isolated_clean_sources"]} sources qualified for the final '
            'candidate screen. The result applies to that screened sample.\n\n'
            'The three visits span under four minutes. A candidate is a review target. '
            'These data alone cannot establish a period or confirm variability.\n\n'
            '[Epoch photometry](epoch_photometry.csv) · [Candidates](candidates.csv) · '
            '[Run details](run.json) · [Resource samples](resources.csv)\n')
        for name in ('epoch_photometry.csv', 'candidates.csv', 'run.json', 'SUMMARY.md'):
            (staged / name).replace(output / name)
    done(**results)
    print(f'{count} preliminary excursions. Summary: {output / "SUMMARY.md"}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path('/data'))
    parser.add_argument('--output-dir', type=Path, default=Path('/output'))
    parser.add_argument('--fit-mode', choices=('crowded', 'independent'), default='crowded')
    parser.add_argument('--psf-mode', choices=('shared', 'per-visit'),
                        help='Default: shared for crowded, per-visit for independent fits')
    parser.add_argument('--neighbors', choices=('common', 'per-visit'), default='common',
                        help='Neighbor catalog for crowded fits (default: common)')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    def stop(*_):
        raise InterruptedError('Real photometry was stopped')

    signal.signal(signal.SIGTERM, stop)
    job = 'crowded_photometry' if args.fit_mode == 'crowded' else 'real_photometry'
    with progress_run(args.output_dir / 'progress.sqlite3', job) as record:
        monitored = stage(record, 'resource_monitor')
        with resource_log(args.output_dir / 'resources.csv') as resource:
            psf_mode = args.psf_mode or ('shared' if args.fit_mode == 'crowded' else 'per-visit')
            run(args.data_dir, args.output_dir, record, resource, args.fit_mode, psf_mode, args.neighbors)
        monitored(**resource)


if __name__ == '__main__':
    main()
