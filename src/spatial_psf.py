"""Compare constant and smoothly varying empirical PSFs on the same Roman scene."""

import argparse
import csv
import json
import signal
from copy import deepcopy
from pathlib import Path

import numpy as np
from astropy.nddata import NDData
from astropy.stats import mad_std
from astropy.table import Table
from photutils.psf import EPSFBuilder, EPSFStars, ImagePSF, extract_stars
from scipy.spatial import cKDTree

from crowded_psf import fit_crowded_scene
from expanded_photometry import (SIZE, common_catalog, locate_patch, read_frame, save, screen,
                                 sources, to_epoch)
from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import footprints, psf_training_stars, resource_log
from validate_source import four_models, make_cutout


TARGET_IDS = (1272, 1252)
MODES = ('pooled', 'spatial')


class SpatialPSF:
    """Blend four ePSFs in absolute detector coordinates."""

    def __init__(self, nodes, models, origin):
        self.nodes = nodes
        self.models = models
        self.origin = np.asarray(origin)

    def shifted(self, shift):
        return SpatialPSF(self.nodes, self.models, self.origin + shift)

    def evaluate(self, x, y, flux, x_0, y_0):
        fx, fy = np.clip((np.array([x_0, y_0]) + self.origin - self.nodes[0])
                         / (self.nodes[1] - self.nodes[0]), 0, 1)
        weights = ((1-fx)*(1-fy), fx*(1-fy), (1-fx)*fy, fx*fy)
        return sum(w * model.evaluate(x, y, flux, x_0, y_0)
                   for w, model in zip(weights, self.models, strict=True) if w > 0)


def build_epsf(stars):
    return EPSFBuilder(oversampling=4, maxiters=7, progress_bar=False)(EPSFStars(deepcopy(stars)))[0]


def train(data, visits, bounds, wcs, reference, archived_xy, offsets, record):
    pooled, spatial, representatives, training_ids = {}, {}, [], set()
    for block in (1, 2):
        record('train_psfs', 'started', block=block)
        indices = np.flatnonzero([row['block'] == block for row in visits])
        stamps, coordinates, ids = [], [], []
        catalog_epochs = indices[np.linspace(0, len(indices)-1, 4, dtype=int)]
        sampled = np.union1d(catalog_epochs, indices[np.linspace(0, len(indices)-1, 8, dtype=int)])
        for epoch in sampled:
            image, _, _, mask, scatter = read_frame(data / visits[epoch]['path'], bounds[epoch])
            catalog, xy = sources(image, mask, scatter)
            origin = np.array(bounds[epoch][:2])
            actual = xy + origin
            if epoch in catalog_epochs:
                representatives.append((block, to_epoch(wcs[epoch], reference, actual - offsets[epoch])))
            selected = psf_training_stars(mask, catalog, xy)
            distances, nearest = cKDTree(archived_xy[epoch]).query(actual[selected])
            # Split by source identity so repeated stamps cannot cross from train to test.
            keep = (distances < 0.7) & ((nearest+1) % 4 != 0) & ~np.isin(nearest+1, TARGET_IDS)
            selected, nearest = selected[keep], nearest[keep]
            order = np.argsort(np.asarray(catalog['flux'])[selected])[::-1][:35]
            selected, nearest = selected[order], nearest[order]
            if len(selected) == 0:
                continue
            extracted = extract_stars(NDData(image, mask=mask),
                                      Table({'x': xy[selected, 0], 'y': xy[selected, 1]}), size=17)
            if len(extracted) != len(selected):
                raise ValueError('PSF stamp extraction changed the training catalog')
            stamps.extend(extracted)
            coordinates.extend(actual[selected])
            ids.extend((nearest+1).tolist())
        if len(stamps) < 36:
            raise ValueError(f'Only {len(stamps)} clean training stamps in block {block}')
        training_ids.update(ids)
        coords = np.asarray(coordinates)
        nodes = np.quantile(coords, [0.2, 0.8], axis=0)
        low, high = nodes
        corners = np.array([low, (high[0], low[1]), (low[0], high[1]), high])
        pooled[block] = build_epsf(stamps)
        models, node_counts = [], []
        for point in corners:
            distance = np.linalg.norm((coords - point) / (high-low), axis=1)
            local = np.argsort(distance)[:max(24, (len(stamps)+1)//2)]
            # Train overlapping neighborhoods, then blend each local estimate halfway to
            # the pooled estimate so sparse corners cannot dominate the experiment.
            local_psf = build_epsf([stamps[index] for index in local])
            base = pooled[block]
            if (base.data.shape != local_psf.data.shape
                    or not np.allclose(base.origin, local_psf.origin)
                    or not np.array_equal(base.oversampling, local_psf.oversampling)):
                raise ValueError('The local and pooled ePSFs have different sampling grids')
            models.append(ImagePSF(0.5 * (base.data + local_psf.data),
                                   origin=base.origin, oversampling=base.oversampling))
            node_counts.append(len(set(np.asarray(ids)[local])))
        spatial[block] = (nodes, models)
        record('train_psfs', 'succeeded', block=block, stamps=len(stamps), stars=len(set(ids)),
               visits=[visits[i]['visit'] for i in sampled], nodes_xy=corners.tolist(),
               unique_stars_per_node=node_counts)
    return pooled, spatial, representatives, training_ids


def read_archive(previous, visits):
    report = json.loads((previous / 'run.json').read_text())
    if report['visits'] != visits:
        raise ValueError('Archived visit list does not match the verified manifest')
    visit_index = {row['visit']: i for i, row in enumerate(visits)}
    shape = (len(visits), report['sources'])
    xy = np.full((*shape, 2), np.nan)
    archive_chi2 = np.full(shape, np.nan)
    scale_by_visit = np.full(len(visits), np.nan)
    with (previous / 'photometry.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            index, star = visit_index[row['visit']], int(row['source_id'])-1
            xy[index, star] = [float(row[key]) for key in ('detector_x', 'detector_y')]
            archive_chi2[index, star] = float(row['reduced_chi2'])
            if star+1 == TARGET_IDS[0]:
                scale_by_visit[index] = float(row['flux'])/float(row['scaled_flux'])
    if not (np.all(np.isfinite(xy)) and np.all(np.isfinite(scale_by_visit) & (scale_by_visit > 0))):
        raise ValueError('Incomplete archived astrometry or transparency scales')
    return xy, archive_chi2, scale_by_visit, np.array([d['offset_xy'] for d in report['epoch_diagnostics']])


def residual_comparison(archive, training_ids, results, visits, positions, scales):
    blocks = np.array([row['block'] for row in visits])
    distance = cKDTree(positions).query(positions, k=2)[0][:, 1]
    residuals = {mode: results[mode]['chi2'].T for mode in MODES}
    matched = np.isfinite(archive) & (results['pooled']['dq'].T == 0)
    for mode in MODES:
        matched &= np.isfinite(residuals[mode]) & (results[mode]['flags'].T == 0)
    heldout = ~np.isin(np.arange(1, len(positions)+1), sorted(training_ids))
    comparison = {}
    for label, sources_mask in (('all_held_out', heldout),
                                ('crowded_held_out', heldout & (distance <= 5)),
                                ('isolated_held_out', heldout & (distance > 9))):
        comparison[label] = {}
        for block in (0, 1, 2):
            use = matched & sources_mask[None, :]
            if block:
                use &= blocks[:, None] == block
            comparison[label][str(block)] = {
                'measurements': int(use.sum()), 'stars': int(np.count_nonzero(use.any(axis=0))),
                'archived': float(np.median(archive[use])),
                **{mode: float(np.median(residuals[mode][use])) for mode in MODES},
                'fraction_spatial_lower': float(np.mean(residuals['spatial'][use] < residuals['pooled'][use]))}
    repeat_mask = matched & (distance > 9)[None, :] & heldout[None, :]
    for mode in MODES:
        fit, err, residual = [results[mode][key].T for key in ('flux', 'error', 'chi2')]
        repeat_mask &= (residual < 40) & (fit > 10*err*np.sqrt(np.maximum(residual, 1)))
    use = ((repeat_mask[blocks == 1].sum(axis=0) >= 7) &
           (repeat_mask[blocks == 2].sum(axis=0) >= 7))
    repeatability = {'stars': int(use.sum())}
    for mode in MODES:
        flux = np.where(repeat_mask[:, use], results[mode]['flux'].T[:, use]/scales[:, None], np.nan)
        repeatability[mode] = {str(b): float(mad_std((flux[blocks == b] /
            np.nanmedian(flux[blocks == b], axis=0)).ravel(), ignore_nan=True)) for b in (1, 2)}
    return comparison, repeatability


def run(args, record, resource):
    visits = json.loads((args.data/'lmc-sample/manifest.json').read_text())
    if len(visits) != 33:
        raise ValueError('Expected exactly 33 verified exposures')
    xy, old_chi2, scales, offsets = read_archive(args.previous, visits)
    index, reference, origin, wcs, bounds = locate_patch(args.data, visits, record)
    frame = read_frame(args.data/visits[index]['path'], bounds[index])
    _, reference_detections = sources(frame[0], frame[3], frame[4])
    reference_detections += bounds[index][:2]
    interior = np.all((reference_detections >= origin+22) & (reference_detections < origin+SIZE-22), axis=1)
    positions = reference_detections[interior]
    for j in range(len(visits)):
        np.testing.assert_allclose(to_epoch(reference, wcs[j], positions)+offsets[j], xy[j], atol=1e-6, rtol=0)
    record('verify_matched_centroids', 'succeeded', stars=len(positions), visits=len(visits))
    pooled, spatial, representatives, training_ids = train(args.data, visits, bounds, wcs, reference,
                                                            xy, offsets, record)
    neighbors = common_catalog(reference_detections, positions, representatives)
    record('shared_neighbor_catalog', 'succeeded', stars=len(neighbors))
    epochs, stamps = {mode: [] for mode in MODES}, {mode: [] for mode in MODES}
    pair = np.array(TARGET_IDS)-1
    for j, row in enumerate(visits):
        record('paired_native_fit', 'started', visit=row['visit'], block=row['block'])
        image, error, dq, mask, scatter = read_frame(args.data/row['path'], bounds[j])
        offset = np.array(bounds[j][:2])
        centers = xy[j] - offset
        extra = to_epoch(reference, wcs[j], neighbors) + offsets[j] - offset
        keep = np.all((extra >= -8) & (extra < np.array(image.shape[::-1])+8), axis=1)
        flags = footprints(dq, centers)
        catalog = np.vstack((centers[pair], np.delete(centers, pair, axis=0)))
        block = row['block']
        for mode, psf in zip(MODES, (pooled[block], SpatialPSF(*spatial[block], offset)), strict=True):
            fit, diagnostic = fit_crowded_scene(image, error, mask, psf, centers, extra[keep])
            diagnostic['offset_xy'] = offsets[j].tolist()
            epochs[mode].append((fit, flags, xy[j], diagnostic))
            stamps[mode].append(make_cutout((image, error, dq, mask, scatter), catalog, extra, psf,
                                             None, scales[j], None, j, folds=True))
        record('paired_native_fit', 'succeeded', visit=row['visit'], block=block)
        print(f'{j+1}/33 paired native fits', flush=True)
    results, scores, targets = {}, {}, {}
    blocks = np.array([row['block'] for row in visits])
    for mode in MODES:
        output = args.output/mode
        output.mkdir(exist_ok=True)
        def mode_record(stage, status, **details):
            record(stage, status, psf_mode=mode, **details)
        results[mode] = screen(epochs[mode], visits, positions, mode_record)
        save(output, visits, positions, reference(*positions.T), epochs[mode], origin, results[mode], resource)
        scores[mode] = four_models(stamps[mode], blocks, output, mode_record)
        with (output/'variability.csv').open(newline='') as stream:
            targets[mode] = {row['source_id']: row for row in csv.DictReader(stream)
                             if int(row['source_id']) in TARGET_IDS}
        record('target_screen', 'succeeded', psf_mode=mode, results=targets[mode],
               usable_visits={str(i+1): int(results[mode]['usable'][i].sum()) for i in pair})
    comparison, repeatability = residual_comparison(old_chi2, training_ids, results, visits, positions, scales)
    report = {'training_source_ids': sorted(training_ids), 'residuals': comparison,
              'isolated_repeatability': repeatability, 'pixel_scores': scores, 'target_screens': targets}
    write_json(args.output/'comparison.json', report)
    record('residual_comparison', 'succeeded', groups=comparison, repeatability=repeatability)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'lmc_33_spatial_psf') as record:
        with resource_log(args.output/'resources.csv', working_set_guard=True) as resource:
            run(args, record, resource)
        record('resource_monitor', 'succeeded', **resource)


if __name__ == '__main__':
    main()
