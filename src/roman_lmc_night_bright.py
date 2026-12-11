"""Qualify bright stars in verified Roman stamps and replay the frozen transit search."""
from collections import Counter
import json

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree
from scipy.stats import beta

from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_night_controls import measure
from roman_lmc_night_transits import (
    TRIALS, calibrate_nulls, indices, load_controls, prepare, randomized_parameters,
    templates, tested_injections, thresholds,
)
from roman_visit_precision import differential, mad
from validate_source import csv_output

METHODS = ('native', 'aperture')
CALIBRATIONS = ('differential', 'no_frame_gain')
MIN_VISITS = 100
ISOLATION = .12
SCATTER = .01


def select(evidence, work, points):
    """Use the discovery images to define brightness and isolation before measuring the 438 visits."""
    stars, models, census = [], {}, {}
    for patch in sorted({point['patch'] for point in points.values()}):
        path = work / f'{patch}_pixels.npz'
        meta = json.loads(archived(evidence / f'{patch}_extraction.json').read_text())
        if sha(path) != meta['checkpoint_sha256']:
            raise ValueError(f'{patch}: discovery checkpoint checksum mismatch')
        with np.load(path) as saved:
            xy, sky, bright, ratio, eligible, saturated, snr = [
                saved[key] for key in ('xy', 'sky', 'brightness', 'ratio', 'eligible', 'saturated', 'snr')]
            models[patch] = [ImagePSF(saved[key], oversampling=4) for key in ('fitted', 'truth')]
        anchors = [key for key, point in points.items() if point['patch'] == patch]
        sources = [points[key]['source'] for key in anchors]
        leads = [points[key]['source'] for key in anchors if points[key]['role'] == 'target']
        offset = xy[:, None] - xy[sources]
        # A center 12 px from a 51 px stamp center leaves room for the 25 px PSF fit.
        cost = np.where(np.max(abs(offset), axis=2) <= 12, np.linalg.norm(offset, axis=2), np.inf)
        allocation = cost.argmin(axis=1)
        covered = np.isfinite(cost[np.arange(len(xy)), allocation])
        limit = float(np.quantile(bright[eligible], 2/3))
        isolated = covered & (ratio <= ISOLATION) & (bright >= limit) & ~saturated
        candidates = np.flatnonzero(isolated & eligible & ~np.isin(np.arange(len(xy)), leads))
        census[patch] = dict(covered_catalog_sources=int(covered.sum()), brightness_cut=limit,
                             bright_isolated_unsaturated=int(isolated.sum()), candidates=len(candidates))
        tree = cKDTree(xy)
        for j in candidates:
            neighbors = (n for n in tree.query_ball_point(xy[j], 9.)
                         if n != j and bright[n] >= .015*bright[j])
            scene = [j, *sorted(neighbors, key=lambda n: -bright[n])[:5]]
            key = anchors[allocation[j]]
            stars.append(dict(patch=patch, source=int(j), anchor=key,
                              sky=sky[:, scene].T.tolist(), brightness=float(bright[j]),
                              crowding=float(ratio[j]), discovery_snr=float(snr[j]),
                              reference_anchor=points[key]['role'] == 'reference' and j == points[key]['source']))
    return stars, models, census


def precision(flux, error, time, segments):
    good = good_flux(flux, error)
    level = np.median(flux[good]) if good.any() else 0.
    if level <= 0:
        return dict(visits=0, rms=None, robust=None, ptp=None, formal=None, segment_rms=None)
    relative = flux[good]/level-1
    adjacent = (np.diff(time[good])*3600 <= 170) & (np.diff(segments[good]) == 0)
    centered = relative.copy()
    for group in np.unique(segments[good]):
        take = segments[good] == group
        centered[take] -= np.median(relative[take])
    return dict(visits=int(good.sum()), rms=float(np.sqrt(np.mean(relative**2))),
                robust=float(mad(relative)), ptp=float(mad(np.diff(relative)[adjacent])/np.sqrt(2)) if adjacent.any() else None,
                formal=float(np.median(error[good]/flux[good])),
                segment_rms=float(np.sqrt(np.mean(centered**2))))


def qualifies(precision_row, saturated_visits):
    return (not saturated_visits and precision_row['visits'] >= MIN_VISITS
            and max(precision_row['rms'], precision_row['robust']) < SCATTER)


def extract(evidence, work, output, record):
    manifest = json.loads(archived(evidence/'repeat-audit'/'repeat-micro-acquire_report.json').read_text())
    points = {f'{p["patch"]}-{p["source"]}': p for p in manifest['points']}
    rows = sorted((r for r in manifest['results'] if r['status'] == 'verified'), key=lambda r: r['utc'])
    visits = np.array([r['visit'] for r in rows])
    if len(rows) != 438 or len(set(visits)) != 438 or any(set(r['keys']) != set(points) for r in rows):
        raise ValueError('Expected all 438 verified visits with all stamp footprints')
    stars, models, census = select(evidence, work, points)
    record('bright_geometry_census', 'succeeded', candidates=len(stars), visits=len(rows), census=census)
    ref_ids = [key for key, point in points.items() if point['role'] == 'reference']
    ref_index = {key: i for i, key in enumerate(ref_ids)}
    ref = np.full((len(rows), len(ref_ids), 3), np.nan)
    raw = np.full((len(METHODS), len(rows), len(stars), 3), np.nan)
    saturated = np.zeros(len(stars), dtype=int)
    for j, row in enumerate(rows):
        phot, references = measure(row, work/'repeat-audit', stars, points, models, saturated=saturated)
        for i, (native, aperture, _) in phot.items():
            raw[:, j, i] = native, aperture
        for key, flux in references.items():
            ref[j, ref_index[key]] = flux
        if (j+1) % 64 == 0 or j+1 == len(rows):
            record('bright_visit_checkpoint', 'succeeded', verified=j+1, candidates=len(stars))
    time = np.array([np.datetime64(r['utc'].replace('+00:00', '')).astype('datetime64[us]').astype(float)/3.6e9
                     for r in rows])
    time -= time[0]
    segments = np.array([r['segment'] for r in rows])
    series = np.full((len(METHODS), 2, len(rows), len(stars)), np.nan)
    qualification = []
    for j, star in enumerate(stars):
        references = [i for i, key in enumerate(ref_ids)
                      if points[key]['patch'] == star['patch'] and key != star['anchor']]
        # Use the original benchmark's per-segment frame gain and hold out each target's footprint.
        for k, method in enumerate(METHODS):
            for segment in np.unique(segments):
                take = segments == segment
                panel = np.concatenate((raw[k, take, j, None], ref[take][:, references]), axis=1)
                f, e, _ = differential(panel, np.arange(1, panel.shape[1]), np.arange(take.sum()), True)
                series[k, :, take, j] = np.column_stack((f[:, 0], e[:, 0]))
            arms = (series[k, :, :, j], raw[k, :, j, :2].T)
            for calibration, arm in zip(CALIBRATIONS, arms, strict=True):
                prec = precision(*arm, time, segments)
                qualification.append(dict(index=j, method=method, calibration=calibration,
                                          **{name: value for name, value in star.items() if name != 'sky'},
                                          saturated_visits=int(saturated[j]),
                                          references=len(references) if calibration == 'differential' else 0,
                                          qualifies=qualifies(prec, saturated[j]), **prec))
    if qualification:
        csv_output(output/'bright_precision.csv', qualification)
    save_npz(output/'bright_series.npz', time=time, segments=segments, visits=visits, series=series, raw=raw)
    counts = {mode: {method: sum(r['qualifies'] for r in qualification
                                if r['method'] == method and r['calibration'] == mode) for method in METHODS}
              for mode in CALIBRATIONS}
    record('bright_precision_qualification', 'succeeded', candidates=len(stars), qualified=counts)
    return (stars, time, segments, visits, (series, raw[..., :2].transpose(0, 3, 1, 2)), qualification), dict(
        visits=len(rows), footprints=len(points), segments=len(np.unique(segments)), census=census,
        candidates=len(stars), saturated_stars=int(np.count_nonzero(saturated)),
        bright_definition='Upper discovery brightness tertile among eligible sources in each patch',
        max_neighbor_to_target_flux_within_12_px=ISOLATION, min_good_visits=MIN_VISITS,
        precision_definition='Full light curve, untrimmed fractional RMS and scaled MAD below 1%',
        qualified=counts)


def metrics(rows, cohort, method, calibration):
    chosen = [r for r in rows if r['cohort'] == cohort and r['method'] == method
              and r['calibration'] == calibration]
    scanned = [r for r in chosen if r['status'] == 'searched']
    alerts = sum(r['baseline_alert'] for r in scanned)
    recovered, oracle, covered, trials = (sum(r[k] for r in chosen)
                                          for k in ('recovered', 'oracle_recovered', 'covered', 'trials'))
    return dict(cohort=cohort, method=method, calibration=calibration,
                selected=len(chosen), stars=len(scanned), trials=trials,
                covered=covered, recovered=recovered, oracle_recovered=oracle,
                all_recovery=recovered/trials if trials else None,
                covered_recovery=recovered/covered if covered else None,
                oracle_covered_recovery=oracle/covered if covered else None,
                alerts=alerts, alert_fraction=alerts/len(scanned) if scanned else None,
                alert_upper_95=float(beta.ppf(.95, alerts+1, len(scanned)-alerts)) if alerts<len(scanned)
                else (1. if scanned else None))


def benchmark(archive, output, extraction, record):
    stars, time, segments, visits, arms, precision_rows = extraction
    selected = {(r['index'], r['method'], r['calibration']): 'sub_1_percent'
                for r in precision_rows if r['qualifies']}
    # A separately labeled sensitivity comparison still runs if the requested cohort is empty.
    if not selected:
        nearest = {}
        for r in precision_rows:
            j = r['index']
            if r['saturated_visits'] or r['visits'] < MIN_VISITS or r['calibration'] != 'differential':
                continue
            paired = indices(arms[0][:, 0, :, j], arms[0][:, 1, :, j], segments)
            if len(paired) >= MIN_VISITS:
                scatter = max(r['rms'], r['robust'])
                nearest[j] = min(nearest.get(j, np.inf), scatter)
        selected = {(j, method, 'differential'): 'nearest_precision_comparison'
                    for j in sorted(nearest, key=nearest.get)[:5] for method in METHODS}
    controls, train_time, train_segments, train_series = load_controls(archive)
    with np.load(archived(archive/'dense_control_series.npz')) as old:
        if not (np.array_equal(visits, old['visits']) and np.array_equal(time, train_time)
                and np.array_equal(segments, train_segments)):
            raise ValueError('Frozen calibration and bright photometry must use the same 438 visits')
    cache = calibrate_nulls(controls, train_time, train_segments, train_series, record) if selected else {}
    if selected and (len(cache) < 10 or len({controls[i]['anchor'] for i in cache}) < 4):
        raise ValueError('Frozen transit calibration has too few disjoint controls')
    results = []
    for (j, method, calibration), cohort in selected.items():
        star = stars[j]
        k = METHODS.index(method)
        series = arms[CALIBRATIONS.index(calibration)]
        f, e = series[:, 0, :, j], series[:, 1, :, j]
        keep = indices(f, e, segments)
        paired_precision = precision(f[k, keep], e[k, keep], time[keep], segments[keep])
        passes = qualifies(paired_precision, 0)
        row = dict(cohort=cohort, method=method, calibration=calibration, patch=star['patch'], source=star['source'],
                   stamp=star['anchor'], visits=len(keep), status='insufficient_paired_coverage',
                   paired_rms=paired_precision['rms'], paired_robust=paired_precision['robust'],
                   depth=.01, covered=0, recovered=0, oracle_recovered=0, trials=TRIALS,
                   baseline_alert=None, baseline_score=None, winning_period_hours=None,
                   oracle_threshold=None, median_exact_depth_error=None, threshold=None)
        if len(keep) >= MIN_VISITS and (passes or cohort == 'nearest_precision_comparison'):
            component, periods = templates(time[keep])
            cube, truth = randomized_parameters(time[keep], star['source'])
            prepared = prepare(segments[keep], f[k, keep], e[k, keep], component)
            if prepared is not None and len(truth):
                parents = {i: value for i, value in cache.items()
                           if (controls[i]['patch'], controls[i]['source']) != (star['patch'], star['source'])}
                threshold, oracle = thresholds(controls, parents, star['anchor'], k)
                y, err, basis = prepared
                score, = tested_injections(y, err, segments[keep], basis, component, periods, cube, truth,
                                           threshold, oracle, depths=(.01,))
                row.update(score, threshold=threshold, status='searched')
        elif len(keep) >= MIN_VISITS:
            row['status'] = 'paired_scatter_at_or_above_1_percent'
        results.append(row)
    if results:
        csv_output(output/'bright_transit_trials.csv', results)
    summary = [metrics(results, cohort, method, mode) for cohort in
               ('sub_1_percent', 'nearest_precision_comparison') for mode in CALIBRATIONS for method in METHODS]
    record('bright_transit_scoring', 'succeeded', counts=summary,
           searched=dict(Counter(r['cohort'] for r in results if r['status'] == 'searched')))
    return dict(status='succeeded', depth=.01, calibration_controls=len(cache),
                metrics=summary,
                qualification='The empirical precision split and injection trial use the same unstimulated curves.',
                control_alerts='Raw alerts on unmodified light curves. The small, selected cohort shares visits.',
                injection='Frozen exposure-integrated light-curve injections on new native-pixel photometry')
