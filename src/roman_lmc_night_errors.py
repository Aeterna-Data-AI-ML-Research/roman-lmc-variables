"""Fit weighted aperture errors on disjoint stars and replay the frozen 1% search."""
import csv
import json

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import beta

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_bright import MIN_VISITS, select
from roman_lmc_night_controls import measure
from roman_lmc_night_transits import (
    NULL_TRIALS, peak, prepare, randomized_parameters, templates, tested_injections,
)
from roman_lmc_night_validation import recenter_whitened, rotations
from validate_source import csv_output

ARMS = ('level2', 'transferred', 'studentized')


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def star_id(row):
    return row['patch'], int(row['source'])


def extract(evidence, work, output, control_archive, bright_archive, record):
    old = read_csv(archived(bright_archive/'bright_transit_trials.csv'))
    target_rows = [r for r in old if (r['status'], r['cohort'], r['method'], r['calibration'])
                   == ('searched', 'sub_1_percent', 'aperture', 'no_frame_gain')]
    if len(target_rows) != 8 or len({star_id(r) for r in target_rows}) != 8:
        raise ValueError('Expected the eight previously searched bright stars')
    targets = {star_id(r): r for r in target_rows}
    excluded = {r['stamp'] for r in target_rows}
    patches = {r['patch'] for r in target_rows}
    manifest = json.loads(archived(evidence/'repeat-audit'/'repeat-micro-acquire_report.json').read_text())
    points = {f'{p["patch"]}-{p["source"]}': p for p in manifest['points']}
    geometry, models, _ = select(evidence, work, points)
    dense = json.loads(archived(control_archive/'dense_control_catalog.json').read_text())
    by_id = {star_id(r): r for r in [*dense, *geometry]}
    target_sky = {star_id(r): np.array(by_id[star_id(r)]['sky'][0]) for r in target_rows}
    stars = []
    for key, star in by_id.items():
        if key in targets:
            if star['anchor'] != targets[key]['stamp']:
                raise ValueError(f'Stamp assignment changed for {key}')
            role = 'bright_test'
        else:
            # Guard against overlapping sky footprints even if the cached stamp names differ.
            difference = np.array(star['sky'][0])-np.array(list(target_sky.values()))
            distance = np.linalg.norm(difference*np.array([np.cos(np.radians(-69.2)), 1.]), axis=1)
            if star['anchor'] in excluded or np.any(distance*3600 < 6.):
                continue
            role = 'development' if star['patch'] in patches else 'auxiliary_controls'
        stars.append(dict(star, role=role))

    rows = sorted((r for r in manifest['results'] if r['status'] == 'verified'), key=lambda r: r['utc'])
    with np.load(archived(bright_archive/'bright_series.npz')) as original:
        time, segments, visits, raw = (original[k] for k in ('time', 'segments', 'visits', 'raw'))
    if (len(rows) != 438 or not np.array_equal(visits, [r['visit'] for r in rows])
            or not np.array_equal(segments, [r['segment'] for r in rows])):
        raise ValueError('Verified stamps differ from the original 438 visits')
    measurements = np.full((len(stars), 4, len(rows)), np.nan)
    saturated = np.zeros(len(stars), dtype=int)
    for j, row in enumerate(rows):
        components = {}
        measure(row, work/'repeat-audit', stars, points, models, saturated=saturated,
                aperture_components=components)
        for i, value in components.items():
            measurements[i, :, j] = value
        if (j+1) % 64 == 0 or j+1 == len(rows):
            record('error_component_visit_checkpoint', 'succeeded', verified=j+1, stars=len(stars))

    keep = np.zeros((len(stars), len(rows)), dtype=bool)
    original_summaries = read_csv(archived(bright_archive/'bright_precision.csv'))
    original_index = {star_id(r): int(r['index']) for r in original_summaries}
    for i, star in enumerate(stars):
        flux, err, inflation, alt = measurements[i]
        key = star_id(star)
        if star['role'] == 'bright_test':
            previous = raw[:, :, original_index[key], :2]
            good = good_flux(*previous[0].T) & good_flux(*previous[1].T)
            if (saturated[i] or not np.allclose(flux[good], previous[1, good, 0], rtol=1e-7, atol=1e-8)
                    or not np.allclose(np.hypot(err[good]*inflation[good], alt[good]), previous[1, good, 1],
                                      rtol=1e-7, atol=1e-8)):
                raise ValueError(f'Photometry changed while recovering error components for {key}')
        else:
            good = good_flux(flux, err) & (flux > 0) & (saturated[i] == 0)
        groups = [g for g in np.unique(segments[good]) if np.count_nonzero(good & (segments == g)) >= 6]
        keep[i] = good & np.isin(segments, groups)
        if star['role'] == 'bright_test' and keep[i].sum() != int(targets[key]['visits']):
            raise ValueError(f'Original visit mask did not reproduce for {key}')

    fields = ('patch', 'source', 'anchor', 'role', 'sky', 'crowding')
    write_json(output/'error_cohorts.json', [{name: s[name] for name in fields} for s in stars])
    save_npz(output/'error_components.npz', measurements=measurements, keep=keep, time=time,
             segments=segments, visits=visits)
    return dict(stars=len(stars), visits=len(visits),
                cohorts={role: sum(s['role'] == role for s in stars)
                         for role in ('development', 'auxiliary_controls', 'bright_test')})


def neighbor_pairs(time, segments):
    return (np.diff(time)*3600 <= 300) & (np.diff(segments) == 0)


def scaled_mad(values, axis=-1):
    return 1.4826*np.median(abs(values-np.median(values, axis=axis, keepdims=True)), axis=axis)


def error_summary(time, segments, flux, err, inflation, alternative):
    adjacent = neighbor_pairs(time, segments)
    if adjacent.sum() < 25:
        raise ValueError('Too few adjacent pairs to estimate scatter')
    level = float(np.median(flux))
    residuals = np.diff(flux)[adjacent]/level
    fractional = err/level
    offset = alternative/level
    return dict(visits=len(flux), pairs=int(adjacent.sum()),
                local_error=float(np.median(fractional)), ptp=float(scaled_mad(residuals)/np.sqrt(2)),
                formal_error=float(np.median(np.hypot(err*inflation, alternative))/level),
                core_inflation=float(np.median(inflation)), psf_offset=float(np.median(offset)),
                psf_variation=float(scaled_mad(offset)))


def scale_model(rows):
    nominal = np.array([r['local_error'] for r in rows])
    empirical = np.array([r['ptp'] for r in rows])
    if len(rows) < 8 or len({r['anchor'] for r in rows}) < 4:
        raise ValueError('Too few disjoint development footprints to fit the error scale')

    def residual(parameters):
        multiplier, floor = np.exp(parameters)
        return np.log(np.hypot(multiplier*nominal, floor)/empirical)

    fit = least_squares(residual, np.log([1., .003]), bounds=(np.log([.05, .00001]), np.log([20., .2])),
                        loss='soft_l1', f_scale=.25)
    if not fit.success:
        raise ValueError(f'Error scale calibration failed: {fit.message}')
    return tuple(np.exp(fit.x))


def segment_levels(flux, segments):
    level = np.empty_like(flux)
    for s in np.unique(segments):
        use = segments == s
        level[use] = np.median(flux[use])
    return level


def error_arms(time, segments, values, model, component):
    flux, err = values[:2]
    levels = segment_levels(flux, segments)
    use = neighbor_pairs(time, segments)
    relative_err = err/levels
    pair_err = np.hypot(relative_err[:-1], relative_err[1:])[use]
    unmodified = np.diff(flux/levels)[use]/pair_err
    self_scale = float(scaled_mad(unmodified))
    if self_scale <= 0 or not np.isfinite(self_scale):
        raise ValueError('Invalid point-to-point scale')
    multiplier, floor = model
    nominal = np.median(err)/np.median(flux)
    transfer = np.hypot(multiplier*nominal, floor)/nominal

    def rescale(depth):
        changes = np.diff(component, axis=0)[use]/pair_err[:, None]
        values = scaled_mad(unmodified[:, None] - depth*changes, axis=0)
        return self_scale/np.maximum(values, 1e-10)

    return ((err, None), (err*transfer, None), (err*self_scale, rescale))


def null_peaks(signal, err, design, time, segments, cube, seed, *, studentized):
    null = recenter_whitened(rotations(signal, segments, NULL_TRIALS, np.random.default_rng(seed)), err, segments)
    if studentized:
        adjacent = neighbor_pairs(time, segments)
        pair_error = np.hypot(err[1:], err[:-1])[adjacent]
        differences = np.diff(null*err, axis=1)[:, adjacent]/pair_error
        scale = scaled_mad(differences)
        null /= np.maximum(scale[:, None], 1e-10)
    exact = centered(cube, segments, err**-2).T/err
    exact /= np.maximum(np.linalg.norm(exact, axis=1, keepdims=True), 1e-15)
    fixed = np.random.default_rng(seed+1304).integers(0, len(exact), size=NULL_TRIALS)
    return peak(null, design)[0], -np.sum(null*exact[fixed], axis=1)


def threshold(null):
    return tuple(float(np.quantile(np.concatenate(scores), .99, method='higher'))
                 for scores in zip(*null, strict=True))


def run(output, record):
    for name in ('error_components.npz', 'error_cohorts.json'):
        sha(output/name, retries=5)
    stars = json.loads((output/'error_cohorts.json').read_text())
    with np.load(output/'error_components.npz') as saved:
        t, b, values, keep = (saved[k] for k in ('time', 'segments', 'measurements', 'keep'))

    usable = [j for j in range(len(stars)) if keep[j].sum() >= MIN_VISITS]
    summaries = {}
    for j in usable:
        take = keep[j]
        summaries[j] = dict(error_summary(t[take], b[take], *values[j][:, take]),
                            **{name: stars[j][name] for name in ('patch', 'source', 'anchor', 'role')})
    development = [j for j in usable if stars[j]['role'] == 'development']
    model = scale_model([summaries[j] for j in development])
    nominal_range = [float(f(summaries[j]['local_error'] for j in development)) for f in (min, max)]
    record('disjoint_error_model', 'succeeded', stars=len(development),
           multiplier=float(model[0]), floor=float(model[1]))

    cache = {arm: {} for arm in ARMS}
    crossfit = {}
    for j in development:
        fit = scale_model([summaries[i] for i in development if stars[i]['anchor'] != stars[j]['anchor']])
        crossfit[j] = fit
        take = keep[j]
        tt, bb, v = t[take], b[take], values[j][:, take]
        component, _ = templates(tt)
        cubes, _ = randomized_parameters(tt, stars[j]['source'])
        if not component.shape[1] or not cubes.shape[1]:
            continue
        for arm, (err, _) in zip(ARMS, error_arms(tt, bb, v, fit, cubes), strict=True):
            signal, error, design = prepare(bb, v[0], err, component)
            cache[arm][j] = null_peaks(signal, error, design, tt, bb, cubes, 814+j,
                                      studentized=arm == 'studentized')
    locked = {arm: threshold(list(cache[arm].values())) for arm in ARMS}
    record('disjoint_transit_null', 'succeeded', stars=len(cache[ARMS[0]]), thresholds=locked)

    results = []
    for j in usable:
        take = keep[j]
        tt, bb, v = t[take], b[take], values[j][:, take]
        component, periods = templates(tt)
        cubes, truth = randomized_parameters(tt, stars[j]['source'])
        if not component.shape[1] or not len(truth):
            continue
        row = summaries[j]
        for arm, (err, rescale) in zip(ARMS, error_arms(tt, bb, v, crossfit.get(j, model), cubes), strict=True):
            cutoff, exact = locked[arm]
            if row['role'] == 'development':
                cutoff, exact = threshold([v for i,v in cache[arm].items() if stars[i]['anchor'] != stars[j]['anchor']])
            signal, error, design = prepare(bb, v[0], err, component)
            result, = tested_injections(signal, error, bb, design, component, periods, cubes, truth, cutoff,
                                        exact, depths=(.01,), score_rescale=rescale)
            results.append(dict(row, **result, arm=arm, threshold=cutoff,
                                median_used_error=float(np.median(error))))
    csv_output(output/'error_calibrated_trials.csv', results)
    metrics = []
    for arm in ARMS:
        bright = [r for r in results if r['arm'] == arm and r['role'] == 'bright_test']
        if len(bright) != 8 or sum(r['covered'] for r in bright) != 2080 or sum(r['trials'] for r in bright) != 2560:
            raise ValueError('Frozen bright injection coverage changed')
        alerts = sum(r['baseline_alert'] for r in bright)
        aux = [r for r in results if r['arm'] == arm and r['role'] == 'auxiliary_controls']
        dev = [r for r in results if r['arm'] == arm and r['role'] == 'development']
        metrics.append(dict(arm=arm, stars=len(bright), alerts=alerts,
                            upper_95=float(beta.ppf(.95, alerts+1, len(bright)-alerts)) if alerts<len(bright) else 1.,
                            trials=2560, covered=2080, recovered=sum(r['recovered'] for r in bright),
                            exact_recovered=sum(r['oracle_recovered'] for r in bright),
                            median_exact_depth_error=float(np.median([r['median_exact_depth_error'] for r in bright])),
                            median_per_visit_error=float(np.median([r['median_used_error'] for r in bright])),
                            auxiliary_controls=len(aux), auxiliary_alerts=sum(r['baseline_alert'] for r in aux),
                            development_controls=len(dev), development_alerts=sum(r['baseline_alert'] for r in dev)))
    record('bright_error_replay', 'succeeded', metrics=metrics)
    return dict(development_stars=len(development), development_footprints=len({stars[j]['anchor'] for j in development}),
                development_error_range=nominal_range, scale_multiplier=float(model[0]), floor=float(model[1]),
                thresholds=locked, metrics=metrics, calibration='No bright-test star or auxiliary-control star trained the transfer or thresholds')
