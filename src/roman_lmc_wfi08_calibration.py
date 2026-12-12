"""Calibrate the fixed WFI08 PSF wings with nearby stars, then replay the locked signal."""

import csv
import json
from pathlib import Path

from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.spatial.distance import cdist

from expanded_sample import write_json
from real_photometry import sources
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_two_leads import LEADS, WORK, early_models, open_stamp, pixel_scene, stamp
from roman_lmc_wfi08_transfer import (
    MINIMUM_PSF_POWER, SOURCE, WING_ANNULUS, freeze, inject_check, sensitivity, wing_fit,
)
from validate_source import csv_output

PREVIOUS = Path('/previous-wing')
MIN_CALIBRATORS = 3
MIN_PAIRED_VISITS = 12
MIN_HOLDOUT_VISITS = 8
MIN_HOLDOUT_STARS = 4
MIN_CORE_SNR = 10
MAX_CORE_SCATTER = 0.15
MAX_COMPARISONS = 32
SCENE_RADIUS = 23
MIN_TARGET_DISTANCE = 32
METRICS = ('flux', 'error', 'response')


def quantiles(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    return np.quantile(values, [0.1, 0.5, 0.9]).tolist() if len(values) else None


def robust_scatter(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def comparison_catalog(rows, target_sky):
    """Select recurring detections at fixed sky positions using six reference visits."""
    reference_rows = [rows[i] for i in np.linspace(0, len(rows)-1, 6, dtype=int)]
    with open_stamp(reference_rows[0]) as reference:
        wcs = reference['wcs']
        origin = np.asarray(reference_rows[0]['bounds'])
        target_xy = np.asarray(wcs.invert(*target_sky.T, with_bounding_box=False)).T - origin
        detections = []
        for row in reference_rows:
            frame, _ = stamp(row, target_sky)
            _, sky, scatter = sigma_clipped_stats(frame[0], mask=frame[3])
            catalog, xy = sources(frame[0] - sky, frame[3], scatter)
            with open_stamp(row) as item:
                world = item['wcs'](*(xy + row['bounds']).T)
            xy = np.asarray(wcs.invert(*world, with_bounding_box=False)).T - origin
            detections.append((xy, np.asarray(catalog['flux'])))
        points = np.concatenate([xy for xy, _ in detections])
        fluxes = np.concatenate([flux for _, flux in detections])
        used = np.zeros(len(points), dtype=bool)
        reference_xy, peak_flux = [], []
        for i in np.argsort(-fluxes, kind='stable'):
            if used[i]:
                continue
            group = (~used) & (np.linalg.norm(points - points[i], axis=1) < 0.85)
            used |= group
            if group.sum() >= 3:
                reference_xy.append(np.median(points[group], axis=0))
                peak_flux.append(np.median(fluxes[group]))
        xy = np.asarray(reference_xy)
        distinct = cdist(xy, target_xy).min(axis=1) > 1.1
        xy, peak_flux = xy[distinct], np.asarray(peak_flux)[distinct]
        sky = np.vstack([target_sky, np.asarray(wcs(*(xy+origin).T)).T])
    all_xy = np.vstack([target_xy, xy])
    distances = cdist(all_xy, all_xy)
    np.fill_diagonal(distances, np.inf)
    edge = np.min(np.c_[xy, np.asarray(frame[0].shape[::-1])-1-xy], axis=1)
    offset = len(target_xy)
    eligible = (distances[offset:, 0] >= MIN_TARGET_DISTANCE) & (edge >= 18) & (
        distances[offset:].min(axis=1) >= 4)
    ranked = np.argsort(-peak_flux, kind='stable')
    candidates = ranked[eligible[ranked]][:MAX_COMPARISONS] + offset
    candidates = candidates[np.argsort(distances[candidates, 0], kind='stable')]
    neighborhoods = {i: np.r_[i, np.flatnonzero(distances[i] <= SCENE_RADIUS)]
                     for i in [0, *candidates]}
    return sky, distances[:, 0], candidates, neighborhoods


def fit_values(scene):
    if scene is None:
        return [np.nan] * len(METRICS)
    return [scene[0][0, 0], scene[0][1, 0], scene[1][0]]


def extract(rows, sky, target_count, candidates, neighborhoods, psfs, contract, norm, record):
    wings = {arm: [] for arm in ('two_component', 'expanded_scene')}
    expanded_core, core, wing, replay, geometry = [], [], [], [], []
    for j, row in enumerate(rows):
        frame, xy = stamp(row, sky)
        target_xy = xy[neighborhoods[0]]
        raw = wing_fit(frame, xy[:target_count], psfs)
        expanded = wing_fit(frame, target_xy, psfs)
        strict = pixel_scene(frame, target_xy, *psfs)
        wings['two_component'].append(fit_values(raw))
        wings['expanded_scene'].append(fit_values(expanded))
        expanded_core.append(fit_values(strict))
        if raw is not None or expanded is not None:
            flags = ~frame[3]
            y, x = np.indices(flags.shape)
            radius = np.hypot(x-xy[0, 0], y-xy[0, 1])
            geometry.append(dict(
                visit=row['visit'], usable_core_pixels=int(np.count_nonzero(flags & (radius <= WING_ANNULUS[0]))),
                expanded_reduced_chi2=None if expanded is None else expanded[3],
                two_component_reduced_chi2=None if raw is None else raw[3],
                two_component_wing_template_fraction=None if raw is None else raw[2][0],
            ))
        visit_core, visit_wing = [], []
        for i in candidates:
            centers = xy[neighborhoods[i]]
            visit_core.append(fit_values(pixel_scene(frame, centers, *psfs)))
            visit_wing.append(fit_values(wing_fit(frame, centers, psfs)))
        core.append(visit_core)
        wing.append(visit_wing)
        if expanded is not None and len(replay) < 12 and (not replay or j-replay[-1][0] >= 12):
            amount = (-1)**len(replay)*norm*contract['semi_amplitude_fraction']
            error = inject_check(frame, target_xy, psfs, expanded, amount, minimum_psf_power=MINIMUM_PSF_POWER,
                                 wing_annulus=WING_ANNULUS)
            replay.append((j, error))
        if (j+1) % 54 == 0:
            record('wfi08_calibration_fit_checkpoint', 'succeeded', visits=j+1, comparison_candidates=len(candidates))
    arrays = {name: np.asarray(values).T for name, values in wings.items()}
    return arrays, np.asarray(expanded_core).T, np.asarray(core), np.asarray(wing), replay, geometry


def ensemble(core, wing, candidates, sky, distance, record):
    """Measure throughput on strict-core visits and constrain visit gains on different stars."""
    fit_rows = []
    full = core[:, :, 0]
    clean = np.isfinite(full) & (full > MIN_CORE_SNR * core[:, :, 1])
    wing_flux = wing[:, :, 0]
    cores, ratios, selected = [], [], []
    for i, candidate in enumerate(candidates):
        values = full[clean[:, i], i]
        paired = clean[:, i] & np.isfinite(wing_flux[:, i])
        baseline = float(np.median(values)) if len(values) else np.nan
        scatter = robust_scatter(values)/baseline if len(values) else np.nan
        ratio = (wing_flux[paired, i] / full[paired, i])
        gain = float(np.median(ratio)) if len(ratio) else np.nan
        use = len(ratio) >= MIN_PAIRED_VISITS and scatter <= MAX_CORE_SCATTER and gain > 0
        group = ('calibration' if len(selected) % 2 == 0 else 'holdout') if use else 'ineligible'
        if use:
            selected.append(i)
            cores.append(baseline)
            ratios.append(gain)
        fit_rows.append(dict(
            comparison=int(candidate), ra_deg=float(sky[candidate, 0]), dec_deg=float(sky[candidate, 1]),
            target_distance_px=float(distance[candidate]), group=group, strict_visits=len(values),
            paired_visits=int(paired.sum()), strict_flux_median=baseline, strict_relative_mad=scatter,
            paired_wing_to_core_median=gain,
        ))
    if len(selected) < 2*MIN_CALIBRATORS:
        raise ValueError(f'Insufficient stable comparison stars: {len(selected)}')
    curves = wing_flux[:, selected] / np.asarray(cores)
    ratios = np.asarray(ratios)
    static = float(np.median(ratios[::2]))
    # Use strict-core references for the frame gain, without fitting the noisier wings twice.
    reference = np.where(clean[:, selected[::2]], full[:, selected[::2]], np.nan) / np.asarray(cores[::2])
    counts = np.isfinite(reference).sum(axis=1)
    gain = np.full(len(curves), np.nan)
    sufficient = counts >= MIN_CALIBRATORS
    gain[sufficient] = static * np.nanmedian(reference[sufficient], axis=1)
    gain[~np.isfinite(gain) | (gain <= 0)] = np.nan
    held = curves[:, 1::2]
    same_visits = np.isfinite(gain)[:, None] & np.isfinite(held)
    held_rows = []
    for i, column in enumerate(held.T):
        use = same_visits[:, i]
        if use.sum() >= MIN_HOLDOUT_VISITS:
            held_rows.append(dict(
                comparison=int(candidates[selected[2*i+1]]), visits=int(use.sum()),
                raw_median=float(np.median(column[use])),
                static_median=float(np.median(column[use]/static)),
                visit_gain_median=float(np.median(column[use]/gain[use])),
                static_relative_mad=robust_scatter(column[use]/static)/abs(np.median(column[use]/static)),
                visit_gain_relative_mad=robust_scatter(column[use]/gain[use])/abs(np.median(column[use]/gain[use])),
            ))
    before = float(np.median([r['static_relative_mad'] for r in held_rows])) if held_rows else None
    after = float(np.median([r['visit_gain_relative_mad'] for r in held_rows])) if held_rows else None
    visit_gain_validated = len(held_rows) >= MIN_HOLDOUT_STARS and after < before
    result = dict(
        calibration_stars=len(ratios[::2]), held_out_stars=len(ratios[1::2]),
        held_out_stars_with_shared_visits=len(held_rows), constant_gain=static,
        calibration_paired_gain_q10_q50_q90=quantiles(ratios[::2]),
        held_out_paired_gain_q10_q50_q90=quantiles(ratios[1::2]),
        held_out_static_relative_mad_median=before, held_out_visit_gain_relative_mad_median=after,
        visit_gain_q10_q50_q90=quantiles(gain), visit_gain_available=int(np.isfinite(gain).sum()),
        preferred_gain='per_visit' if visit_gain_validated else 'constant',
    )
    record('wfi08_comparison_calibration', 'succeeded', **result)
    csv_output(WORK/'wfi08_calibration_stars.csv', fit_rows)
    csv_output(WORK/'wfi08_calibration_holdout.csv', held_rows, fields=(
        'comparison', 'visits', 'raw_median', 'static_median', 'visit_gain_median',
        'static_relative_mad', 'visit_gain_relative_mad',
    ))
    return result, gain, counts


def run(record):
    contract, layout, times, flux, _, norm = freeze(fixed_wings=True)
    products = json.loads(archived(LEADS/'lead_m_products.json').read_text())
    early = {r['visit']: r for batch in products for r in batch['results']
             if r['source'] == SOURCE and r['detector'] == 'WFI08'}
    if set(early) != set(contract['early_visits']):
        raise ValueError('WFI08 acquisition differs from the frozen scene index')
    rows = [early[visit] for visit in contract['early_visits']]
    previous_path = archived(PREVIOUS/'wfi08_visit_photometry.csv')
    with previous_path.open() as stream:
        previous = list(csv.DictReader(stream))
    if [r['visit'] for r in previous] != contract['early_visits']:
        raise ValueError('Archived wing visits differ from the frozen scene index')

    target_sky = np.array([c['sky'] for c in layout['components']])
    sky, distance, candidates, neighborhoods = comparison_catalog(rows, target_sky)
    contract.update(previous_wing_sha256=sha(previous_path), minimum_paired_visits=MIN_PAIRED_VISITS,
                    minimum_core_snr=MIN_CORE_SNR, maximum_core_relative_mad=MAX_CORE_SCATTER,
                    minimum_calibrators_per_visit=MIN_CALIBRATORS, target_isolation_px=MIN_TARGET_DISTANCE,
                    minimum_holdout_visits=MIN_HOLDOUT_VISITS, minimum_holdout_stars=MIN_HOLDOUT_STARS,
                    comparison_scene_radius_px=SCENE_RADIUS, comparison_candidates=candidates.tolist(),
                    target_scene_sky_deg=sky[neighborhoods[0]].tolist())
    write_json(WORK/'wfi08_transfer_freeze.json', contract)
    record('wfi08_calibration_frozen', 'succeeded', input_visits=len(rows), candidates=len(candidates),
           target_scene_components=len(neighborhoods[0]), period_hours=contract['period_hours'])
    psfs = early_models(rows, target_sky, record)
    arms, expanded_core, core, wing, replay, geometry = extract(
        rows, sky, len(target_sky), candidates, neighborhoods, psfs, contract, norm, record)
    raw = arms['two_component']
    expanded = arms['expanded_scene']
    for k, key in enumerate(METRICS):
        prior = np.array([float(row[f'fixed_wings_{key}'] or 'nan') for row in previous])
        np.testing.assert_allclose(raw[k], prior, rtol=1e-8)

    calibration, gain, count = ensemble(core, wing, candidates, sky, distance, record)
    static = calibration['constant_gain']
    arms['constant_gain_only'] = raw / static
    arms['expanded_constant_gain'] = expanded / static
    arms['expanded_visit_gain'] = expanded / gain
    replay_errors = [error for _, error in replay]
    if not replay_errors or max(replay_errors) > 1e-8:
        raise ValueError('The explicit native-pixel perturbation disagrees with the projected wing fit')

    paired = np.isfinite(raw[0]) & np.isfinite(flux)
    paired_scene = np.isfinite(raw[0]) & np.isfinite(expanded[0])
    shared = paired_scene & np.isfinite(gain)
    same_core = np.isfinite(flux) & paired_scene
    same_expanded_core = same_core & np.isfinite(expanded_core[0]) & (expanded_core[0] > 0)
    diagnostics = dict(
        paired_raw_and_strict_visits=int(paired.sum()), raw_over_core_q10_q50_q90=quantiles(raw[0, paired]/flux[paired]),
        paired_scene_visits=int(paired_scene.sum()),
        expanded_minus_raw_over_strict_median_q10_q50_q90=quantiles((expanded[0, paired_scene]-raw[0, paired_scene])/norm),
        q10_q50_q90_raw_over_core_shared=quantiles(raw[0, same_core]/flux[same_core]),
        q10_q50_q90_expanded_over_core_shared=quantiles(expanded[0, same_core]/flux[same_core]),
        q10_q50_q90_expanded_calibrated_over_core_shared=quantiles(expanded[0, same_core]/(static*flux[same_core])),
        expanded_core_over_archived_core_q10_q50_q90=quantiles(expanded_core[0, same_expanded_core]/flux[same_expanded_core]),
        expanded_wings_over_own_core_q10_q50_q90=quantiles(expanded[0, same_expanded_core]/expanded_core[0, same_expanded_core]),
        raw_wing_template_fraction_q10_q50_q90=quantiles([
            row['two_component_wing_template_fraction'] for row in geometry if row['two_component_wing_template_fraction'] is not None
        ]),
        strict_and_both_scene_visits=int(same_core.sum()),
        pixel_replay_count=len(replay_errors), pixel_replay_max_relative_error=max(replay_errors),
    )
    record('wfi08_throughput_diagnosis', 'succeeded', **diagnostics)
    result = dict(calibration=calibration, diagnostics=diagnostics,
                  arms={name: sensitivity(contract, times, values, norm) for name, values in arms.items()},
                  shared_visits=int(shared.sum()), scene_shared_visits=int(paired_scene.sum()),
                  matched={name: sensitivity(contract, times[shared], values[:, shared], norm)
                           for name, values in arms.items()},
                  matched_constant={name: sensitivity(contract, times[paired_scene], arms[name][:, paired_scene], norm)
                                    for name in ('two_component', 'constant_gain_only', 'expanded_constant_gain')})
    visit_rows = []
    for j, row in enumerate(rows):
        visit_rows.append(dict(
            visit=row['visit'], elapsed_hours=times[j], strict_core_flux=flux[j],
            expanded_core_flux=expanded_core[0, j],
            comparison_stars=int(count[j]), visit_gain=gain[j],
            **{f'{arm}_{metric}': values[k, j] for arm, values in arms.items()
               for k, metric in enumerate(METRICS)},
        ))
    csv_output(WORK/'wfi08_calibration_visits.csv', visit_rows)
    csv_output(WORK/'wfi08_calibration_scene_geometry.csv', geometry)
    write_json(WORK/'wfi08_calibration_results.json', result)
    record('wfi08_calibrated_injection', 'succeeded', shared_visits=int(shared.sum()), arms={
        name: {block: outcome['mean_recovery_across_phases'] for block, outcome in summary['by_block_minutes'].items()}
        for name, summary in result['arms'].items()
    })
