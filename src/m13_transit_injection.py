"""Inject box transits in native outer M13 pixels and measure blind recovery."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import signal

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import norm

from expanded_photometry import to_epoch
from expanded_sample import stop, write_json
from m13_cadence_probe import ORIGIN, REFERENCE, selection
from m13_known_variables import digest
from m13_local_psf import prepare
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output, make_cutout

DEFAULT_DEPTH = 0.01
DURATIONS = (1.0, 2.0)
PERIODS = (4., 6., 8., 10., 12.)
INJECT_PHASES = np.arange(12)/12
SEARCH_PERIODS = np.arange(4., 12.01, 0.125)
SEARCH_PHASES = np.arange(48)/48
ALPHA = 0.01
EPHEMERIS_THRESHOLD = float(norm.isf(ALPHA))
MIN_VISITS = 6
MIN_IN = 2
MIN_OUT = 4
N_ISOLATED = 20
RESIDUAL_CUT = 15.


def transit_templates(hours, widths, periods, phases):
    parameters = np.array([(p, d, phase) for p in periods for d in DURATIONS for phase in phases])
    period, duration, phase = parameters.T[:, :, None, None]
    start = hours-widths/2
    end = hours+widths/2
    closest = np.round(hours/period-phase)
    centers = (closest+phase+np.array([-1., 0., 1.])[:, None])*period
    overlap = np.maximum(0, np.minimum(end, centers+duration/2) - np.maximum(start, centers-duration/2))
    fraction = np.clip(overlap.sum(axis=1) / widths, 0, 1)
    return parameters, np.round(fraction, 10)


def viable(templates):
    return ((templates >= 0.5).sum(axis=-1) >= MIN_IN) & ((templates < 1e-8).sum(axis=-1) >= MIN_OUT)


def profile_templates(templates, error):
    weights = 1/error**2
    centered = templates-np.average(templates, axis=-1, weights=weights)[..., None]
    information = np.sqrt(np.sum(centered**2*weights, axis=-1))
    return -centered*weights/information[..., None], information


def search_bank(templates, parameters, good, error):
    sampled = templates[:, good]
    valid = viable(sampled)
    profiles, indices = np.unique(sampled[valid], axis=0, return_index=True)
    if not len(profiles):
        return None
    tests, information = profile_templates(profiles, error)
    return (profiles, parameters[valid][indices], tests, information,
            float(norm.isf(ALPHA/len(profiles))))


def detect(bank, flux):
    if bank is None:
        return {'flag': False, 'snr': None, 'period_hr': None, 'depth': None}, None
    templates, parameters, tests, information, threshold = bank
    scores = tests @ flux
    best = int(np.argmax(scores))
    return ({'flag': bool(scores[best] >= threshold), 'snr': float(scores[best]),
             'period_hr': float(parameters[best, 0]), 'depth': float(scores[best]/information[best])},
            templates[best])


def select_isolated(positions, frames, aligned, pairs, record):
    dist, neighbors = cKDTree(positions).query(positions, k=2)
    used = {i for pair in pairs for i in pair['ids']}
    eligible = []
    # Consider both repeatable local profile samples and the same minimum core
    # coverage for every isolated control, without ranking light-curve scatter.
    for i in np.flatnonzero((dist[:, 1] > 9) & (dist[:, 1] <= 18)):
        if i+1 in used:
            continue
        j = int(neighbors[i, 1])
        if j+1 in used:
            continue
        peaks = []
        for frame, (xy, _) in zip(frames, aligned, strict=True):
            x, y = np.rint(xy[i]).astype(int)
            core = np.s_[y-3:y+4, x-3:x+4]
            if not np.any(frame[3][core]):
                peaks.append(float(np.max(frame[0][core])))
        if len(peaks) >= MIN_VISITS and np.median(peaks) > 0:
            eligible.append((float(np.median(peaks)), int(i)+1, j+1))
    eligible.sort()
    if len(eligible) < N_ISOLATED:
        raise ValueError(f'Only {len(eligible)} isolated target candidates')
    chosen = np.linspace(0, len(eligible)-1, N_ISOLATED).round().astype(int)
    isolated = [{'ids': [eligible[k][1], eligible[k][2]], 'targets': [eligible[k][1]],
                 'group': 'isolated'} for k in chosen]
    record('select_transit_targets', 'succeeded', blend_sites=len(pairs),
           isolated_targets=len(isolated), selection='isolated brightness ranks and clean core coverage',
           ids=[site['ids'] for site in pairs]+[site['targets'] for site in isolated])
    return isolated


def build_stamps(scene, site, record, *, verification_depth=None):
    ids = np.asarray(site['ids'])-1
    stamps = []
    for j, row in enumerate(scene['visits']):
        frame = scene['frames'][j]
        xy, offset = scene['aligned'][j]
        shift = np.array([scene['indicators'][j][k] for k in ('dx', 'dy')])
        xy = xy+shift
        catalog = np.vstack((xy[ids], np.delete(xy, ids, axis=0)))
        extra = (to_epoch(scene['ref'], scene['wcs'][j], scene['neighbors']) -
                 scene['bounds'][j][:2]+offset+shift)
        arguments = (catalog, extra, scene['models']['local'][j], scene['truth'][j],
                     scene['scale'][j], row['effective_exposure'], j)
        stamp = make_cutout(frame, *arguments, native_samples=True)
        stamps.append(stamp)
        if verification_depth is not None and j == 0:
            # Confirm that the cached projection equals a full refit after
            # changing the native image. The mask, PSF, sky basis and covariance
            # are held fixed for every injected and unmodified trial.
            depth_flux = verification_depth*max(float(stamp['flux'][0]), 1.)
            image, *other = frame
            changed = image.copy()
            left, bottom, right, top = stamp['native_region']
            region = changed[bottom:top, left:right]
            delta = np.zeros(region.size)
            delta[stamp['native_mask']] = -depth_flux*stamp['profiles'][0]*scene['scale'][j]
            region += delta.reshape(region.shape)
            refit = make_cutout((changed, *other), *arguments)
            projected = stamp['flux']-stamp['influence'] @ (depth_flux*stamp['profiles'][0])
            np.testing.assert_allclose(refit['flux'], projected, rtol=1e-8, atol=1e-8)
            record('verify_injected_pixel_refit', 'succeeded', target=int(ids[0])+1,
                   exposure=row['uid'], depth=verification_depth, max_flux_difference=float(np.max(np.abs(refit['flux']-projected))))
    return stamps


def target_trials(site, index, stamps, injected, search, floor, depths):
    flux = np.array([s['flux'][index] for s in stamps])
    chi2 = np.array([s['pixel_chi2'][index] for s in stamps])
    dq = np.array([s['dq'][index] for s in stamps])
    formal = np.array([s['error'][index] for s in stamps])
    good = ((dq == 0) & np.isfinite(chi2) & (chi2 < RESIDUAL_CUT) & np.isfinite(formal)
            & (formal > 0) & np.isfinite(flux) & (flux > 0))
    positive = flux[np.isfinite(flux) & (flux > 0)]
    reference = float(np.median(flux[good])) if good.any() else float(np.median(positive)) if len(positive) else None
    input_params, templates = injected
    bank = None
    if good.sum() >= MIN_VISITS:
        error = np.hypot(formal[good]*np.sqrt(np.maximum(chi2[good], 1))/reference, floor)
        normalized = flux[good]/reference
        bank = search_bank(*search, good, error)
    control, _ = detect(bank, flux[good]/reference if reference is not None else flux[good])
    residual = flux[good]/reference-1 if reference is not None else np.empty(0)
    control.update(target_id=site['ids'][index], group=site['group'], usable_visits=int(good.sum()),
                   searched=bank is not None, templates=len(bank[0]) if bank else 0,
                   reference_flux=reference,
                   relative_rms=float(np.sqrt(np.mean(residual**2))) if len(residual) >= MIN_VISITS else None,
                   relative_mad=float(1.4826*np.median(np.abs(residual-np.median(residual))))
                   if len(residual) >= MIN_VISITS else None,
                   median_relative_uncertainty=float(np.median(error)) if len(residual) >= MIN_VISITS else None)
    rows = []
    for (period, duration, phase), template in zip(input_params, templates, strict=True):
        coverage = int(np.count_nonzero((template >= 0.5) & good))
        testable = bool(bank is not None and viable(template[good]))
        if testable:
            coefficients, information = profile_templates(template[good], error)
            null_snr = float(coefficients @ normalized)
        else:
            null_snr = None
        for depth in depths:
            result, known_snr, ratio = None, None, None
            overlap = 0.
            modified = flux.copy()
            changed_epochs = 0
            if reference is not None:
                for j in np.flatnonzero(template > 0):
                    stamp = stamps[j]
                    original = stamp['native_rates']
                    native = original-depth*reference*template[j]*stamp['profiles'][index]
                    modified[j] += (stamp['influence'] @ (native-original))[index]
                    changed_epochs += 1
            if testable:
                values = modified[good]/reference
                result, measured = detect(bank, values)
                mask, guess = template[good] >= .5, measured >= .5
                overlap = float(np.count_nonzero(mask & guess)/np.count_nonzero(mask | guess))
                known_snr = float(coefficients @ values)
                ratio = (known_snr-null_snr)/(float(information)*depth)
            rows.append({'depth': depth, 'target_id': site['ids'][index], 'group': site['group'], 'period_hr': float(period),
                         'duration_hr': float(duration), 'phase': float(phase), 'usable_visits': int(good.sum()),
                         'sampled_in_transit': coverage, 'injected_exposures': changed_epochs, 'testable': testable, 'null_flagged': control['flag'],
                         'blind_flagged': result['flag'] if result else False,
                         'blind_snr': result['snr'] if result else None,
                         'best_period_hr': result['period_hr'] if result else None,
                         'sampled_window_overlap': overlap,
                         'blind_recovered': bool(result and result['flag'] and overlap >= .8 and not control['flag']),
                         'known_ephemeris_snr': known_snr, 'known_ephemeris_null_snr': null_snr,
                         'known_ephemeris_recovered': bool(known_snr is not None and known_snr >= EPHEMERIS_THRESHOLD
                                                           and null_snr < EPHEMERIS_THRESHOLD),
                         'depth_transfer_ratio': ratio})
    return rows, control


def summarize(rows, controls):
    testable = [r for r in rows if r['testable']]
    tested_nulls = [r for r in controls if r['searched']]
    ratio = [r['depth_transfer_ratio'] for r in testable]
    paired_snr = [r['known_ephemeris_snr']-r['known_ephemeris_null_snr'] for r in testable]
    return {'trials': len(rows), 'testable_trials': len(testable),
            'no_usable_in_transit_sample': sum(r['sampled_in_transit'] == 0 for r in rows),
            'blind_recovered': sum(r['blind_recovered'] for r in rows),
            'blind_alerts': sum(r['blind_flagged'] for r in rows),
            'known_ephemeris_recovered': sum(r['known_ephemeris_recovered'] for r in rows),
            'median_depth_transfer_ratio': float(np.median(ratio)) if ratio else None,
            'median_paired_snr_gain': float(np.median(paired_snr)) if paired_snr else None,
            'control_light_curves': len(controls), 'searched_controls': len(tested_nulls),
            'control_false_alerts': sum(r['flag'] for r in tested_nulls),
            'matched_control_windows': len(testable),
            'matched_control_window_alerts': sum(r['known_ephemeris_null_snr'] >= EPHEMERIS_THRESHOLD
                                                 for r in testable)}


def read_verified_probe(path, record, *, spread=False):
    if path is None:
        return []
    catalog = json.loads(path.read_text())
    rows = catalog['exposures']
    expected = {row['uid']: row['path'] for row in selection(spread)}
    if (catalog['verified'] != len(expected) or len(rows) != len(expected)
            or catalog['reference'] != REFERENCE or catalog['origin_xy'] != ORIGIN.tolist()
            or {r['uid'] for r in rows} != expected.keys()
            or any(r['path'] != expected[r['uid']]
                   or r['detector'] != 'WFI14' or not r.get('sha256') for r in rows)):
        raise ValueError('Expected all selected and verified WFI14 exposures')
    record('verify_cadence_probe_inventory', 'succeeded', sha256=digest(path), spread=spread,
           exposures=[r['uid'] for r in rows], reference=REFERENCE)
    return rows


def matched_control_noise(baseline, expanded):
    metrics = ('relative_rms', 'relative_mad', 'median_relative_uncertainty', 'usable_visits')
    old = {r['target_id']: r for r in baseline if r['searched']}
    new = {r['target_id']: r for r in expanded if r['searched']}
    common = sorted(old.keys() & new.keys())
    return {'matched_control_ids': common,
            **{label: {metric: float(np.median([rows[i][metric] for i in common])) if common else None
                       for metric in metrics} for label, rows in (('baseline', old), ('expanded', new))}}


def run(args, record):
    record('verify_manifest', 'succeeded', sha256=digest(args.data/'m13-f146/manifest.json'))

    def choose_controls(positions, frames, aligned, pairs):
        return select_isolated(positions, frames, aligned, pairs, record)

    probe = read_verified_probe(args.probe_report, record)
    spread = read_verified_probe(args.spread_report, record, spread=True)
    extra = probe + spread
    scene = prepare(args, record, select_additional_targets=choose_controls, additional_visits=extra)
    visits = scene['visits']
    starts = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    widths = np.array([row['effective_exposure'] for row in visits])/3600
    hours = (starts-starts[0])/3600+widths/2
    injected = transit_templates(hours, widths, PERIODS, INJECT_PHASES)
    search_params, search_templates = transit_templates(hours, widths, SEARCH_PERIODS, SEARCH_PHASES)
    search = (search_templates, search_params)
    sites = [dict(site, group='blend', targets=site['ids']) for site in scene['sites']] + scene['extra_sites']
    record('define_transit_search', 'succeeded', injection_depths=args.depths, injected_periods_hr=list(PERIODS),
           durations_hr=list(DURATIONS), phases=len(INJECT_PHASES), templates=len(search_params),
           per_light_curve_alpha=ALPHA, fractional_floor=scene['floor'],
           minimum_visits=MIN_VISITS, minimum_in_transit=MIN_IN, minimum_out_of_transit=MIN_OUT)
    rows, controls = [], []
    original_rows, original_controls = [], []
    probe_ids = {row['uid'] for row in probe}
    spread_ids = {row['uid'] for row in spread}
    excluded_from_baseline = spread_ids if spread else probe_ids
    baseline_label = 'denser_subset' if spread else 'original_subset'
    original = np.array([row['uid'] not in excluded_from_baseline for row in visits])
    original_injected = (injected[0], injected[1][:, original])
    original_search = (search[0][:, original], search[1])
    for k, site in enumerate(sites):
        stamps = build_stamps(scene, site, record, verification_depth=max(args.depths) if k == 0 else None)
        for index in range(len(site['targets'])):
            trials, null = target_trials(site, index, stamps, injected, search, scene['floor'], args.depths)
            rows.extend(trials)
            controls.append(null)
            if extra:
                original_trials, original_null = target_trials(
                    site, index, [stamp for stamp, keep in zip(stamps, original, strict=True) if keep],
                    original_injected, original_search, scene['floor'], args.depths)
                original_rows.extend(original_trials)
                original_controls.append(original_null)
            by_depth = {str(depth): summarize([r for r in trials if r['depth'] == depth], [null])
                        for depth in args.depths}
            record('transit_target', 'succeeded', target_id=null['target_id'], group=site['group'],
                   usable_visits=null['usable_visits'], by_depth=by_depth)
    csv_output(args.output/'transit_trials.csv', rows)
    csv_output(args.output/'transit_controls.csv', controls)
    depth_results = {}
    for depth in args.depths:
        at_depth = [r for r in rows if r['depth'] == depth]
        metrics = summarize(at_depth, controls)
        groups = {name: summarize([r for r in at_depth if r['group'] == name],
                                  [r for r in controls if r['group'] == name])
                  for name in ('blend', 'isolated')}
        depth_results[str(depth)] = {'overall': metrics, 'groups': groups,
                                     'by_duration_hr': {str(d): summarize(
                                         [r for r in at_depth if r['duration_hr'] == d], controls)
                                         for d in DURATIONS}}
        record('transit_depth_result', 'succeeded', depth=depth, **metrics)
    report = {'depths': args.depths, 'exposures': [row['uid'] for row in visits], 'floor': scene['floor'],
              'injected_periods_hr': PERIODS, 'durations_hr': DURATIONS, 'by_depth': depth_results}
    if extra:
        csv_output(args.output/f'transit_trials_{baseline_label}.csv', original_rows)
        csv_output(args.output/f'transit_controls_{baseline_label}.csv', original_controls)
        report['probe_exposures'] = sorted(probe_ids)
        if spread:
            report['spread_exposures'] = sorted(spread_ids)
        report[baseline_label] = {str(depth): summarize(
            [r for r in original_rows if r['depth'] == depth], original_controls) for depth in args.depths}
        report['matched_control_noise'] = matched_control_noise(original_controls, controls)
        record('compare_cadence_subset', 'succeeded', baseline=baseline_label,
               metrics=report[baseline_label], noise=report['matched_control_noise'])
    if len(args.depths) == 1:
        depth = args.depths[0]
        report.update(depth=depth, **depth_results[str(depth)])
    write_json(args.output/'transit_recovery.json', report)
    record('write_transit_recovery', 'succeeded', depths=len(depth_results), trials=len(rows),
           controls=len(controls))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('data', 'previous', 'comparison', 'output'):
        parser.add_argument(f'--{name}', type=Path, default=Path('/')/name)
    parser.add_argument('--probe-report', type=Path,
                        help='Verified archive probe to add to the original twelve exposures')
    parser.add_argument('--spread-report', type=Path,
                        help='Verified sample across the seven other M13 visits, with --probe-report')
    parser.add_argument('--depths', type=float, nargs='+', default=[DEFAULT_DEPTH],
                        help='One or more fractional depths (0.01 is a 1%% dip)')
    args = parser.parse_args()
    if args.spread_report is not None and args.probe_report is None:
        parser.error('--spread-report requires --probe-report')
    if any(not 0 < depth < 1 for depth in args.depths) or len(set(args.depths)) != len(args.depths):
        parser.error('--depths must be distinct fractions strictly between zero and one')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'm13_native_transit_injections') as record:
        with resource_log(args.output/'resources.csv', working_set_guard=True) as metrics:
            run(args, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
