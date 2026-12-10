"""Diagnose TESS transit-like alerts and validate additional vetoes."""

import argparse
from io import BytesIO
from itertools import product
import csv
import json
from pathlib import Path
import signal

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

import tess_blind_benchmark as base
import tess_native_transits as native
from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


AUDIT_IDS = {197866263, 207211020, 365299360, 25153167, 471012349}
PHASES = np.linspace(.20, .80, 13)
RULES = tuple(product((.10, .20, .35, None), (.20, .35, .60, None),
                      (4., 6., None), (False, True)))
CHANNELS = ('SAP_FLUX', 'SAP_BKG', 'MOM_CENTR1', 'MOM_CENTR2', 'POS_CORR1', 'POS_CORR2')


def read_channels(data, row):
    raw = (data / row['product']).read_bytes()
    if base.digest(raw) != row['sha256']:
        raise ValueError(f"Checksum mismatch for TIC {row['tic']}")
    t, flux, error, mag, coverage = base.read_curve(BytesIO(raw), row['sector'], row['tic'])
    with fits.open(BytesIO(raw), memmap=False) as hdus:
        table = hdus[1].data
        time = np.asarray(table['TIME'])
        finite = np.flatnonzero(np.isfinite(time))
        ordered = finite[np.argsort(time[finite])]
        ix = np.searchsorted(time[ordered], t)
        ix = ordered[ix]
        if not np.array_equal(time[ix], t):
            raise ValueError('Could not align telemetry to selected light curve cadences')
        channels = {key: np.array(table[key][ix], dtype=float) for key in CHANNELS if key in table.names}
        if 'SAP_FLUX_ERR' in table.names:
            channels['SAP_FLUX_ERR'] = np.array(table['SAP_FLUX_ERR'][ix], dtype=float)
        crowd = float(hdus[1].header.get('CROWDSAP', hdus[0].header.get('CROWDSAP', 1.)))
    crowd = min(1., max(0., crowd)) if np.isfinite(crowd) else 1.
    return t, flux, error, mag, coverage, channels, crowd


def combined(events):
    if len(events) < 3:
        return None
    depth, variance = native.mean_depth(events)
    chi2 = sum(((item['depth'] - depth) / item['error'])**2 for item in events)
    error = float(np.sqrt(variance * max(1., chi2 / (len(events) - 1))))
    return depth, error, depth / error


def fit_sequence(t, flux, error, period, epoch, duration):
    lo = int(np.ceil((t[0] - epoch - duration / 2) / period))
    hi = int(np.floor((t[-1] - epoch + duration / 2) / period))
    events = []
    for cycle in range(lo, hi + 1):
        result = native.fit_event(t, flux, error, epoch + cycle * period, duration)
        if result is not None:
            events.append(result)
    return combined(events)


def secondary(t, flux, error, period, epoch, duration):
    # Exclude the primary from both trial secondaries and their local baselines.
    keep = ~base.phase_mask(t, period, epoch, 1.3 * duration)
    results = []
    for phase in PHASES:
        trial = fit_sequence(t[keep], flux[keep], error[keep], period, epoch + phase * period, duration)
        if trial is not None:
            results.append((float(phase), *trial))
    return max(results, key=lambda r: r[3]) if results else (None,) * 4


def harmonic(t, flux, error, period, epoch, duration):
    omit = base.phase_mask(t, period, epoch, 1.3 * duration)
    t, flux, error = t[~omit], flux[~omit], error[~omit]
    phases = ((t - epoch) / period) % 1
    slots = np.floor(phases * 40).astype(int)
    samples, weights = [], []
    for slot in range(40):
        keep = slots == slot
        if keep.sum() < 10:
            continue
        values = flux[keep]
        # Robust means suppress isolated dips and outliers outside the primary.
        center = np.median(values)
        scatter = max(native.mad(values), np.median(error[keep]))
        samples.append((float(np.mean(phases[keep])), float(center)))
        weights.append(scatter / np.sqrt(keep.sum()))
    if len(samples) < 25:
        return None, None
    phase, values = np.array(samples).T
    phi = 2 * np.pi * phase
    design = np.column_stack((np.ones(len(phi)), np.sin(phi), np.cos(phi),
                              np.sin(2 * phi), np.cos(2 * phi)))
    noise = np.array(weights)
    coef, formal = native.weighted_fit(design, values, noise)
    inflation = np.sqrt(max(1., np.sum(((values - design @ coef) / noise)**2) / (len(values) - 5)))
    amplitudes = [np.hypot(*coef[1:3]), np.hypot(*coef[3:5])]
    index = int(np.argmax(amplitudes))
    amplitude = amplitudes[index]
    # Use the larger diagonal error in each harmonic as a conservative approximation.
    sigma = max(formal[1 + 2 * index:3 + 2 * index]) * inflation
    return float(amplitude), float(amplitude / sigma)


def auxiliary_signal(t, values, period, epoch, duration, *, flux_error=None):
    good = np.isfinite(values)
    if flux_error is not None:
        good &= np.isfinite(flux_error) & (flux_error > 0) & (values > 0)
    if good.sum() < 100:
        return None
    x = t[good]
    y = values[good]
    if flux_error is None:
        center = np.median(y)
        scatter = native.mad(y)
        if scatter <= 0:
            return None
        y = 100 + (y - center) / scatter
        nearby = np.diff(x) < 1.5 * native.EXPOSURE
        err = native.mad(np.diff(y)[nearby]) / np.sqrt(2) if nearby.any() else 1.
        sigma = np.full_like(y, max(err, 1e-6))
    else:
        scale = np.median(y)
        y = y / scale
        sigma = flux_error[good] / scale
    return fit_sequence(x, y, sigma, period, epoch, duration)


def diagnostics(t, flux, error, channels, crowd, fit):
    p, epoch, duration = fit['period_days'], fit['epoch_offset_days'], fit['duration_hours'] / 24
    depth = max(fit['native_depth'] or 0., 1e-6)
    phase, sec, sec_err, sec_snr = secondary(t, flux, error, p, epoch, duration)
    amp, amp_snr = harmonic(t, flux, error, p, epoch, duration)
    result = {'secondary_phase': phase, 'secondary_depth': sec, 'secondary_error': sec_err,
              'secondary_snr': sec_snr, 'secondary_ratio': sec / depth if sec is not None else None,
              'harmonic_amplitude': amp, 'harmonic_snr': amp_snr,
              'harmonic_ratio': amp / depth if amp is not None else None,
              'crowdsap': crowd}
    sap = None
    if {'SAP_FLUX', 'SAP_FLUX_ERR'} <= channels.keys():
        sap = auxiliary_signal(t, channels['SAP_FLUX'], p, epoch, duration,
                               flux_error=channels['SAP_FLUX_ERR'])
    result.update(sap_depth=sap[0] if sap else None, sap_error=sap[1] if sap else None,
                  sap_snr=sap[2] if sap else None,
                  sap_shortfall_snr=(crowd * depth - sap[0]) / sap[1] if sap else None)
    deltas = {}
    for field in CHANNELS[1:]:
        values = channels.get(field)
        if values is not None and field.startswith('MOM_CENTR'):
            pointing = channels.get('POS_CORR' + field[-1])
            if pointing is not None and np.isfinite(pointing).sum() >= 100:
                values = values - pointing
        scan = auxiliary_signal(t, values, p, epoch, duration) if values is not None else None
        deltas[field.lower() + '_snr'] = scan[2] if scan else None
    result.update(deltas)
    return result


def veto(diag, rule):
    secondary_limit, harmonic_limit, telemetry_limit, sap_check = rule
    hits = []
    if (secondary_limit is not None and (diag['secondary_snr'] or 0) >= 5
            and (diag['secondary_ratio'] or 0) >= secondary_limit):
        hits.append('secondary_eclipse')
    if (harmonic_limit is not None and (diag['harmonic_snr'] or 0) >= 5
            and (diag['harmonic_ratio'] or 0) >= harmonic_limit):
        hits.append('phase_modulation')
    if telemetry_limit is not None:
        for key in ('sap_bkg_snr', 'mom_centr1_snr', 'mom_centr2_snr', 'pos_corr1_snr', 'pos_corr2_snr'):
            if abs(diag[key] or 0.) >= telemetry_limit:
                hits.append(key)
    if sap_check and (diag['sap_shortfall_snr'] or 0) >= 5 and (diag['sap_snr'] or 0) < 3:
        hits.append('sap_unconfirmed')
    return hits


def fresh_rule(calibration):
    report = json.loads(calibration.read_text())
    chosen = report['chosen']
    return chosen['max_odd_even_snr'], chosen['max_odd_even_fraction']


def transform_sap(channels, crowd, mask):
    if 'SAP_FLUX' not in channels:
        return channels
    return {**channels, 'SAP_FLUX': channels['SAP_FLUX'] * (1 - crowd * base.DEPTH * mask)}


def measure(t, flux, error, channels, crowd, parity):
    result, _ = native.native_measure(t, flux, error)
    alerts = native.alert(result, *parity)
    checks = diagnostics(t, flux, error, channels, crowd, result) if alerts else None
    return result, checks


def trials(data, parity, record):
    stars = [r for r in base.load_manifest(data) if r['cohort'] == 'benchmark']
    rows = []
    for ordinal, star in enumerate(stars):
        time, flux, error, mag, coverage, channels, crowd = read_channels(data, star)
        t = time - time[0]
        period, _, _, mask, count = base.inject(t, star['tic'], ordinal)
        null, null_checks = measure(t, flux, error, channels, crowd, parity)
        mod, mod_checks = measure(t, flux * (1 - base.DEPTH * mask), error,
                                  transform_sap(channels, crowd, mask), crowd, parity)
        matches, overlap = native.period_match(t, period, mask, mod)
        evaluable = count >= base.MIN_EVENTS
        row = {'tic': star['tic'], 'sector': star['sector'], 'tess_mag': mag, 'coverage_fraction': coverage,
               'injected_period_days': period, 'evaluable': evaluable, 'overlap': overlap,
               'base_alert': null_checks is not None,
               'base_recovered': bool(evaluable and matches and mod_checks is not None),
               'unmodified': null, 'unmodified_checks': null_checks, 'injected': mod, 'injected_checks': mod_checks}
        record('evaluate_alert_vetting', 'succeeded', **row)
        rows.append(row)
        if len(rows) % 25 == 0:
            print(f'{len(rows)}/{len(stars)} stars diagnostically screened', flush=True)
    return rows


def outcomes(rows, rule):
    output = []
    for row in rows:
        null_checks = row['unmodified_checks']
        mod_checks = row['injected_checks']
        null_hits = veto(null_checks, rule) if null_checks is not None else []
        mod_hits = veto(mod_checks, rule) if mod_checks is not None else []
        output.append({**row, 'unmodified_alert': bool(row['base_alert'] and not null_hits),
                       'recovered': bool(row['base_recovered'] and not mod_hits),
                       'unmodified_vetoes': null_hits, 'injected_vetoes': mod_hits})
    return output


def scores(rows):
    totals = base.tally(rows)
    count, n = totals['unmodified_alerts'], totals['trials']
    recovery = totals['recovered'] / n
    upper = native.exact_upper(count, n)
    return {**totals, 'recovery_fraction': recovery, 'alert_upper_95': upper,
            'passes_gate': recovery >= native.TARGET_RECOVERY and upper < native.TARGET_ALERT_UPPER,
            'native_recovered': sum(r['base_recovered'] for r in rows),
            'native_alerts': sum(r['base_alert'] for r in rows)}


def model_hashes():
    return {Path(__file__).name: native.file_sha(Path(__file__)), **native.model_hashes()}


def cohort_digest(path):
    return native.file_sha(path / 'manifest.json')


def cohort_ids(paths):
    ids = set()
    for data in paths:
        incoming = {r['tic'] for r in base.load_manifest(data)}
        if incoming & ids:
            raise ValueError('Cohorts must have disjoint TIC IDs')
        ids.update(incoming)
    return ids


def develop(previous, oldest, calibration, output, record):
    cohort_ids((oldest, previous))
    parity = fresh_rule(calibration)
    rows = trials(oldest, parity, record) + trials(previous, parity, record)
    grid = []
    for rule in RULES:
        report = scores(outcomes(rows, rule))
        grid.append({'secondary_limit': rule[0], 'harmonic_limit': rule[1], 'telemetry_limit': rule[2],
                     'sap_check': rule[3], 'rule': rule, **report})
    passing = [r for r in grid if r['passes_gate']]
    viable = [r for r in grid if r['recovery_fraction'] >= native.TARGET_RECOVERY]
    chosen = min(passing or viable or grid, key=lambda r: (r['unmodified_alerts'], -r['recovered']))
    report = {'chosen': chosen, 'model_hashes': model_hashes(), 'parity': parity,
              'development_manifests': [cohort_digest(data) for data in (oldest, previous)],
              'native_calibration_sha256': native.file_sha(calibration)}
    write_json(output / 'vetting_calibration.json', report)
    csv_output(output / 'vetting_grid.csv', grid)
    write_json(output / 'vetting_trials.json', outcomes(rows, chosen['rule']))
    record('freeze_vetting_calibration', 'succeeded', **report)


def holdout(data, previous, oldest, calibration, output, record):
    cohort_ids((oldest, previous, data))
    frozen = json.loads(calibration.read_text())
    if (frozen['model_hashes'] != model_hashes()
            or frozen['development_manifests'] != [cohort_digest(x) for x in (oldest, previous)]):
        raise ValueError('Source code or development manifests changed since calibration')
    record('verify_fresh_holdout', 'succeeded', targets=len(base.load_manifest(data)),
           holdout_sha256=cohort_digest(data), chosen=frozen['chosen'])
    rows = trials(data, frozen['parity'], record)
    final = outcomes(rows, frozen['chosen']['rule'])
    report = {**scores(final), 'manifest_sha256': cohort_digest(data), 'model_hashes': model_hashes(),
              'calibration_sha256': native.file_sha(calibration)}
    write_json(output / 'vetting_trials.json', final)
    csv_output(output / 'tess_strata.csv', base.stratify(final))
    write_json(output / 'tess_benchmark.json', report)
    record('alert_vetting_release_gate', 'succeeded', **report)


def candidates(data, calibration, gate, output, record):
    report = json.loads(gate.read_text())
    if (report['model_hashes'] != model_hashes() or report['manifest_sha256'] != cohort_digest(data)
            or report['calibration_sha256'] != native.file_sha(calibration)):
        raise ValueError('Candidate stage requires the verified code, manifest and calibration')
    if (not report['passes_gate'] or report['recovery_fraction'] < native.TARGET_RECOVERY
            or report['alert_upper_95'] >= native.TARGET_ALERT_UPPER):
        decision = {'outcome': 'skipped', 'searched': 0, 'reason': 'benchmark_gate_failed'}
    else:
        frozen = json.loads(calibration.read_text())
        results = []
        for star in base.load_manifest(data):
            if star['cohort'] != 'candidate':
                continue
            t, y, err, _, _, channels, crowd = read_channels(data, star)
            fit, diag = measure(t - t[0], y, err, channels, crowd, frozen['parity'])
            hits = veto(diag, frozen['chosen']['rule']) if diag is not None else []
            row = {'tic': star['tic'], 'sector': star['sector'], 'fit': fit, 'diagnostics': diag,
                   'vetoes': hits, 'alert': bool(diag is not None and not hits)}
            record('vet_candidate', 'succeeded', **row)
            results.append(row)
        write_json(output / 'tess_candidate_scores.json', results)
        decision = {'outcome': 'succeeded', 'searched': len(results),
                    'unvetted_alerts': [row for row in results if row['alert']]}
    write_json(output / 'tess_candidates.json', decision)
    record('candidate_search_decision', 'succeeded', **decision)


def pixel_events(t, pixels, period, epoch, duration):
    first = int(np.ceil((t[0] - epoch) / period))
    last = int(np.floor((t[-1] - epoch) / period))
    estimates = []
    for cycle in range(first, last + 1):
        center = epoch + period * cycle
        l, r = np.searchsorted(t, (center - 2.5 * duration, center + 2.5 * duration))
        x, cube = t[l:r] - center, pixels[l:r]
        fraction = np.clip((duration + native.EXPOSURE) / 2 - np.abs(x), 0, native.EXPOSURE)
        fraction /= native.EXPOSURE
        inside = fraction > 0
        side = np.abs(x) > .65 * duration
        if (fraction.sum() < .5 * duration / native.EXPOSURE
                or min((x < -.65 * duration).sum(), (x > .65 * duration).sum()) < 8):
            continue
        use = inside | side
        design = np.column_stack((np.ones(use.sum()), x[use] / duration, -fraction[use]))
        coefficients = np.linalg.lstsq(design, cube[use], rcond=None)[0]
        estimates.append(coefficients[2])
    return np.asarray(estimates)


def difference_centroid(delta, support, xx, yy):
    weights = np.maximum(delta[support], 0.)
    if not np.any(weights > 0):
        return None
    return np.array([np.average(xx[support], weights=weights), np.average(yy[support], weights=weights)])


def pixel_diagnostic(path, star, epoch, fit):
    with fits.open(path, memmap=False) as hdus:
        primary = hdus[0].header
        if int(primary['TICID']) != star['tic'] or int(primary['SECTOR']) != star['sector']:
            raise ValueError('Pixel product does not match source')
        table = hdus[1].data
        t = np.array(table['TIME'], dtype=float)
        quality = table['QUALITY']
        cube = np.array(table['FLUX'], dtype=float)
        apert = np.asarray(hdus[2].data)
        target = WCS(hdus[2].header).celestial.world_to_pixel_values(primary['RA_OBJ'], primary['DEC_OBJ'])
        pos = np.array(target, dtype=float)
    aperture = (apert & 2) != 0
    good = (quality == 0) & np.isfinite(t)
    usable = np.mean(np.isfinite(cube[good]), axis=0) > .95
    good &= np.isfinite(cube[:, usable]).all(axis=1)
    matrices = pixel_events(t[good], cube[good][:, usable], fit['period_days'], epoch,
                            fit['duration_hours'] / 24)
    if len(matrices) < 3:
        return {'pixel_events': len(matrices), 'target_xy': pos.tolist()}, []
    delta = np.zeros(apert.shape)
    error = np.full(apert.shape, np.inf)
    delta[usable] = np.mean(matrices, axis=0)
    error[usable] = np.std(matrices, axis=0, ddof=1) / np.sqrt(len(matrices))
    significance = np.divide(delta, error, out=np.zeros_like(delta), where=error > 0)
    yy, xx = np.indices(apert.shape)
    peak = np.unravel_index(np.argmax(significance), apert.shape)
    local = np.hypot(xx - peak[1], yy - peak[0]) <= 1.8
    support = local & (significance > 2.)
    center = difference_centroid(delta, support, xx, yy)
    offset, jackknife = None, None
    if center is not None and np.isfinite(pos).all():
        offset = float(np.linalg.norm(center - pos))
        samples = []
        for i in range(len(matrices)):
            leave = np.zeros_like(delta)
            leave[usable] = np.mean(np.delete(matrices, i, axis=0), axis=0)
            sample = difference_centroid(leave, support, xx, yy)
            if sample is not None:
                samples.append(sample)
        if len(samples) >= 3:
            points = np.asarray(samples)
            jackknife = float(np.sqrt((len(points) - 1) * np.sum(np.var(points, axis=0))))
    positive = np.where(significance > 2, np.maximum(delta, 0), 0.)
    outside = float(np.sum(positive[~aperture]) / np.sum(positive)) if np.sum(positive) > 0 else None
    telemetry = {'pixel_events': len(matrices), 'target_xy': pos.tolist(),
                 'difference_centroid_xy': center.tolist() if center is not None else None,
                 'centroid_offset_pixels': offset, 'centroid_jackknife_pixels': jackknife,
                 'peak_xy': [int(peak[1]), int(peak[0])], 'peak_sigma': float(significance[peak]),
                 'positive_difference_outside_aperture': outside}
    pixels = [{'tic': star['tic'], 'x': int(x), 'y': int(y), 'aperture_pixel': bool(aperture[y, x]),
               'flux_decrement': float(delta[y, x]), 'error': float(error[y, x]),
               'significance': float(significance[y, x])}
              for y, x in zip(*np.nonzero(usable), strict=True)]
    return telemetry, pixels


def audit(data, pixels, calibration, output, record):
    parity = fresh_rule(calibration)
    reports, image = [], []
    for star in base.load_manifest(data):
        if star['tic'] not in AUDIT_IDS:
            continue
        time, y, sigma, _, _, channels, crowd = read_channels(data, star)
        fit, diag = measure(time - time[0], y, sigma, channels, crowd, parity)
        if diag is None:
            raise ValueError('Historical alert did not reproduce')
        epoch = float(time[0] + fit['epoch_offset_days'])
        path = pixels / star['product'].replace('_lc.fits', '_tp.fits')
        location, grid = pixel_diagnostic(path, star, epoch, fit)
        row = {'tic': star['tic'], 'sector': star['sector'], 'epoch_btjd': epoch,
               'fit': fit, 'diagnostics': diag, 'pixels': location}
        reports.append(row)
        image.extend(grid)
        record('diagnose_previous_alert', 'succeeded', **row)
    if len(reports) != len(AUDIT_IDS):
        raise ValueError('Audit did not cover all five previous alerts')
    write_json(output / 'alert_audit.json', reports)
    csv_output(output / 'difference_pixels.csv', image)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('acquire', 'audit', 'develop', 'holdout', 'candidates'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--oldest', type=Path, default=Path('/oldest'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--pixels', type=Path, default=Path('/pixels'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration/vetting_calibration.json'))
    parser.add_argument('--native-calibration', type=Path, default=Path('/native/native_calibration.json'))
    parser.add_argument('--gate', type=Path, default=Path('/gate/tess_benchmark.json'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', f'tess_vetting_{args.stage}') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'acquire':
                excluded = cohort_ids((args.oldest, args.previous))
                record('exclude_prior_targets', 'succeeded', count=len(excluded))
                base.acquire(args.data, args.output, record, exclude=excluded)
            elif args.stage == 'audit':
                audit(args.previous, args.pixels, args.native_calibration, args.output, record)
            elif args.stage == 'develop':
                develop(args.previous, args.oldest, args.native_calibration, args.output, record)
            elif args.stage == 'holdout':
                holdout(args.data, args.previous, args.oldest, args.calibration, args.output, record)
            else:
                candidates(args.data, args.calibration, args.gate, args.output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
