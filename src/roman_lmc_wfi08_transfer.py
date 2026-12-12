"""Measure WFI08 sensitivity to the locked WFI09 signal of source 212287."""

from collections import Counter
import json
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_microstamps_secondary import centered
from roman_lmc_two_lead_periods import fit, prepare, sincos, timestamps
from roman_lmc_two_leads import LEADS, WORK, early_models, normalized_psf, pixel_scene, stamp
from validate_source import csv_output

SOURCE = 212287
BASELINE = Path('/two-lead-baseline')
MINIMUM_PSF_POWER = 0.25
WING_ANNULUS = (1.75, 15.)
BLOCK_MINUTES = (30, 60, 120)
PHASE_OFFSETS = np.arange(-12, 12) / 24
ALPHA = 0.05
REPLAY_DONORS_PER_VISIT = 4


def freeze(*, fixed_wings):
    report = archived(BASELINE/'two_lead_results.json')
    scenes = archived(BASELINE/f'{SOURCE}_scenes.npz')
    index = archived(BASELINE/f'{SOURCE}_scene_index.json')
    receipts = archived(LEADS/'lead_m_products.json')
    result = json.loads(report.read_text())[str(SOURCE)]
    layout = json.loads(index.read_text())
    events = layout['events']
    t, late = timestamps(events)
    original = np.array([row['origin']=='original' for row in events])
    groups = np.where(original, 0, 1)
    frequency = result['aliases'][0]['frequency']
    with np.load(scenes) as archive:
        flux, err = archive['rates'][:, 0, :, 0].T
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    training = late & good
    f0 = float(np.median(flux[training]))
    y, e = prepare(t[training], flux[training]/f0, err[training]/f0, groups[training])
    coefficient, _, _ = fit(t[training], y, e, groups[training], frequency)
    phase = float(np.arctan2(coefficient[1], coefficient[0]) / (2*np.pi))
    amplitude = float(np.linalg.norm(coefficient))
    early_visits = [r['visit'] for r, is_late in zip(events, late, strict=True) if not is_late]
    if len(early_visits) != 216 or np.count_nonzero(training) != 491:
        raise ValueError('The archives do not contain the expected WFI08 and WFI09 samples')
    contract = dict(
        source=SOURCE, period_hours=1/frequency, phase_cycles_at_wfi09_epoch=phase,
        semi_amplitude_fraction=amplitude, wfi09_visits=int(training.sum()), early_visits=early_visits,
        minimum_psf_power=MINIMUM_PSF_POWER, block_minutes=list(BLOCK_MINUTES), alpha=ALPHA,
        phase_offsets_cycles=PHASE_OFFSETS.tolist(), qualification_mean_recovery=0.8,
        replay_donors_per_clean_visit=REPLAY_DONORS_PER_VISIT,
        archived_extrapolated_phase_q10_q90=result['cross_detector']['extrapolated_phase_q10_q90_cycles'],
        inputs={str(path): sha(path) for path in (report, scenes, index, receipts)},
    )
    if fixed_wings:
        contract.update(wing_annulus_px=list(WING_ANNULUS), wing_minimum_psf_power=MINIMUM_PSF_POWER,
                        wing_alternate_response_range=[0.5, 1.5])
    write_json(WORK/'wfi08_transfer_freeze.json', contract)
    early_norm = float(np.median(flux[~late & good]))
    if not np.isfinite(early_norm) or early_norm <= 0:
        raise ValueError('Nonpositive WFI08 reference flux')
    return contract, layout, t[~late], flux[~late], err[~late], early_norm


def masked_core(frame, target):
    x, y = np.rint(target).astype(int)
    yy, xx = np.mgrid[y-3:y+4, x-3:x+4]
    core = np.hypot(xx-target[0], yy-target[1]) <= 1.75
    masked = core & frame[3][yy, xx]
    return yy[masked]-y, xx[masked]-x, frame[2][yy, xx][masked]


def inject_check(frame, xy, psfs, nominal, amplitude, **fit_options):
    yy, xx = np.indices(frame[0].shape)
    delta = amplitude * normalized_psf(psfs[1], xx, yy, xy[0])
    injected = (frame[0] + np.where(frame[3], 0., delta), *frame[1:])
    measured = pixel_scene(injected, xy, *psfs, **fit_options)
    expected = nominal[0][0, 0] + amplitude * nominal[1][0]
    return float(abs(measured[0][0, 0]-expected) / abs(amplitude))


def matched_response(scene):
    return scene is not None and bool(0.5 <= scene[1][0] <= 1.5)


def wing_fit(frame, xy, psfs):
    fit = pixel_scene(frame, xy, *psfs, minimum_psf_power=MINIMUM_PSF_POWER, wing_annulus=WING_ANNULUS)
    return fit if matched_response(fit) else None


def replay_masks(clean_visits, donors, sky, psfs, norm, record, *, fixed_wings):
    """Transfer the observed core masks onto clean visits at similar pixel phase."""
    if len(donors) < REPLAY_DONORS_PER_VISIT:
        raise ValueError('Insufficient recovered masks to replay')
    phases = np.asarray([donor[1] for donor in donors])
    rows = []
    offsets_by_visit = []
    wing_offsets_by_visit, common_partial, common_wing = [], [], []
    for row, phase, reference in clean_visits:
        frame, xy = stamp(row, sky)
        wing_reference = wing_fit(frame, xy, psfs) if fixed_wings else None
        x, y = np.rint(xy[0]).astype(int)
        separation = np.linalg.norm(phases-phase, axis=1)
        indices = np.argsort(separation, kind='stable')[:REPLAY_DONORS_PER_VISIT]
        offsets = []
        wing_offsets, paired_partial, paired_wing = [], [], []
        for index in indices:
            donor, _, dy, dx = donors[index]
            mask = frame[3].copy()
            mask[y+dy, x+dx] = True
            trial = (*frame[:3], mask, frame[4])
            measurement = pixel_scene(trial, xy, *psfs, minimum_psf_power=MINIMUM_PSF_POWER)
            accepted = matched_response(measurement)
            bias = float(100*(measurement[0][0, 0]-reference)/norm) if accepted else None
            if bias is not None:
                offsets.append(bias)
            entry = dict(clean_visit=row['visit'], donor_visit=donor, pixel_phase_distance=float(separation[index]),
                         newly_masked_pixels=len(dx), accepted=accepted, paired_flux_change_pp=bias)
            if fixed_wings:
                wing = wing_fit(trial, xy, psfs) if wing_reference is not None else None
                wing_bias = float(100*(wing[0][0, 0]-wing_reference[0][0, 0])/norm) if wing is not None else None
                entry.update(wing_accepted=wing is not None, wing_paired_flux_change_pp=wing_bias)
                if wing_bias is not None:
                    wing_offsets.append(wing_bias)
                    if bias is not None:
                        paired_partial.append(bias)
                        paired_wing.append(wing_bias)
            rows.append(entry)
        if offsets:
            offsets_by_visit.append(float(np.median(offsets)))
        if wing_offsets:
            wing_offsets_by_visit.append(float(np.median(wing_offsets)))
        if paired_wing:
            common_partial.append(float(np.median(paired_partial)))
            common_wing.append(float(np.median(paired_wing)))
    if not offsets_by_visit:
        raise ValueError('No transferred masks passed the partial-core gate')
    csv_output(WORK/'wfi08_mask_replay.csv', rows)
    accepted = [row for row in rows if row['accepted']]
    result = dict(
        clean_visits=len(clean_visits), clean_visits_with_replayed_fits=len(offsets_by_visit),
        fits=len(accepted), attempts=len(rows),
        median_paired_phase_distance_px=float(np.median([row['pixel_phase_distance'] for row in accepted])),
        per_visit_median_paired_flux_change_q10_q50_q90_pp=np.quantile(offsets_by_visit, [0.1, 0.5, 0.9]).tolist(),
    )
    if fixed_wings:
        result['fixed_wings'] = dict(
            fits=sum(row['wing_accepted'] for row in rows), clean_visits_with_replayed_fits=len(wing_offsets_by_visit),
            per_visit_median_paired_flux_change_q10_q50_q90_pp=mask_quantiles(wing_offsets_by_visit),
            fits_accepted_by_both=sum(row['accepted'] and row['wing_accepted'] for row in rows),
            clean_visits_accepted_by_both=len(common_wing),
            common_partial_flux_change_q10_q50_q90_pp=mask_quantiles(common_partial),
            common_wing_flux_change_q10_q50_q90_pp=mask_quantiles(common_wing),
        )
    record('wfi08_paired_mask_replay', 'succeeded', **result)
    return result


def mask_quantiles(changes):
    return np.quantile(changes, [0.1, 0.5, 0.9]).tolist() if changes else None


def extract_early(contract, layout, t, flux, error, norm, record, *, fixed_wings):
    products = json.loads(archived(LEADS/'lead_m_products.json').read_text())
    early = {row['visit']: row for item in products for row in item['results']
             if row['source'] == SOURCE and row['detector'] == 'WFI08'}
    if set(early) != set(contract['early_visits']):
        raise ValueError('WFI08 acquisition does not match the frozen scene index')
    rows = [early[visit] for visit in contract['early_visits']]
    sky = np.asarray([item['sky'] for item in layout['components']])
    psfs = early_models(rows, sky, record)
    arms = {name: [] for name in ('strict_core', 'partial_core')}
    visits = []
    patterns = Counter()
    spot_errors = {name: [] for name in ('strict_core', 'rescued')}
    if fixed_wings:
        arms['fixed_wings'] = []
        spot_errors['fixed_wings'] = []
    clean_visits, donors = [], []
    for j, row in enumerate(rows):
        frame, xy = stamp(row, sky)
        dy, dx, flags = masked_core(frame, xy[0])
        patterns.update(map(int, flags))
        strict = pixel_scene(frame, xy, *psfs)
        partial = strict if strict is not None else pixel_scene(frame, xy, *psfs, minimum_psf_power=MINIMUM_PSF_POWER)
        if strict is None and not matched_response(partial):
            partial = None
        phase = xy[0]-np.rint(xy[0])
        if strict is not None:
            np.testing.assert_allclose(strict[0][:, 0], [flux[j], error[j]], rtol=1e-8)
            clean_visits.append((row, phase, flux[j]))
        elif np.isfinite(flux[j]):
            raise ValueError(f'Strict fit differs from archive for visit {row["visit"]}')
        elif partial is not None:
            donors.append((row['visit'], phase, dy, dx))
        entry = dict(visit=row['visit'], utc=row['utc'], elapsed_hours=t[j], masked_core_pixels=len(flags))
        scenes = [strict, partial]
        if fixed_wings:
            wing = wing_fit(frame, xy, psfs)
            scenes.append(wing)
        for name, scene in zip(arms, scenes, strict=True):
            if scene is None:
                arms[name].append([np.nan, np.nan, np.nan])
                entry.update({name+'_flux': '', name+'_error': '', name+'_response': ''})
                continue
            rate, transfer = scene[:2]
            measured = [float(rate[0, 0]), float(rate[1, 0]), float(transfer[0])]
            arms[name].append(measured)
            entry.update(dict(zip((name+'_flux', name+'_error', name+'_response'), measured, strict=True)))
        # Check the linear response by actually adding and refitting alternate-PSF pixels.
        if j % 9 == 0:
            trial = norm * contract['semi_amplitude_fraction'] * (-1)**(j//9)
            if partial is not None:
                spot_errors['rescued' if strict is None else 'strict_core'].append(
                    inject_check(frame, xy, psfs, partial, trial,
                                 minimum_psf_power=MINIMUM_PSF_POWER if strict is None else None))
            if fixed_wings and wing is not None:
                spot_errors['fixed_wings'].append(inject_check(
                    frame, xy, psfs, wing, trial, minimum_psf_power=MINIMUM_PSF_POWER, wing_annulus=WING_ANNULUS))
        visits.append(entry)
        if (j+1) % 54 == 0:
            record('wfi08_fit_checkpoint', 'succeeded', visits=j+1)
    if (not all(spot_errors[name] for name in ('strict_core', 'rescued'))
            or any(value > 1e-8 for values in spot_errors.values() for value in values)):
        raise ValueError('The alternate-PSF injection replay failed or lacked coverage')
    output = {name: np.asarray(values).T for name, values in arms.items()}
    counts = {name: int(np.isfinite(values[0]).sum()) for name, values in output.items()}
    record('wfi08_extraction', 'succeeded', **counts)
    csv_output(WORK/'wfi08_visit_photometry.csv', visits)
    return output, dict(core_flag_pixels=dict(patterns),
                        masked_core_visit_counts=dict(Counter(row['masked_core_pixels'] for row in visits)),
                        explicit_pixel_replays={name: dict(count=len(values), max_relative_error=max(values, default=None))
                                                for name, values in spot_errors.items()},
                        paired_mask_replay=replay_masks(clean_visits, donors, sky, psfs, norm, record,
                                                       fixed_wings=fixed_wings))


def block_draws(times, residual, q, minutes):
    """Enumerate sign flips of contiguous time blocks around the fitted residuals."""
    keys = np.floor((times-times.min()) * 60 / minutes).astype(int)
    blocks = np.unique(keys)
    contributions = np.array([residual[keys == block] @ q[keys == block] for block in blocks])
    bits = (np.arange(1 << len(blocks))[:, None] >> np.arange(len(blocks))) & 1
    return (1 - 2*bits) @ contributions, len(blocks)


def sensitivity(contract, t, rates, norm):
    flux, error, response = rates
    keep = np.isfinite(flux) & np.isfinite(error) & (error > 0)
    if np.count_nonzero(keep) < 4:
        return dict(visits=int(keep.sum()), status='insufficient_for_period_test', by_block_minutes={})
    t, response = t[keep], response[keep]
    frequency = 1/contract['period_hours']
    groups = np.zeros(len(t), dtype=int)
    y, e = prepare(t, flux[keep]/norm, error[keep]/norm, groups)
    weights = e**-2
    basis = sincos(t, frequency)
    q = np.linalg.qr(centered(basis, groups, weights)/e[:, None], mode='reduced')[0]
    observed = y @ q
    observed_score = float(observed @ observed)
    observed_coeff, fitted, _ = fit(t, y, e, groups, frequency)
    hypothesized_phases = 2*np.pi*(contract['phase_cycles_at_wfi09_epoch'] + PHASE_OFFSETS)
    coefficients = contract['semi_amplitude_fraction'] * np.stack((np.cos(hypothesized_phases), np.sin(hypothesized_phases)))
    # For fixed scene geometry, the measured pixel injection is exactly linear in flux.
    signals = (basis @ coefficients)*response[:, None]
    signals = (centered(signals, groups, weights)/e[:, None]).T @ q
    result = dict(
        visits=int(keep.sum()), span_hours=float(np.ptp(t)), baseline_relative_flux=float(np.median(flux[keep])/norm),
        alternate_psf_flux_response_q05_q50_q95=np.quantile(response, [0.05, 0.5, 0.95]).tolist(),
        observed_free_phase_semi_amplitude_pp=float(100*np.linalg.norm(observed_coeff)),
        observed_phase_offset_cycles=float((np.arctan2(observed_coeff[1], observed_coeff[0])/(2*np.pi)
                                            -contract['phase_cycles_at_wfi09_epoch']+0.5) % 1 - 0.5),
        observed_delta_chi2=observed_score, by_block_minutes={},
    )
    for minutes in BLOCK_MINUTES:
        null, blocks = block_draws(t, y-fitted, q, minutes)
        score = np.sum(null**2, axis=1)
        threshold = float(np.quantile(score, 1-ALPHA, method='higher'))
        injected_scores = np.sum((null[:, None, :] + signals[None, :, :])**2, axis=2)
        recovery = np.mean(injected_scores > threshold, axis=0)
        result['by_block_minutes'][str(minutes)] = dict(
            occupied_blocks=blocks, null_draws=len(null), threshold=threshold,
            achieved_null_alert_fraction=float(np.mean(score > threshold)),
            observed_tail_fraction=float(np.mean(score >= observed_score)),
            recovered_at_predicted_phase=float(recovery[12]), mean_recovery_across_phases=float(recovery.mean()),
            minimum_recovery_across_phases=float(recovery.min()), maximum_recovery_across_phases=float(recovery.max()),
            recovery_by_phase=recovery.tolist(),
        )
    return result


def run(record, *, fixed_wings=False):
    contract, layout, times, flux, err, norm = freeze(fixed_wings=fixed_wings)
    record('wfi08_transfer_frozen', 'succeeded', period_hours=contract['period_hours'],
           semi_amplitude_pp=100*contract['semi_amplitude_fraction'], wfi08_visits=len(times))
    arms, extraction = extract_early(contract, layout, times, flux, err, norm, record, fixed_wings=fixed_wings)
    results = {name: sensitivity(contract, times, rates, norm) for name, rates in arms.items()}
    record('wfi08_injection_evaluation', 'succeeded', arms={
        name: {length: row['mean_recovery_across_phases'] for length, row in result['by_block_minutes'].items()}
        for name, result in results.items()
    })
    result = dict(extraction=extraction, arms=results)
    if fixed_wings:
        comparison = ('partial_core', 'fixed_wings')
        shared = np.logical_and.reduce([np.isfinite(arms[name][0]) for name in comparison])
        matched = {name: sensitivity(contract, times[shared], arms[name][:, shared], norm)
                   for name in comparison}
        result['matched_partial_and_fixed_wings'] = dict(visits=int(shared.sum()), arms=matched)
        record('wfi08_matched_injection_evaluation', 'succeeded', visits=int(shared.sum()), arms={
            name: {length: row['mean_recovery_across_phases']
                   for length, row in arm['by_block_minutes'].items()}
            for name, arm in matched.items()
        })
    write_json(WORK/'wfi08_transfer_results.json', result)
