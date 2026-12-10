"""Run the frozen short-period injection benchmark on verified Roman overlap pixels."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime
import json
from pathlib import Path

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_photometry import median_epsf, psf_samples
from roman_repeated_transits import DEPTH, DURATIONS, SHORT_PERIOD, matched, overlap, permitted, search, sha
from roman_visit_precision import aperture, differential
from validate_source import csv_output

SEED = 6811
TRIALS = 400
MAX_INJECTION_STARS = 24
MIN_VISITS_TO_SEARCH = 8
RADIUS = 4.25


@dataclass
class Stamp:
    frame: tuple
    center: np.ndarray
    profile: np.ndarray
    response: float
    measured_flux: float


def frame_at(data, row):
    with asdf.open(data / row['product'], lazy_load=True) as item:
        image = np.array(item['data'], dtype=float)
        error = np.array(item['err'], dtype=float)
        dq = np.array(item['dq'])
        wcs = item['wcs']
    mask = (dq != 0) | ~np.isfinite(image) | ~np.isfinite(error) | (error <= 0)
    _, sky, scatter = sigma_clipped_stats(image, mask=mask)
    return (np.where(mask, 0., image - sky), error, dq, mask, float(scatter)), wcs


def census(data, row):
    frame, wcs = frame_at(data, row)
    catalog, xy = sources(frame[0], frame[3], frame[4])
    nearest = cKDTree(xy).query(xy, k=2)[0][:, 1]
    radius = np.linalg.norm(xy - np.array(frame[0].shape[::-1]) / 2, axis=1)
    brightness = np.asarray(catalog['flux'])
    keep = np.flatnonzero((nearest > 12.) & (radius < 248.) & np.isfinite(brightness) & (brightness > 0.))
    keep = keep[np.argsort(-brightness[keep])][:260]
    sky = wcs(*(xy[keep] + row['bounds']).T)
    return np.array(sky), len(catalog)


def registered_centers(frame, wcs, row, sky):
    predicted = np.array(wcs.invert(*sky, with_bounding_box=False)).T - row['bounds']
    try:
        _, found = sources(frame[0], frame[3], frame[4])
    except ValueError:
        return predicted, predicted, 0
    valid = np.isfinite(predicted).all(axis=1)
    tracked = predicted.copy()
    if not len(found) or not valid.any():
        return predicted, tracked, 0
    distance, found_id = cKDTree(found).query(predicted[valid])
    possible = (distance < 4.)
    if possible.sum() >= 4:
        shift = np.median(found[found_id[possible]] - predicted[valid][possible], axis=0)
        predicted += shift
    distance, found_id = cKDTree(found).query(predicted[valid])
    tracked[valid] = np.where((distance < 1.25)[:, None], found[found_id], predicted[valid])
    return predicted, tracked, int((distance < 1.25).sum())


def configuration(row):
    return row['dataset'], row['detector']


def train_profiles(data, rows, sky, trainers, record):
    per_group = defaultdict(list)
    geometry = []
    for row in rows:
        frame, wcs = frame_at(data, row)
        predicted, tracked, matches = registered_centers(frame, wcs, row, sky)
        geometry.append(predicted)
        for index in trainers:
            if not np.isfinite(tracked[index]).all():
                continue
            samples = psf_samples(frame, tracked[index])
            if samples is not None:
                per_group[configuration(row)].append((int(index), samples))
        record('register_native_frame', 'succeeded', product=row['product'], matches=matches)
    profiles = {}
    for key, stamps in per_group.items():
        stars = {star for star, _ in stamps}
        if len(stamps) >= 25 and len(stars) >= 5:
            profiles[key] = median_epsf([sample for _, sample in stamps], stars, record, '/'.join(key))
    for group in {configuration(row) for row in rows} - profiles.keys():
        stamps = [item for key in per_group if key[0] == group[0] for item in per_group[key]]
        stars = {star for star, _ in stamps}
        if len(stamps) < 25 or len(stars) < 5:
            stamps = [item for collection in per_group.values() for item in collection]
            stars = {star for star, _ in stamps}
        profiles[group] = median_epsf([sample for _, sample in stamps], stars, record, '/'.join(group) + '/fallback')
    return geometry, profiles


def photometry(data, rows, sky, geometry, psfs, retain, record):
    raw = np.full((len(rows), sky.shape[1], 3), np.nan)
    stamps = {}
    for i, (row, positions) in enumerate(zip(rows, geometry, strict=True)):
        frame, _ = frame_at(data, row)
        psf = psfs[configuration(row)]
        for j, xy in enumerate(positions):
            if not np.isfinite(xy).all():
                continue
            raw[i, j] = aperture(frame, xy, psf, RADIUS)
            if j not in retain or not np.isfinite(raw[i, j]).all() or raw[i, j, 2] <= 0:
                continue
            ix, iy = np.rint(xy).astype(int)
            region = np.s_[iy-11:iy+12, ix-11:ix+12]
            arrays = tuple(a[region].copy() for a in frame[:4])
            y, x = np.mgrid[region]
            model = np.maximum(psf.evaluate(x, y, 1., *xy), 0.)
            model /= model.sum()
            stamps[i, j] = Stamp((*arrays, frame[4]), xy - [ix - 11, iy - 11], model,
                                 float(raw[i, j, 2]), float(raw[i, j, 0]))
        record('measure_native_apertures', 'succeeded', product=row['product'],
               usable=int(np.isfinite(raw[i, :, 0]).sum()))
    return raw, stamps


def usable_events(t, widths, period, epoch, duration):
    centers = epoch + np.arange(np.ceil((t[0] - epoch) / period),
                                np.floor((t[-1] - epoch) / period) + 1) * period
    # Each time series is short and sparse. Limit array work to sampled times.
    if not len(centers):
        return 0
    delta = t[None, :] - centers[:, None]
    fraction = np.clip((duration + widths) / 2 - abs(delta), 0., widths) / widths
    within = abs(delta) <= 1.5 * duration
    before = np.sum(within & (delta < -duration / 2) & (fraction == 0), axis=1)
    after = np.sum(within & (delta > duration / 2) & (fraction == 0), axis=1)
    in_transit = (within * fraction).sum(axis=1)
    return int(((before >= 2) & (after >= 2) & (in_transit >= .75)).sum())


def inject(stamp, psf, transit_fraction):
    image, *other = stamp.frame
    # Infer the star's local total flux using the measured aperture response.
    # Subtract from the valid source pixels, preserving existing noise and DQ.
    dimmed = image.copy()
    good = ~stamp.frame[3]
    dimmed[good] -= DEPTH * transit_fraction * stamp.measured_flux / stamp.response * stamp.profile[good]
    return aperture((dimmed, *other), stamp.center, psf, RADIUS)[0]


def stats(rows):
    available = sum(row['usable'] for row in rows)
    recovered = sum(row['recovered'] for row in rows)
    return dict(trials=len(rows), usable=available, recovered=recovered,
                recovery_all=recovered / len(rows) if rows else None,
                recovery_usable=recovered / available if available else None,
                maximum_usable_events=max((row['usable_events'] for row in rows), default=0),
                trials_with_native_injection=sum(row['pixel_injections'] > 0 for row in rows))


def evaluate(data, output, freeze_path, calibration_path, record):
    freeze = json.loads(freeze_path.read_text())
    calibration = json.loads(calibration_path.read_text())
    search_path = Path(__file__).with_name('roman_repeated_transits.py')
    threshold = freeze['score_threshold']
    if (sha(search_path) != freeze['search_source_sha256'] or sha(calibration_path) != freeze['calibration_sha256']
            or calibration[freeze['calibration_arm']]['threshold'] != threshold):
        raise ValueError('Frozen Roman search or calibration changed')
    manifest_path = data / 'manifest.json'
    manifest = json.loads(manifest_path.read_text())
    rows = manifest['verified']
    if not manifest['complete'] or {row['dataset'] for row in rows} != {'E', 'N'}:
        raise ValueError('Need a completed manifest with verified cutouts from both sky programs')
    for row in rows:
        if sha(data / row['product']) != row['cutout_sha256']:
            raise ValueError(f"Corrupt science cutout {row['product']}")
    record('verify_frozen_overlap_inputs', 'succeeded', freeze_sha256=sha(freeze_path),
           manifest_sha256=sha(manifest_path), products=len(rows), unavailable=len(manifest['failed']))
    counts = Counter(row['visit'] for row in rows if row['dataset'] == 'N')
    reference = next(row for row in reversed(rows) if row['dataset'] == 'N' and counts[row['visit']] >= 3)
    qualification = np.array([i for i, row in enumerate(rows) if row['visit'] == reference['visit']])
    science = np.flatnonzero(~np.isin(np.arange(len(rows)), qualification))
    sky, detected = census(data, reference)
    stars = np.arange(sky.shape[1])
    trainers, ensemble, targets = (stars[::4], stars[1::4], np.sort(np.r_[stars[2::4], stars[3::4]]))
    if len(ensemble) < 5 or not len(targets):
        raise ValueError('Too few independent stars for calibration and qualification')
    record('define_disjoint_source_sets', 'succeeded', reference=reference['product'], detected=detected,
           isolated=len(stars), training=len(trainers), ensemble=len(ensemble), targets=len(targets),
           qualification_products=[rows[i]['product'] for i in qualification])
    geometry, psfs = train_profiles(data, rows, sky, trainers, record)
    raw, stamps = photometry(data, rows, sky, geometry, psfs, set(targets), record)
    # A single qualification visit has four exposures, which supports a
    # reference median but leaves too few points to estimate ensemble weights.
    flux, sigma, _ = differential(raw, ensemble, qualification, False)
    q_flux, q_sigma = flux[qualification], sigma[qualification]
    qualified = []
    minimum = max(2, np.ceil(.7 * len(qualification)))
    for j in targets:
        good = (q_flux[:, j] > 0) & np.isfinite(q_sigma[:, j])
        if good.sum() >= minimum and np.median(q_sigma[good, j] / q_flux[good, j]) <= .007:
            qualified.append(j)
    controls, trials, responses = [], [], []
    times = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in rows]) / 86400
    times -= times[0]
    widths = np.array([row['exposure_seconds'] for row in rows]) / 86400
    times += widths / 2
    # Every usable event needs at least five distinct exposures, and its
    # shoulders fit within six hours at the largest frozen duration.
    breaks = np.flatnonzero(np.diff(times[science]) > 3 * DURATIONS[-1]) + 1
    windows = np.split(science, breaks)
    event_ceiling = sum(min(len(window) // 5, 1 + int(np.ptp(times[window]) / SHORT_PERIOD[0]))
                        for window in windows)
    record('measure_overlap_window', 'succeeded', science_exposures=len(science),
           visits_per_window=[len(window) for window in windows], usable_event_upper_bound=event_ceiling)
    record('freeze_trial_population', 'succeeded', qualified=[int(j) for j in qualified], trials=TRIALS,
           seed=SEED, max_injection_stars=MAX_INJECTION_STARS)
    usable = {}
    for j in qualified:
        good = (np.isfinite(flux[science, j]) & (flux[science, j] > 0) & np.isfinite(sigma[science, j])
                & (sigma[science, j] > 0))
        index = science[good]
        if len(index) >= MIN_VISITS_TO_SEARCH:
            baseline = np.median(flux[index, j])
            usable[j] = index, baseline
            result = search(times[index], flux[index, j] / baseline, sigma[index, j] / baseline,
                            period_range=SHORT_PERIOD)
            controls.append(dict(star=int(j), ra=float(sky[0, j]), dec=float(sky[1, j]), visits=len(index),
                                 alert=permitted(result, threshold), **result))
    chosen = qualified[:MAX_INJECTION_STARS]
    rng = np.random.default_rng(SEED)
    for trial in range(TRIALS if chosen else 0):
        j = chosen[trial % len(chosen)]
        period = float(np.exp(rng.uniform(*np.log(SHORT_PERIOD))))
        duration = float(np.exp(rng.uniform(*np.log(DURATIONS[[0, -1]]))))
        epoch = float(rng.uniform(0., period))
        index, baseline = usable.get(j, (np.empty(0, dtype=int), 1.))
        t = times[index]
        observed = flux[index, j].copy()
        fraction = overlap(t, period, epoch, duration, widths[index])
        injections = 0
        for local in np.flatnonzero(fraction > 0.):
            i = index[local]
            stamp = stamps.get((i, j))
            if stamp is None:
                continue
            modified = inject(stamp, psfs[configuration(rows[i])], fraction[local])
            response = (stamp.measured_flux - modified) / (stamp.measured_flux * DEPTH * fraction[local])
            if np.isfinite(response):
                responses.append(float(response))
            observed[local] = modified * flux[i, j] / stamp.measured_flux
            injections += 1
        finite = np.isfinite(observed) & (observed > 0.)
        if finite.any():
            events = usable_events(t[finite], widths[index][finite], period, epoch, duration)
        else:
            events = 0
        covered = events >= freeze['minimum_usable_events']
        result = (search(t[finite], observed[finite] / baseline, sigma[index[finite], j] / baseline,
                         period_range=SHORT_PERIOD) if covered else None)
        recovered = bool(result and permitted(result, threshold) and matched(t[finite], (period, epoch, duration), result))
        trials.append(dict(trial=trial, star=int(j), period_days=period, duration_hours=duration * 24, epoch_days=epoch,
                           pixel_injections=injections, usable_events=events, usable=covered, recovered=recovered,
                           score=result['snr'] if result else None))
        if (trial + 1) % 25 == 0:
            record('score_native_injections', 'succeeded', trials=trial + 1)

    if trials:
        csv_output(output / 'kepler_injected_trials.csv', trials)
    if controls:
        csv_output(output / 'kepler_controls.csv', controls)
    alerts = sum(row['alert'] for row in controls)
    control_count = len(controls)
    summary = {
        'sky_deg': manifest['sky_deg'], 'freeze_sha256': sha(freeze_path),
        'manifest_sha256': sha(manifest_path), 'verified_cutouts': len(rows),
        'unavailable_products': manifest['failed'], 'qualification_exposures': len(qualification),
        'verification_by_program': {label: sum(row['dataset'] == label for row in rows) for label in ('E', 'N')},
        'analysis_exposures': len(science), 'qualified_stars': len(qualified), 'injection_stars': len(chosen),
        'science_exposures_per_time_window': [len(window) for window in windows],
        'usable_event_upper_bound': event_ceiling,
        'native_pixel_response_samples': len(responses),
        'median_achieved_to_injected_flux_change': float(np.median(responses)) if responses else None,
        'span_days': float(np.ptp(times[science])), 'overall': stats(trials),
        'duration_30_to_60_minutes': stats([row for row in trials if row['duration_hours'] < 1]),
        'duration_60_to_120_minutes': stats([row for row in trials if row['duration_hours'] >= 1]),
        'controls_searched': control_count, 'raw_control_alerts': alerts,
        'controls_with_fitted_candidate': sum(row['period'] is not None for row in controls),
        'raw_alert_upper_95': (float(beta.ppf(.95, alerts + 1, control_count - alerts)) if alerts < control_count
                               else (1. if control_count else None)),
        'control_alert_stars': [row for row in controls if row['alert']],
    }
    write_json(output / 'kepler_native_transit_report.json', summary)
    record('publish_kepler_recovery', 'succeeded', **summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--freeze', type=Path, default=Path('/freeze.json'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration.json'))
    args = parser.parse_args()
    with progress_run(args.output / 'progress.sqlite3', 'kepler_native_transits') as record:
        with resource_log(args.output / 'analysis_resources.csv', working_set_guard=True) as metrics:
            evaluate(args.data, args.output, args.freeze, args.calibration, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
