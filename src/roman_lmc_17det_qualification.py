"""Select fresh, clean-core Dataset M targets on one qualification exposure."""

import csv
import json
from pathlib import Path

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
from scipy.spatial import cKDTree

from expanded_sample import write_json
from real_photometry import sources
from roman_dense_cutouts import sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_17det_acquire import stage_directory
from roman_lmc_17det_core import EXCLUSION_ARCSEC, MAX_CROWDING, MAX_ERROR, core_quality, select_targets
from roman_lmc_confirmation import archived
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_phase_native import aperture_operator
from roman_visit_precision import aperture_weights

SIZE = 4088


def sky_vectors(sky):
    ra, dec = np.radians(sky).T
    return np.column_stack((np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)))


def previous_stars():
    rows = []
    evidence = Path('/evidence')
    for name in ('wfi01-cadence', 'wfi09-development', 'wfi09-fresh', 'wfi09-holdout'):
        receipt = json.loads(archived(evidence / f'{name}_extraction.json').read_text())
        census = Path('/previous') / f'{name}_pixels.npz'
        if sha(census) != receipt['checkpoint_sha256']:
            raise ValueError(f'Prior source file checksum differs for {name}')
        with np.load(census) as data:
            rows.extend(data['sky'].T)
    holdout = json.loads(archived(Path('/original') / 'holdout_freeze.json').read_text())
    rows.extend(row['sky_deg'][0] for row in holdout['stars'])
    calibration = json.loads(archived(Path('/calibration') / 'error_cohorts.json').read_text())
    rows.extend(row['sky'][0] for row in calibration)
    previous_wfi08 = archived(Path('/wfi08-cal') / 'wfi08_calibration_stars.csv')
    with previous_wfi08.open() as stream:
        rows.extend((float(row['ra_deg']), float(row['dec_deg'])) for row in csv.DictReader(stream))
    layout = json.loads(archived(Path('/two-lead-baseline') / '212287_scene_index.json').read_text())
    rows.extend(row['sky'] for row in layout['components'])
    result = np.asarray(rows)
    if result.ndim != 2 or result.shape[1] != 2 or not np.isfinite(result).all():
        raise ValueError('Invalid prior validation coordinates')
    return result


def detect_full(frame):
    detections, flux = [], []
    for y in range(0, SIZE, 1024):
        for x in range(0, SIZE, 1024):
            start = np.array([max(0, x-24), max(0, y-24)])
            region = np.s_[start[1]:min(SIZE,y+1048),start[0]:min(SIZE,x+1048)]
            bad = frame[3][region]
            image = frame[0][region]
            _, level, scatter = sigma_clipped_stats(image, mask=bad)
            catalog, local = sources(np.where(bad, 0., image-level), bad, scatter)
            xy = local + start
            owned = ((xy >= [x, y]) & (xy < [x+1024, y+1024])).all(axis=1)
            detections.extend(xy[owned])
            flux.extend(np.asarray(catalog['flux'], dtype=float)[owned])
    xy, flux = np.asarray(detections), np.asarray(flux)
    if not np.isfinite(xy).all() or not np.isfinite(flux).all():
        raise ValueError('Nonfinite qualification detection')
    return xy, np.maximum(flux, 0.)


def qualification_catalog(full, detector, receipt, record):
    if sha(full) != receipt['sha256']:
        raise ValueError('Qualification ASDF checksum changed')
    with asdf.open(full, lazy_load=True) as item:
        roman = item['roman']
        metadata = roman['meta']
        if (str(metadata['observation']['visit_id']), str(metadata['instrument']['detector']),
                str(metadata['instrument']['optical_element'])) != (receipt['visit'], detector, 'F146'):
            raise ValueError('Qualification ASDF identity mismatch')
        image, error, dq = (np.asarray(roman[key]) for key in ('data','err','dq'))
        if any(array.shape != (SIZE, SIZE) for array in (image,error,dq)):
            raise ValueError('Qualification ASDF science shape mismatch')
        invalid = (dq != 0) | ~np.isfinite(image) | ~np.isfinite(error) | (error <= 0)
        frame = (np.where(invalid, 0., image), error, dq, invalid, 0.)
        xy, flux = detect_full(frame)
        sky = np.asarray(metadata['wcs'](*xy.T)).T
    if not np.isfinite(sky).all():
        raise ValueError('Nonfinite forward qualification WCS')
    interior = np.flatnonzero(((xy >= 700.) & (xy <= 3400.)).all(axis=1) & (flux > 0))
    spatial = cKDTree(xy)
    nbs = spatial.query_ball_point(xy[interior], 12.)
    ratios = np.array([(np.sum(flux[group]) - flux[i])/flux[i] for i, group in zip(interior,nbs,strict=True)])
    prior_chord, _ = cKDTree(sky_vectors(previous_stars())).query(sky_vectors(sky[interior]))
    separation = np.degrees(2*np.arcsin(prior_chord/2))*3600
    eligible = np.flatnonzero((ratios <= MAX_CROWDING) & (separation > EXCLUSION_ARCSEC))

    samples, train_ids = [], []
    for j in sorted(eligible, key=lambda k: -flux[interior[k]])[:150]:
        i = interior[j]
        sample = psf_samples(frame, xy[i])
        if sample is not None:
            samples.append(sample)
            train_ids.append(i)
    trained = set(train_ids)
    model = median_epsf(samples, trained, record, f'{detector}_qualification_only')
    candidates, standards, reserve_standards = [], [], []
    aperture_rejections = 0
    for j in eligible:
        i = interior[j]
        if not core_quality(frame, xy[i])[0] or aperture_weights(frame, xy[i], 3., allow_masked_wings=True) is None:
            continue
        if i in trained or psf_samples(frame, xy[i]) is not None:
            reserve_standards.append(dict(source=int(i), xy=xy[i].tolist(), sky_deg=[sky[i].tolist()],
                                          detection_flux=float(flux[i])))
        neighbors = [k for k in nbs[j] if k != i and flux[k] >= .015*flux[i] and np.linalg.norm(xy[k]-xy[i]) <= 9.]
        scene = [i, *sorted(neighbors, key=lambda k: -flux[k])[:5]]
        if aperture_operator(frame, xy[scene], model, model) is None:
            aperture_rejections += 1
            continue
        result = corrected_aperture(frame, xy[scene], model, refit_center=False)
        rate, formal = result['rate'], result['formal']
        if not np.isfinite([rate, formal]).all():
            raise ValueError('Invalid qualification aperture result')
        if rate <= 0. or formal <= 0.:
            continue
        row = dict(source=int(i), xy=xy[i].tolist(), sky_deg=sky[scene].tolist(),
                   clean_core=True, nearest_previous_arcsec=float(separation[j]),
                   qualification_error=float(formal/rate), crowding=float(max(0.,ratios[j])))
        if formal/rate <= MAX_ERROR:
            candidates.append(row)
        if i in trained:
            standards.append(row)
    record('qualification_catalog', 'succeeded', detector=detector, detected=len(xy),
           clean_qualification_candidates=len(candidates), training_pool=len(standards),
           calibration_pool=len(reserve_standards), aperture_operator_rejections=aperture_rejections)
    return candidates, standards, reserve_standards


def search_projection(stage, receipts, visits, stars, detector):
    if [row['visit'] for row in receipts] != visits:
        raise ValueError('Qualification header visits do not match the sealed search clock')
    sky = np.array([r['sky_deg'][0] for r in stars])
    trajectory = []
    for row in receipts:
        header = stage / 'headers' / row['path']
        if sha(header) != row['sha256']:
            raise ValueError(f'{row["visit"]} WCS checkpoint changed')
        with asdf.open(header, lazy_load=True) as item:
            meta = item['roman']['meta']
            if (str(meta['observation']['visit_id']), str(meta['instrument']['detector']),
                    str(meta['instrument']['optical_element'])) != (row['visit'], detector, 'F146'):
                raise ValueError(f'{row["visit"]} WCS header refers to a different product')
            trajectory.append(np.asarray(meta['wcs'].invert(*sky.T, with_bounding_box=False)).T)
    result = np.stack(trajectory)
    if not np.isfinite(result).all():
        raise ValueError('Nonfinite calibrated search WCS trajectory')
    return result


def qual_plan(detector, visits, record):
    stage = stage_directory(detector)
    receipt_file = stage / 'qualification_receipts.json'
    receipts = json.loads(receipt_file.read_text())
    candidates, standards, reserve_standards = qualification_catalog(
        stage / receipts['full']['path'], detector, receipts['full'], record)
    if candidates:
        trajectory = search_projection(stage, receipts['headers'], visits,
                                       [*candidates, *standards, *reserve_standards], detector)
        targets, eligible = select_targets(candidates, trajectory[:, :len(candidates)])
    else:
        targets, eligible = [], 0
    if not targets:
        write_json(stage/'cohort_freeze.json',dict(detector=detector,qualification_receipts_sha256=sha(receipt_file),
                   visits=visits,targets=[],psf_stars=[],eligible_pool=eligible,y_window=None,max_qualification_error=MAX_ERROR))
        record('detector_cohort_frozen','succeeded',detector=detector,eligible_pool=eligible,
               primary=0,total_frozen=0,psf_stars=0)
        if detector=='WFI10':
            raise ValueError('WFI10 has no qualifying targets with complete 438-visit coverage')
        return
    taken = {row['source'] for row in targets}
    min_y, max_y = (f(row['xy'][1] for row in targets) for f in (min,max))
    calibration_trajectory = trajectory[:, len(candidates):]
    covered = ((calibration_trajectory >= 650.) & (calibration_trajectory <= 3450.)).all(axis=(0,2))

    def distance_to_window(row):
        return max(min_y-row['xy'][1], row['xy'][1]-max_y, 0.)

    local = [row for row, good in zip(standards, covered[:len(standards)], strict=True)
             if good and row['source'] not in taken]
    local.sort(key=lambda row: (distance_to_window(row), row['qualification_error'], row['source']))
    preferred_count = len(local)
    if preferred_count < 12:
        used = taken | {row['source'] for row in local}
        reserves = [row for row, good in zip(reserve_standards, covered[len(standards):], strict=True)
                    if good and row['source'] not in used]
        reserves.sort(key=lambda row: (distance_to_window(row), -row['detection_flux'], row['source']))
        local.extend(reserves[:12-preferred_count])
    if len(local) < 12:
        raise ValueError(f'{detector} has {len(local)} disjoint fully covered PSF-training stars; 12 required')
    psf_stars = [dict(row, group=i%2) for i,row in enumerate(local[:12])]
    freeze = dict(detector=detector, qualification_receipts_sha256=sha(receipt_file), visits=visits,
                  targets=targets, psf_stars=psf_stars, eligible_pool=eligible,
                  y_window=[min_y,max_y], max_qualification_error=MAX_ERROR)
    write_json(stage / 'cohort_freeze.json', freeze)
    record('detector_cohort_frozen', 'succeeded', detector=detector, eligible_pool=eligible,
           primary=sum(row['role']=='primary' for row in targets), total_frozen=len(targets), psf_stars=12,
           psf_calibration_reserves=max(0,12-preferred_count))
