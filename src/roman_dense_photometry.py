"""Measure Roman dense-cadence photometric noise and blind native-pixel dip recovery."""

import argparse
import csv
from datetime import datetime
import json
from pathlib import Path
import signal

import asdf
import numpy as np
from astropy.stats import sigma_clipped_stats
from photutils.psf import ImagePSF
from roman_datamodels import datamodels
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import beta, binned_statistic_2d, norm

from expanded_photometry import to_epoch
from expanded_sample import stop, write_json
import lmc_transit_readiness as lmc
from patch_comparison import scene_positions
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import COUNT, PATCHES, REFERENCE_VISIT, existing_products, sha
from validate_source import csv_output


METHODS = ('pooled', 'local', 'joint_local', 'joint_common_mode')
DURATIONS = (.5, 1., 2.)
DEPTHS = (.01, .02, .05, .10, .20)
BLIND_SIGMA = 4.4
PERIOD_DAYS = (.8, .9, 1., 1.5, 2., 3., 5.)


def load_patch(path, name):
    with asdf.open(path, lazy_load=True) as cutout:
        patch = cutout['patches'][name]
        values = np.array(patch['data'], dtype=float)
        error = np.array(patch['err'], dtype=float)
        dq = np.array(patch['dq'])
        mask = (dq != 0) | ~np.isfinite(values) | ~np.isfinite(error) | (error <= 0)
        _, sky, scatter = sigma_clipped_stats(values, mask=mask)
        return (np.where(mask, 0, values-sky), error, dq, mask, float(scatter)), cutout['wcs'], patch['bounds'], float(sky)


def inventory(data, record, preview):
    manifest = data / 'manifest.json'
    if preview is None:
        doc = json.loads(manifest.read_text())
        rows = doc['visits']
        if len(rows) != COUNT or len({r['visit'] for r in rows}) != COUNT or doc['reference_visit'] != REFERENCE_VISIT:
            raise ValueError('The locked manifest must contain all 120 unique visits')
        for row in rows:
            if sha(data / row['cutout']) != row['cutout_sha256']:
                raise ValueError(f"Cutout checksum mismatch for {row['visit']}")
            record('verify_dense_cutout', 'succeeded', visit=row['visit'], raw_sha256=row['raw_sha256'])
    else:
        rows = []
        for path in sorted(data.glob('0*.asdf'))[:preview]:
            with asdf.open(path, lazy_load=True) as cutout:
                rows.append(dict(cutout['provenance']))
        if len(rows) < preview:
            raise ValueError('Requested preview cutouts are not all available')
        record('preview_completed_cutouts', 'succeeded', visits=len(rows))
    epochs = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in rows])
    gaps = np.diff(epochs)
    if not np.all((gaps > 0) & (gaps <= 300)):
        raise ValueError('Dense sequence contains an unapproved cadence gap or duplicate')
    return rows, (epochs-epochs[0])/3600 + np.array([r['exposure_seconds'] for r in rows])/7200


def reference_catalog(archive, ref, name, record, *, patch_origin=None):
    old = existing_products(archive)
    late = sorted([r for r in old.values() if r['block'] == 2], key=lambda r:r['utc'])
    reference_row = late[len(late)//2]
    with datamodels.open(archive/reference_row['path']) as model:
        wcs = model.meta.wcs
        origin = np.array(PATCHES[name] if patch_origin is None else patch_origin)
        bounds = lmc.common_bounds(origin, ref, [wcs], [{'shape': list(model.data.shape)}])[0]
        frame, _ = lmc.native_frame(model, bounds)
    catalog, detection = sources(frame[0], frame[3], frame[4])
    positions = to_epoch(wcs, ref, detection + bounds[:2])
    brightness = np.asarray(catalog['flux'])
    inner = np.all((positions >= origin+22) & (positions < origin+lmc.WINDOW-22), axis=1)
    ratios = np.full(len(positions), np.inf)
    near = cKDTree(detection).query_ball_point(detection, 12.)
    for i in np.flatnonzero(inner & np.isfinite(brightness) & (brightness > 0)):
        x, y = np.rint(detection[i]).astype(int)
        if frame[3][y-4:y+5, x-4:x+5].any():
            continue
        ids = [j for j in near[i] if j != i]
        ratios[i] = np.maximum(np.nan_to_num(brightness[ids]), 0).sum()/brightness[i]
    for limit in (.05, .10, .15, .20):
        good = np.flatnonzero(ratios <= limit)
        if len(good) >= 60:
            break
    if len(good) < 50:
        raise ValueError(f'{name} needs at least 50 clean isolated stars for disjoint splits')
    isolated = good[np.argsort(brightness[good])[::-1]][:100]
    good = np.flatnonzero((ratios >= .25) & (ratios <= 1.5))
    blended = good[np.argsort(brightness[good])[::-1]][:36]
    selected = np.r_[isolated, blended]
    neighbors = []
    for i in selected:
        detectable = [j for j in near[i] if i != j and brightness[j] >= .02*brightness[i]]
        neighbors.append(sorted(detectable, key=lambda j: -brightness[j])[:5])
    groups = [np.arange(g, len(isolated), 5) for g in range(5)]
    groups[-1] = np.r_[groups[-1], np.arange(len(isolated), len(selected))]
    record('define_patch_cohorts', 'succeeded', patch=name, reference_epoch=reference_row['visit'],
           isolated=len(isolated), blended=len(blended), target_stars=len(groups[-1]),
           psf_training=len(groups[0]), injection_training=len(groups[1]),
           ensemble_stars=len(groups[2]), noise_stars=len(groups[3]), isolation_limit=limit)
    return positions, selected, neighbors, groups, len(isolated), brightness[selected]


def geometry(frame, bounds, ref, wcs, positions, selected):
    _, detected, predicted, shift, matches, residual = scene_positions(frame, bounds, ref, wcs, positions[selected])
    distance, ids = cKDTree(detected).query(predicted)
    centers = np.where((distance < .7)[:,None], detected[ids], predicted)
    catalog_native = to_epoch(ref, wcs, positions)-bounds[:2]+shift
    return centers, catalog_native, shift, matches, residual


def psf_samples(frame, xy):
    image, error, _, mask, _ = frame
    x, y = xy
    ix, iy = np.rint(xy).astype(int)
    if not (8 <= ix < image.shape[1]-8 and 8 <= iy < image.shape[0]-8):
        return None
    yy, xx = np.mgrid[iy-8:iy+9, ix-8:ix+9]
    dx, dy = xx-x, yy-y
    radius = np.hypot(dx, dy)
    valid = ~mask[yy,xx]
    core = radius <= 4.5
    annulus = valid & (radius >= 6) & (radius <= 8.4)
    if not np.all(valid[core]) or annulus.sum() < 30:
        return None
    values = image[yy,xx] - np.median(image[yy[annulus],xx[annulus]])
    total = values[core].sum()
    if total < 10*np.linalg.norm(error[yy[core],xx[core]]):
        return None
    if radius.ravel()[np.argmax(np.where(valid & (radius < 6), values, -np.inf))] > 2.2:
        return None
    use = valid & (radius <= 8.4)
    return np.column_stack((dy[use], dx[use], values[use]/total))


def median_epsf(samples, stars, record, label):
    if len(samples) < 25 or len(stars) < 5:
        raise ValueError(f'Insufficient independent ePSF stamps for {label}')
    oversampling = 4
    limit = 34
    edges = np.arange(-limit-.5,limit+1.5)/oversampling
    y, x, value = np.concatenate(samples).T
    grid, _, _, _ = binned_statistic_2d(y,x,value,statistic='median',bins=(edges,edges))
    valid = np.isfinite(grid)
    weight = gaussian_filter(valid.astype(float),.85)
    model = gaussian_filter(np.where(valid,grid,0.),.85)/np.maximum(weight,1e-8)
    model = np.maximum(model,0.)
    if not np.isfinite(model).all() or model.sum() <= 0:
        raise ValueError(f'Invalid empirical PSF for {label}')
    record('train_readiness_psf','succeeded',group=label,stamps=len(samples),stars=len(stars),
           algorithm='median_of_native_samples',oversampling=oversampling,
           supported_bin_fraction=float(valid.mean()))
    return ImagePSF(model*oversampling**2/model.sum(),oversampling=oversampling)


def independent_psfs(data, rows, ref, patch, positions, selected, groups, record):
    samples = [[], []]
    stars = [set(), set()]
    for j in np.unique(np.linspace(0, len(rows)-1, 7, dtype=int)):
        frame, wcs, bounds, _ = load_patch(data/rows[j]['cutout'], patch)
        xy, _, _, _, _ = geometry(frame, bounds, ref, wcs, positions, selected)
        for role, group in enumerate(groups[:2]):
            for i in group:
                sample = psf_samples(frame, xy[i])
                if sample is not None:
                    samples[role].append(sample)
                    stars[role].add(int(i))
    fit, truth = (median_epsf(samples[i],stars[i],record,patch+'_'+role)
                  for i,role in enumerate(('real','injection')))
    return fit, truth


def fit_rate(frame, xy, neighbors, model, truth, epoch):
    image, error, _, mask, _ = frame
    x, y = xy
    ix, iy = np.rint(xy).astype(int)
    half = lmc.HALF
    if not (half <= iy < image.shape[0]-half and half <= ix < image.shape[1]-half):
        return np.full(3, np.nan)
    yy, xx = np.mgrid[iy-half:iy+half+1, ix-half:ix+half+1]
    radius = np.hypot(xx-x, yy-y)
    valid = ~mask[yy,xx]
    fit = (radius <= 7.5) & valid
    if not np.all(valid[radius <= 4.5]) or fit.sum() < 85:
        return np.full(3, np.nan)
    # Put the fit coefficient and injected amplitude on the same native-pixel
    # flux scale. ePSFs need not have a discrete unit sum at a given phase.
    profile = np.maximum(model.evaluate(xx,yy,1.,x,y),0.)
    norm_profile = profile.sum()
    if not np.isfinite(norm_profile) or norm_profile <= 0:
        return np.full(3, np.nan)
    xfit, yfit = xx[fit], yy[fit]
    columns = [profile[fit]/norm_profile, np.ones(fit.sum()), (xfit-x)/half, (yfit-y)/half]
    columns.extend(np.maximum(model.evaluate(xfit,yfit,1.,u,v),0.)/norm_profile for u,v in neighbors)
    sig = error[yfit,xfit]
    design = np.column_stack(columns)/sig[:,None]
    if not np.isfinite(design).all() or np.linalg.cond(design) > 1e6:
        return np.full(3, np.nan)
    coeff = np.linalg.pinv(design, rcond=1e-10)[0]/sig
    rate = float(coeff @ image[yfit,xfit])
    signed = 1 if epoch%2 else -1
    stamp = np.maximum(truth.evaluate(xx,yy,1.,x+.06*signed,y-.06*signed),0.)
    total = stamp.sum()
    if not np.isfinite(rate) or rate <= 0 or not np.isfinite(total) or total <= 0:
        return np.full(3, np.nan)
    return rate, float(np.linalg.norm(coeff*sig)), float(coeff @ stamp[fit]/total)


def extract(data, rows, ref, name, positions, ids, neighbors, pooled, local, truth, record):
    flux = np.full((3,len(rows),len(ids),3), np.nan)
    telemetry = []
    for j,row in enumerate(rows):
        frame, wcs, bounds, sky = load_patch(data/row['cutout'], name)
        centers, catalogue, shift, matches, residual = geometry(frame,bounds,ref,wcs,positions,ids)
        for k,xy in enumerate(centers):
            flux[1,j,k] = fit_rate(frame,xy,(),local,truth,j)
            flux[0,j,k] = flux[1,j,k] if pooled is local else fit_rate(frame,xy,(),pooled,truth,j)
            flux[2,j,k] = fit_rate(frame,xy,catalogue[neighbors[k]],local,truth,j) if neighbors[k] else flux[1,j,k]
        telemetry.append([shift[0],shift[1],sky,float(frame[3].mean())])
        record('extract_dense_native_flux', 'succeeded', patch=name, visit=row['visit'],
               matches=int(matches), residual_pixels=float(residual), masked_fraction=telemetry[-1][-1],
               pooled=int(np.isfinite(flux[0,j,:,0]).sum()), joint=int(np.isfinite(flux[2,j,:,0]).sum()))
    return flux, np.asarray(telemetry)


def calibrated(raw, groups, telemetry):
    values, errors, response = np.moveaxis(raw, -1, 0)
    outputs = []
    for m in range(3):
        ensemble = values[m][:,groups[2]]
        good = np.isfinite(ensemble).sum(axis=1) >= 5
        catalog_good = np.isfinite(ensemble).sum(axis=0) >= 4
        valid = ensemble[:,catalog_good]
        control = valid/np.nanmedian(valid,axis=0)
        factor = np.full(len(good), np.nan)
        factor[good] = np.nanmedian(control[good],axis=1)
        outputs.append((values[m]/factor[:,None], errors[m]/factor[:,None],
                        response[m]/factor[:,None], None))
    joint, error, transfer, _ = outputs[-1]
    inputs = telemetry.copy()
    if valid.shape[1] >= 6:
        mean = np.nanmedian(control,axis=0)
        matrix = np.where(np.isfinite(control),control-mean,0.)
        components, _, _ = np.linalg.svd(matrix,full_matrices=False)
        inputs = np.column_stack((inputs,components[:,:2]))
    inputs = (inputs-np.median(inputs,axis=0))/np.maximum(np.std(inputs,axis=0),1e-8)
    corrections = [lmc.fit_correction(joint[:,i],error[:,i],inputs) for i in range(joint.shape[1])]
    adjusted = np.column_stack([np.where(np.isfinite(joint[:,i]), x, np.nan)
                                for i,(x,_) in enumerate(corrections)])
    outputs.append((adjusted,error,transfer,[op for _,op in corrections]))
    return outputs


def windows(hours, good, cadence, durations=DURATIONS, *, baseline_width=1., minimum_in_transit=3):
    centers, widths, weights = [], [], []
    for duration in durations:
        for center in hours[::2]:
            delta = hours-center
            inside = (np.abs(delta) <= duration/2) & good
            left = (delta < -duration/2) & (delta >= -baseline_width*duration) & good
            right = (delta > duration/2) & (delta <= baseline_width*duration) & good
            if (inside.sum() < max(minimum_in_transit,.65*duration/cadence)
                    or min(left.sum(),right.sum()) < max(2,.65*duration/(2*cadence))):
                continue
            centers.append(center)
            widths.append(duration)
            weights.append(.5*left/left.sum()+.5*right/right.sum()-inside/inside.sum())
    return np.asarray(centers),np.asarray(widths),np.asarray(weights).reshape((-1,len(hours)))


def series(hours, flux, error, cadence, **window_options):
    good = np.isfinite(flux) & np.isfinite(error) & (flux > 0) & (error > 0)
    if good.sum() < 8:
        return None
    ref = float(np.median(flux[good]))
    curve = np.where(good,flux/ref-1,0.)
    idx = np.flatnonzero(good)
    pair = np.diff(hours[idx]) < 1.8*cadence
    values = np.diff(curve[idx])[pair]
    white = (1.4826*np.median(np.abs(values-np.median(values)))/np.sqrt(2) if len(values) else 0.)
    sigma = np.where(good, np.maximum(error/ref, max(white,1e-6)), 0.)
    centers, durations, weights = windows(hours,good,cadence,**window_options)
    if not len(weights):
        return None
    formal = np.sqrt(weights**2 @ sigma**2)
    return ref, curve, float(white), centers, durations, weights, formal, good


def correction_factors(data_series, noise_stars):
    values = {d: [] for d in DURATIONS}
    for i in noise_stars:
        item = data_series[i]
        if item is None:
            continue
        _,curve,_,_,durations,weights,formal,_ = item
        for duration in DURATIONS:
            use = durations == duration
            if use.any():
                scores = (weights[use] @ curve)/formal[use]
                values[duration].extend(scores.tolist())
    return {d:(max(1.,float(np.sqrt(np.mean(np.square(v))))) if v else 1.) for d,v in values.items()}


def exposure_template(hours, exposure_hours, center, duration):
    left = np.maximum(hours-exposure_hours/2,center-duration/2)
    right = np.minimum(hours+exposure_hours/2,center+duration/2)
    return np.maximum(right-left,0.)/exposure_hours


def repeated_coverage(hours, cadence, periods=PERIOD_DAYS):
    """Estimate the cadence ceiling with perfect footprints and usable pixels."""
    hours = hours-hours[0]
    rows = []
    for days in periods:
        period = days*24
        phase = (np.arange(4096)+.5)/4096
        epochs = period*(phase[:, None]+np.arange(-1, int(hours[-1]/period)+2))
        for duration in DURATIONS:
            cuts = [np.searchsorted(hours, epochs+offset*duration, side='left')
                    for offset in (-1., -.5, .5, 1.)]
            left, inside, right = np.diff(cuts, axis=0)
            sampled = (inside >= max(3,.65*duration/cadence)) & (
                np.minimum(left, right) >= max(2,.65*duration/(2*cadence)))
            events = sampled.sum(axis=1)
            rows.append({'period_days':float(days), 'duration_hr':duration,
                         'two_events_fraction':float(np.mean(events >= 2)),
                         'three_events_fraction':float(np.mean(events >= 3))})
    return rows


def commissioning_coverage(index):
    with index.open(newline='', encoding='utf-8-sig') as file:
        starts = sorted(datetime.fromisoformat(row['start_utc']).timestamp() for row in csv.DictReader(file)
                        if row['visit_id'].startswith('01018') and row['filters'] == 'F146×1'
                        and row['exposure_type'] == 'WFI_IMAGE')
    times = np.asarray(starts)/3600
    breaks = np.flatnonzero(np.diff(times) > 6)
    if len(breaks) != 1:
        raise ValueError('Expected two commissioning blocks for the metadata-only coverage calculation')
    # The last visit before the long gap moved to a different pointing.
    hours = np.delete(times, breaks[0]) + 66/7200
    cadence = float(np.median(np.diff(hours)))
    fine_periods = np.arange(800, 901)/1000
    fine = repeated_coverage(hours, cadence, fine_periods)
    return {'visits':len(hours), 'index_sha256':sha(index), 'perfect_footprint':True,
            'phase_grid_size':4096, 'coverage':repeated_coverage(hours, cadence),
            'fine_period_grid':{'range_days':[.8,.9], 'step_days':.001,
                                'three_event_coverage':[row for row in fine if row['three_events_fraction']>0]}}


def injection_plan(hours, cadence, **window_options):
    centers, durations, _ = windows(hours, np.ones(len(hours), dtype=bool), cadence, **window_options)
    plan = []
    for duration in DURATIONS:
        available = centers[durations == duration]
        positions = np.unique(np.linspace(0, len(available)-1, 6, dtype=int)) if len(available) else []
        plan.extend((float(available[k]+cadence*.35), duration) for k in positions)
    return plan


def assess(hours,widths,arrays,groups,ids,n_isolated,baseline_rates,cadence_label,*,plan=None,**window_options):
    flux,error,response,operators = arrays
    cadence = float(np.median(np.diff(hours)))
    all_series = [series(hours,flux[:,i],error[:,i],cadence,**window_options) for i in range(flux.shape[1])]
    factors = correction_factors(all_series,groups[3])
    if plan is None:
        plan = injection_plan(hours, cadence, **window_options)
    trials, controls, depths = [], [], []
    for i in groups[-1]:
        item = all_series[i]
        kind = 'isolated' if i < n_isolated else 'blend'
        cid = int(ids[i])
        if item is None or not np.isfinite(baseline_rates[i]):
            controls.append({'star':cid,'kind':kind,'searched':False,'alert':False,'windows':0})
            continue
        ref, curve, point, centers, durations, weights, formal, good = item
        corrected_error = formal*np.array([factors[d] for d in durations])
        null_depth = weights @ curve
        null_scores = null_depth / corrected_error
        null = bool(null_scores.max() >= BLIND_SIGMA)
        controls.append({'star':cid,'kind':kind,'searched':True,'alert':null,'windows':len(centers)})
        for duration in DURATIONS:
            available = np.flatnonzero(durations==duration)
            if not len(available):
                continue
            values = null_depth[available]
            depths.append({'star':cid,'kind':kind,'duration_hr':duration,'windows':len(available),
                           'depth_rms':float(np.sqrt(np.mean(values**2))), 'white_per_visit':point,
                           'median_assumed_depth_error':float(np.median(corrected_error[available]))})
        for injected_center, duration in plan:
            template = exposure_template(hours,widths,injected_center,duration)
            nearby = np.flatnonzero((durations == duration) & (np.abs(centers-injected_center) <= cadence))
            if not len(nearby) or not np.any(template[good] > .5):
                continue
            k = nearby[np.argmin(np.abs(centers[nearby]-injected_center))]
            pixel_response = -baseline_rates[i]*np.nan_to_num(response[:,i])*template/ref
            if operators is not None:
                pixel_response = operators[i] @ pixel_response
            unit_depth = weights @ pixel_response
            for depth in DEPTHS:
                scores = (null_depth+depth*unit_depth)/corrected_error
                best = int(np.argmax(scores))
                recovered = (scores[best] >= BLIND_SIGMA and not null
                             and abs(centers[best]-injected_center) <= .25*duration
                             and .5*duration <= durations[best] <= 2*duration)
                trials.append({'star':cid,'kind':kind,'duration_hr':duration,
                               'injected_center_hr':injected_center,'depth':depth,
                               'recovered':bool(recovered), 'best_snr':float(scores[best]),
                               'matched_snr_gain':float(depth*unit_depth[k]/corrected_error[k])})
    count = sum(x['searched'] for x in controls)
    alerts = sum(x['alert'] for x in controls)
    upper = float(beta.ppf(.95,alerts+1,count-alerts)) if 0 <= alerts < count else 1.
    groups_out = {}
    for kind in ('isolated','blend'):
        cohorts = {}
        for duration in DURATIONS:
            subset = [r for r in depths if r['kind']==kind and r['duration_hr']==duration]
            rms = float(np.median([r['depth_rms'] for r in subset])) if subset else None
            events = max(1,int(np.ceil((rms*(BLIND_SIGMA+norm.ppf(.8))/.01)**2))) if rms is not None else None
            cohorts[str(duration)] = {'stars':len(subset),'median_window_depth_rms':rms,
                                     'modeled_complete_events_at_1pct':events}
        groups_out[kind] = cohorts
    by_depth = {}
    for depth in DEPTHS:
        selected = [r for r in trials if r['depth']==depth]
        by_depth[str(depth)] = {'trials':len(selected), 'scheduled':len(plan)*len(groups[-1]),
                                'recovered':sum(r['recovered'] for r in selected)}
        for category in ('isolated','blend'):
            sample = [r for r in selected if r['kind']==category]
            cohort_size = sum((i < n_isolated) == (category == 'isolated') for i in groups[-1])
            by_depth[str(depth)][category] = {'trials':len(sample), 'scheduled':int(len(plan)*cohort_size),
                                             'recovered':sum(r['recovered'] for r in sample)}
    results = {'median_minutes':cadence*60,'cadence':cadence_label,'noise':groups_out,'by_depth':by_depth,
               'searchable_stars':count,'alerts':alerts,'alert_upper_95':upper,
               'noise_multiplier':{str(d):value for d,value in factors.items()}}
    return results,trials,controls,depths


def methods(data, rows, hours, archive, name, ref, reference_fit, record, out):
    positions, ids, neighbors, groups, n_isolated, brightness = reference_catalog(archive,ref,name,record)
    local, truth = independent_psfs(data,rows,ref,name,positions,ids,groups,record)
    pooled = local if reference_fit is None else reference_fit
    raw, telemetry = extract(data,rows,ref,name,positions,ids,neighbors,pooled,local,truth,record)
    calibrated_set = calibrated(raw,groups,telemetry)
    reference_rates = np.nanmedian(calibrated_set[1][0],axis=0)
    exposure = np.array([r['exposure_seconds'] for r in rows])/3600
    result = {}
    filter_sets = [('native',np.arange(len(rows)))]
    if len(rows) >= 60:
        filter_sets.append(('decimated',np.arange(0,len(rows),6)))
    for method, arrays in zip(METHODS,calibrated_set,strict=True):
        for label, take in filter_sets:
            if len(take)<8:
                continue
            flux,error,response,operators = arrays
            if operators is not None and label=='decimated':
                # Compare decimated cadence only for direct pixel extractions.
                continue
            reduced = (flux[take],error[take],response[take],operators)
            stats, trials, controls, noise = assess(hours[take],exposure[take],reduced,groups,ids,n_isolated,
                                                    reference_rates,label)
            stats['injected_psf_throughput'] = {}
            for category, group in [('isolated', groups[-1][groups[-1] < n_isolated]),
                                    ('blend', groups[-1][groups[-1] >= n_isolated])]:
                samples = raw[min(METHODS.index(method),2),take,:,2][:,group]
                finite = samples[np.isfinite(samples)]
                stats['injected_psf_throughput'][category] = {
                    'fits': len(finite),
                    'median': float(np.median(finite)) if len(finite) else None,
                    'positive_fraction': float(np.mean(finite > 0)) if len(finite) else None,
                }
            result[f'{method}_{label}'] = stats
            stem = out/f'{name}_{method}_{label}'
            for suffix, collection in [('_trials.csv',trials),('_controls.csv',controls),('_noise.csv',noise)]:
                if collection:
                    csv_output(stem.with_name(stem.name+suffix),collection)
            record('dense_injection_comparison','succeeded',patch=name,method=method,**stats)
    return result, local


def preference(scored):
    def key(item):
        label, report = item
        one = report['by_depth']['0.01']
        rms = report['noise']['isolated']['2.0']['median_window_depth_rms']
        return (report['alerts']>0, -one['recovered']/max(1,one['scheduled']), rms if rms is not None else np.inf)
    return min(((k,v) for k,v in scored.items() if k.endswith('_native')),key=key)[0]


def analyze(data, archive, output, record, preview):
    rows, hours = inventory(data,record,preview)
    old = existing_products(archive)
    with datamodels.open(archive/old[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    dev, pooled = methods(data,rows,hours,archive,'development',ref,None,record,output)
    selected = preference(dev)
    record('lock_development_preference','succeeded',method=selected, preview=preview is not None)
    holdout,_ = methods(data,rows,hours,archive,'holdout',ref,pooled,record,output)
    metric = holdout[selected]
    recovered = metric['by_depth']['0.01']
    span = float(np.ptp(hours))
    conclusion = {'decision':'commissioning_validation_only','candidate_search':False,
                  'blind_1pct_recovery_gate': recovered['recovered']/max(1,recovered['scheduled'])>=.8,
                  'alert_bound_gate': metric['alert_upper_95']<.01,
                  'repeated_transit_gate':False,
                  'reason':'This single-event benchmark does not validate repeated transit recovery in the 0.8–5 day range'}
    report = {'input':'120 real Roman WFI09/F146 Level 2 exposures' if preview is None else 'offline workflow preview',
              'visits':len(rows),'span_hours':span,'first_visit':rows[0]['visit'],'last_visit':rows[-1]['visit'],
              'median_gap_minutes':float(np.median(np.diff(hours))*60),
              'maximum_gap_minutes':float(np.max(np.diff(hours))*60),
              'pipeline_versions':sorted({str(r['pipeline_version']) for r in rows}),
              'crds_contexts':sorted({str(r['crds_context']) for r in rows}), 'development':dev, 'holdout':holdout,
              'development_selected':selected, 'holdout_selected':metric, 'conclusion':conclusion}
    write_json(output/'roman_dense_readiness.json',report)
    record('record_roman_discovery_gate','succeeded',**conclusion)


def survey_window_ablation(data, archive, output, record):
    """Change only the box-search coverage rule on real decimated light curves."""
    rows, hours = inventory(data, record, None)
    old = existing_products(archive)
    with datamodels.open(archive/old[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    name = 'holdout'
    positions, ids, neighbors, groups, n_isolated, _ = reference_catalog(archive,ref,name,record)
    local, truth = independent_psfs(data,rows,ref,name,positions,ids,groups,record)
    raw, telemetry = extract(data,rows,ref,name,positions,ids,neighbors,local,local,truth,record)
    calibrated_set = calibrated(raw,groups,telemetry)
    rates = np.nanmedian(calibrated_set[1][0],axis=0)
    take = np.arange(0,len(rows),6)
    clock = hours[take]
    exposure = np.array([rows[i]['exposure_seconds'] for i in take])/3600
    flux, errors, response, _ = calibrated_set[2]
    wider = {'baseline_width':1.5, 'minimum_in_transit':2}
    plan = injection_plan(clock, np.median(np.diff(clock)), **wider)
    results = {}
    for label, options in (('commissioning', {}), ('wider_baseline', wider)):
        stats, trials, controls, noise = assess(clock,exposure,(flux[take],errors[take],response[take],None),
                                              groups,ids,n_isolated,rates,'decimated',plan=plan,**options)
        for suffix, values in (('trials',trials),('controls',controls),('noise',noise)):
            if values:
                csv_output(output/f'{label}_{suffix}.csv',values)
        results[label] = stats
        record('compare_survey_windows','succeeded',rule=label,**stats)
    write_json(output/'roman_survey_window_ablation.json', {
        'exploratory_same_holdout':True, 'real_visits':len(rows), 'decimated_visits':len(take),
        'duration_hr_phase_count':{str(d):sum(duration == d for _,duration in plan) for d in DURATIONS},
        'results':results,
    })


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--archive',type=Path,default=Path('/archive'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--visit-index',type=Path)
    parser.add_argument('--coverage-only',action='store_true')
    parser.add_argument('--survey-window-ablation',action='store_true')
    parser.add_argument('--preview',type=int)
    args=parser.parse_args()
    if args.preview is not None and not 12 <= args.preview < COUNT:
        parser.error('Preview requires between 12 and 119 completed cutouts')
    if args.coverage_only and args.visit_index is None:
        parser.error('--coverage-only requires --visit-index')
    if args.survey_window_ablation and (args.preview is not None or args.coverage_only):
        parser.error('--survey-window-ablation needs the locked full sequence')
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','roman_dense_photometry') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            if args.visit_index is not None:
                coverage = commissioning_coverage(args.visit_index)
                write_json(args.output/'commissioning_repeated_coverage.json', coverage)
                record('assess_commissioning_repeated_coverage','succeeded',visits=coverage['visits'],
                       index_sha256=coverage['index_sha256'])
            if args.survey_window_ablation:
                survey_window_ablation(args.data,args.archive,args.output,record)
            elif not args.coverage_only:
                analyze(args.data,args.archive,args.output,record,args.preview)
        record('resource_monitor','succeeded',**metrics)


if __name__ == '__main__':
    main()
