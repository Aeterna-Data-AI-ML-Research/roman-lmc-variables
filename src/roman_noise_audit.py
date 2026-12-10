"""Factorial noise ablation on the fixed WFI09 depth-precision holdout."""
import itertools
import json
from pathlib import Path

import numpy as np

import roman_dense_photometry as dense
from roman_aperture_holdout import CENTERS_MINUTES, PERIOD
from roman_depth_precision import cut_stamp
from roman_precision_followup import CUT, ORIGIN, PATCH, read_rows
from roman_repeated_transits import DEPTH, EXPOSURE, fit_events, overlap
from roman_visit_precision import aperture, differential
from roman_dense_cutouts import REFERENCE_VISIT, existing_products
from roman_datamodels import datamodels
from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output

EVIDENCE = Path('/evidence')
MANIFEST = EVIDENCE/'roman-visit-precision/longer/acquisition/fresh_cutout_manifest.json'
DURATION = 60/1440
METHODS = ('aperture', 'psf_isolated', 'psf_joint')


def cohorts():
    import csv
    rows = EVIDENCE/'roman-aperture-holdout/aperture_holdout_trials.csv'
    with rows.open() as source:
        benchmark = list(csv.DictReader(source))
    locked = {(int(r['star']), r['center_minutes']) for r in benchmark if
              r['split']=='held_out' and r['radius']=='3.0' and r['duration_minutes']=='60' and r['common']=='True'}
    return locked, next(float(r['training_response']) for r in benchmark if
                        r['radius']=='3.0' and r['duration_minutes']=='60')


def photometry(archive, data, record, locked):
    visits, seconds = read_rows(data, MANIFEST, 2*CUT, record)
    widths = np.asarray([r['exposure_seconds'] for r in visits])/86400
    time = (seconds-seconds[0])/86400+widths/2
    centers = np.asarray(CENTERS_MINUTES)/1440
    fraction = np.array([overlap(time, PERIOD, c, DURATION, widths) for c in centers])
    product = existing_products(archive)[REFERENCE_VISIT]['path']
    with datamodels.open(archive/product) as model:
        ref = model.meta.wcs
    xy, ids, neighbors, groups, _, _ = dense.reference_catalog(archive,ref,PATCH,record,patch_origin=ORIGIN)
    selected = [int(j) for j in np.flatnonzero(np.isin(ids,[s for s,_ in locked]))]
    ensemble = groups[2]
    psf, truth = dense.independent_psfs(data,visits[:CUT],ref,PATCH,xy,ids,groups,record)
    raw = np.full((len(METHODS),len(visits),len(ids),3),np.nan)
    shift = np.full((len(visits),len(ids),6),np.nan)
    added = np.full((len(METHODS),len(centers),len(visits),len(ids)),np.nan)
    for i,row in enumerate(visits):
        frame,wcs,bounds,_ = dense.load_patch(data/row['cutout'],PATCH)
        tracked,cat,_,_,_ = dense.geometry(frame,bounds,ref,wcs,xy,ids)
        for j in np.r_[selected,ensemble]:
            center = cat[ids[j]]
            near = cat[neighbors[j]]
            raw[0,i,j] = aperture(frame, center, psf, 3.)
            raw[1,i,j] = dense.fit_rate(frame, center, (), psf, truth, i)
            raw[2,i,j] = dense.fit_rate(frame, center, near, psf, truth, i)
            phase = 2*np.pi*center
            shift[i,j] = np.r_[np.sin(phase), np.cos(phase), tracked[j]-center]
            if j not in selected:
                continue
            rate, _, response = raw[0,i,j]
            if not (rate > 0 and response > 0):
                continue
            use = [k for k in np.flatnonzero(fraction[:,i] > 0) if (ids[j],str(CENTERS_MINUTES[k])) in locked]
            if not use:
                continue
            stamp, local = cut_stamp(frame,center)
            yy,xx = np.indices(stamp[0].shape)
            shift_psf = .06 if i%2 else -.06
            profile = np.maximum(truth.evaluate(xx,yy,1.,local[0]+shift_psf,local[1]-shift_psf),0.)
            if profile.sum() <= 0:
                continue
            signal = np.where(stamp[3],0.,profile/profile.sum() * DEPTH*rate/response)
            for k in use:
                dim = (stamp[0]-fraction[k,i]*signal,*stamp[1:])
                added[0,k,i,j] = aperture(dim,local,psf,3.)[0]-raw[0,i,j,0]
                added[1,k,i,j] = dense.fit_rate(dim,local,(),psf,truth,i)[0]-raw[1,i,j,0]
                added[2,k,i,j] = dense.fit_rate(dim,local,near-center+local,psf,truth,i)[0]-raw[2,i,j,0]
        if (i+1)%12==0:
            record('extract_and_inject_noise_ablation','succeeded',visits=i+1)
    # Use the same disjoint comparison stars for direct throughput and PCA.
    series = [differential(r,ensemble,np.arange(CUT),True) for r in raw]
    return time,widths,centers,fraction,raw,series,added,shift,ids,selected,ensemble


def pca(series, ensemble, train):
    reference = series[:,ensemble].copy()
    median = np.nanmedian(reference[train],axis=0)
    good = np.isfinite(median) & (np.isfinite(reference[train]).sum(axis=0)>=5)
    reference = reference[:,good]/median[good]-1.
    if reference.shape[1]<3:
        return np.empty((len(reference),0))
    reference = np.clip(np.nan_to_num(reference,nan=0.),-.1,.1)
    _,_,axes = np.linalg.svd(reference[train],full_matrices=False)
    return reference@axes[:2].T


def model_flux(values, features, train):
    if not features.shape[1]:
        return np.ones(len(values))
    x = features-np.mean(features[train],axis=0)
    x /= np.maximum(np.std(x[train],axis=0),1e-6)
    x = np.clip(x,-4,4)
    y = np.log(values[train])
    xt = x[train]
    weights = np.linalg.solve(xt.T@xt + 16*np.eye(x.shape[1]), xt.T@(y-y.mean()))
    return np.exp(np.clip(x@weights,-.12,.12))


def event(t,f,e,center):
    _, d, s = fit_events(t,f,e,PERIOD,center,DURATION,EXPOSURE)
    return (float(d[0]),float(s[0])) if len(d) == 1 else None


def evaluate(archive,data,output,record):
    locked, aperture_response = cohorts()
    time,widths,centers,fraction,raw,series,added,shift,ids,selected,ensemble = photometry(archive,data,record,locked)
    rows = []
    for k,center in enumerate(centers):
        oot = abs(time-center) > DURATION/2 + 10/1440
        reference = np.flatnonzero(oot)
        for j in selected:
            star = int(ids[j])
            if (star,str(CENTERS_MINUTES[k])) not in locked:
                continue
            good = np.ones(len(time),dtype=bool)
            for m,(f,e,_) in enumerate(series):
                good &= (f[:,j]>0) & np.isfinite(e[:,j]) & (e[:,j]>0) & (np.isfinite(added[m,k,:,j]) | (fraction[k]==0))
            if np.count_nonzero(good & oot)<16 or fraction[k,good].sum()<.65*DURATION/np.median(np.diff(time)):
                continue
            plan = [('aperture',0,False,False)]
            plan.extend((''.join(str(int(x)) for x in (neighbor,common,phase)), 2 if neighbor else 1,common,phase)
                        for neighbor,common,phase in itertools.product((False,True),repeat=3))
            comparison = [pca(f,ensemble,reference) for f,_,_ in series]
            trial = []
            for label,method,common,phase in plan:
                flux,error,_ = series[method]
                f,e = flux[:,j],error[:,j]
                parts = [np.zeros((len(time),0))]
                if common: parts.append(comparison[method])
                if phase: parts.append(np.nan_to_num(shift[:,j]))
                scale = model_flux(f,np.column_stack(parts),good & oot)
                norm = np.median(f[good & oot]/scale[good & oot])
                take = good
                normalized = f[take]/(scale[take]*norm)
                err = e[take]/(scale[take]*norm)
                change = np.nan_to_num(added[method,k,take,j])*normalized/raw[method,take,j,0]
                baseline = event(time[take],normalized,err,center)
                injected = event(time[take],normalized+change,err,center)
                if baseline is None or injected is None:
                    break
                response = (injected[0]-baseline[0])/DEPTH
                # Use the aperture's independent attenuation calibration for its
                # own estimate. Other arms report their measured injection response.
                trial.append(dict(star=star,center_minutes=CENTERS_MINUTES[k],arm=label,
                                  depth=baseline[0],formal=baseline[1],response=response,
                                  aperture_calibration=aperture_response if label=='aperture' else None))
            if len(trial)==len(plan):
                rows.extend(trial)
    if not rows:
        raise ValueError('No matched ablation trial retained adequate sampling')
    # Aggregate one noise variance per star so more densely sampled stars do
    # not receive extra weight. Marginal contributions are in detector-flux units.
    arms = {}
    for arm in sorted({r['arm'] for r in rows}):
        subset = [r for r in rows if r['arm']==arm]
        stars = sorted({r['star'] for r in subset})
        squared, formal = [], []
        for star in stars:
            member = [r for r in subset if r['star']==star]
            squared.append(float(np.mean([r['depth']**2 for r in member])))
            formal.append(float(np.mean([r['formal']**2 for r in member])))
        arms[arm] = dict(pairs=len(subset),stars=len(stars),
                         mean_star_variance=float(np.mean(squared)),
                         mean_formal_variance=float(np.mean(formal)),
                         median_star_rms=float(np.median(np.sqrt(squared))),
                         median_response=float(np.median([r['response'] for r in subset])))
    attribution = {}
    for factor,name in enumerate(('neighbor','common_mode','phase')):
        gains = []
        for base in (k for k in arms if len(k)==3 and k[factor]=='0'):
            alt = base[:factor]+'1'+base[factor+1:]
            gains.append(arms[base]['mean_star_variance']-arms[alt]['mean_star_variance'])
        attribution[name] = dict(mean_marginal_variance_change=float(np.mean(gains)), paired_changes=gains)
    # Check whether the new same-mask aperture replay reproduces the original
    # depth-scale calibration, and expose the formal floor rather than forcing
    # overlapping model effects into four strictly additive variances.
    result = dict(original_locked_pairs=len(locked),aperture_calibration=aperture_response,
                  arms=arms,signed_marginal_variance=attribution,
                  decomposition_scope='predictive ablation, with Level 2 ERR formal noise and unexplained residual',
                  phase_training='outside injected windows and 10-minute guards; ensemble principal components use disjoint stars')
    csv_output(output/'noise_ablation_trials.csv',rows)
    write_json(output/'noise_ablation_report.json',result)
    record('compare_noise_ablations','succeeded',**result)


if __name__ == '__main__':
    output = Path('/output')
    with progress_run(output/'progress.sqlite3','roman_noise_decomposition') as record:
        with resource_log(output/'resources.csv',working_set_guard=True) as metrics:
            evaluate(Path('/archive'),Path('/dense'),output,record)
        record('resource_monitor','succeeded',**metrics)
