"""Diagnose and validate sustained per-visit Roman precision on a locked patch."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import signal

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import REFERENCE_VISIT, existing_products, sha
import roman_dense_photometry as dense
from roman_visit_precision import TARGET, aperture, differential, mad, precision
from validate_source import csv_output

PATCH = 'precision_fresh'
ORIGIN = [2304,2304]
BASE = 'tracked_3p5'
DIAGNOSTIC_STAR = 2795
SUSPECT_VISIT = '0101802001001001067'
CUT = 36
ARMS = (BASE,'forced_3p0','forced_3p5','forced_4p25','forced_3p5_detrended')


def read_rows(data,manifest,expected,record):
    doc = json.loads(manifest.read_text())
    rows = doc['visits']
    if doc['patches'].get(PATCH)!=ORIGIN or doc['reference_visit']!=REFERENCE_VISIT or len(rows)!=expected:
        raise ValueError('Wrong patch, reference frame, or visit count')
    if len({r['visit'] for r in rows})!=expected:
        raise ValueError('Duplicate precision visits')
    for i,row in enumerate(rows):
        if sha(data/row['cutout'])!=row['cutout_sha256']:
            raise ValueError(f"Bad checksum for {row['visit']}")
        if (i+1)%12==0:
            record('verify_precision_followup_cutouts','succeeded',verified=i+1,total=expected)
    times = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in rows])
    if not np.all((np.diff(times)>0)&(np.diff(times)<=300)):
        raise ValueError('Precision sequence is no longer dense and chronological')
    return rows,times


def measurements(data,archive,rows,record):
    archived = existing_products(archive)
    with datamodels.open(archive/archived[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    positions,ids,_,groups,n_isolated,_ = dense.reference_catalog(archive,ref,PATCH,record,patch_origin=ORIGIN)
    members = np.sort(np.r_[groups[3],groups[4][groups[4]<n_isolated]])
    intended = np.unique(np.r_[groups[2],members])
    _,truth = dense.independent_psfs(data,rows[:CUT],ref,PATCH,positions,ids,groups,record)
    raw = np.full((4,len(rows),len(ids),3),np.nan)
    covariates = np.full((len(rows),len(ids),6),np.nan)
    diagnostics = np.full((len(rows),len(ids),5),np.nan)
    for i,row in enumerate(rows):
        frame,wcs,bounds,sky = dense.load_patch(data/row['cutout'],PATCH)
        centers,cat,shift,matches,residual = dense.geometry(frame,bounds,ref,wcs,positions,ids)
        forced = cat[ids]
        for j in intended:
            raw[0,i,j] = aperture(frame,centers[j],truth,3.5)
            for k,radius in enumerate((3.,3.5,4.25),1):
                raw[k,i,j] = aperture(frame,forced[j],truth,radius)
        phases = 2*np.pi*forced
        covariates[i] = np.column_stack((np.sin(phases),np.cos(phases),
                                        np.full(len(ids),sky),np.linalg.norm(centers-forced,axis=1)))
        diagnostics[i] = np.column_stack((np.full(len(ids),sky),forced%1,centers-forced))
        record('measure_precision_followup_flux','succeeded',visit=row['visit'],matches=int(matches),
               global_dx=float(shift[0]),global_dy=float(shift[1]),astrometric_residual=float(residual))
    return raw,covariates,diagnostics,ids,groups,members


def detrend(series, covariates, train):
    flux,error,throughput = series
    factors = np.ones_like(flux)
    for j in range(flux.shape[1]):
        x = covariates[:,j]
        use = train[np.isfinite(flux[train,j]) & (flux[train,j]>0) & np.isfinite(x[train]).all(axis=1)]
        if len(use)<12:
            continue
        scale = x[use].std(axis=0)
        z = np.clip((x-x[use].mean(axis=0))/np.where(scale>1e-10,scale,1.),-3,3)
        y = np.log(flux[use,j])
        design = z[use]
        coefficients = np.linalg.solve(design.T@design+12*np.eye(x.shape[1]),design.T@(y-y.mean()))
        assessable = np.isfinite(z).all(axis=1)
        factors[assessable,j] = np.exp(np.clip(z[assessable]@coefficients,-.1,.1))
    return flux/factors,error/factors,throughput


def diagnosis(sets,ids,rows,times,indices,telemetry,out,record):
    j, = np.flatnonzero(ids==DIAGNOSTIC_STAR)
    flux,error,_ = (x[:,j] for x in sets[BASE])
    valid = indices[np.isfinite(flux[indices]) & (flux[indices]>0)]
    y = flux[valid]/np.median(flux[valid])-1
    center = y-y.mean()
    blocks = valid//6
    means = {int(b):float(y[blocks==b].mean()) for b in np.unique(blocks)}
    smooth = np.array([means[b] for b in blocks])
    adjacent = np.diff(times[valid]) <=170
    diffs = np.diff(y)[adjacent]
    largest = int(np.argmax(abs(y)))
    without = np.delete(y,largest)
    result = {
        'star':DIAGNOSTIC_STAR,'visits':len(valid),'adjacent_pairs':len(diffs),
        'point_to_point_mad':mad(diffs)/np.sqrt(2),
        'point_to_point_rms':float(np.sqrt(np.mean(diffs**2)/2)),
        'rms':float(np.sqrt(np.mean(y**2))),
        'within_block_rms_after_sample_mean':float(np.sqrt(np.mean((y-smooth)**2))),
        'between_block_fraction_of_variance':float(np.sum((smooth-y.mean())**2)/np.sum(center**2)),
        'block_offsets':means,'largest_residual':float(y[largest]),'largest_residual_visit':rows[valid[largest]]['visit'],
        'largest_residual_fraction_of_squared_scatter':float(y[largest]**2/np.sum(y**2)),
        'rms_without_largest_recentred':float(np.sqrt(np.mean((without-np.median(without))**2))),
    }
    visits = []
    for k,v in enumerate(valid):
        sky,x,y_phase,dx,dy = telemetry[v,j]
        visits.append({'visit':rows[v]['visit'],'block':int(blocks[k]),'relative_residual':float(y[k]),
                       'relative_formal_error':float(error[v]/flux[v]),'sky':float(sky),
                       'phase_x':float(x),'phase_y':float(y_phase),'centroid_dx':float(dx),'centroid_dy':float(dy)})
    csv_output(out/'star_2795_visits.csv',visits)
    write_json(out/'star_2795_rms_diagnosis.json',result)
    record('diagnose_fresh_patch_rms','succeeded',**result)


def summarize(sets,ids,chosen,times,indices):
    per_star = []
    for method,columns in sets.items():
        for j in chosen:
            values = precision(tuple(col[:,j] for col in columns),times,indices)
            covered = bool(values and values['valid']>=np.ceil(.7*len(indices)))
            per_star.append({'method':method,'star':int(ids[j]),'coverage_ok':covered,
                             'point_target':bool(covered and values['point_to_point']<=TARGET),
                             'sustained_target':bool(covered and max(values['point_to_point'],values['rms'])<=TARGET),
                             **{key:(values[key] if values else None)
                                for key in ('valid','pairs','point_to_point','rms','robust_scatter','formal_noise')}})
    paired = set.intersection(*[{r['star'] for r in per_star if r['method']==method and r['coverage_ok']}
                                for method in sets])
    summary = {}
    for method in sets:
        used = [r for r in per_star if r['method']==method and r['coverage_ok']]
        common = [max(r['point_to_point'],r['rms']) for r in used if r['star'] in paired]
        summary[method] = {'selected':len(chosen),'covered':len(used),'paired':len(common),
                           'point_targets':sum(r['point_target'] for r in used),
                           'sustained_targets':sum(r['sustained_target'] for r in used),
                           'paired_median_worst_noise':float(np.median(common)) if common else None}
    return per_star,summary


def contrast_suspect_visit(sets, ids, references, visit_ids, indices, record, output):
    j, = np.flatnonzero(ids==DIAGNOSTIC_STAR)
    i = visit_ids.index(SUSPECT_VISIT)
    detail = {}
    for method, (flux,_,_) in sets.items():
        observed = np.any(np.isfinite(flux[indices]),axis=0)
        base = np.full(len(ids),np.nan)
        base[observed] = np.nanmedian(flux[indices][:,observed],axis=0)
        residual = flux[i]/base-1
        controls = residual[references]
        controls = controls[np.isfinite(controls)]
        detail[method] = {'star_residual':float(residual[j]) if np.isfinite(residual[j]) else None,
                          'reference_count':len(controls),
                          'reference_median_residual':float(np.median(controls)) if len(controls) else None,
                          'reference_mad':mad(controls) if len(controls) else None}
    write_json(output/'suspect_visit_contrast.json',{'visit':SUSPECT_VISIT,'star':DIAGNOSTIC_STAR,'methods':detail})
    record('contrast_suspect_visit_with_reference_stars','succeeded',visit=SUSPECT_VISIT,methods=detail)


def evaluate(data,archive,manifest,out,record,frozen):
    rows,times = read_rows(data,manifest,2*CUT if frozen else CUT,record)
    visit_ids = [r['visit'] for r in rows]
    if frozen and visit_ids[:CUT]!=frozen['development_visits']:
        raise ValueError('Training visits disagree with the frozen fit')
    raw,covariates,telemetry,ids,groups,members = measurements(data,archive,rows,record)
    train = np.flatnonzero(np.arange(CUT)//6 % 2==0)
    test = np.flatnonzero(np.arange(CUT)//6 % 2==1)
    sets = {name:differential(array,groups[2],train,True) for name,array in zip(ARMS,raw)}
    sets[ARMS[-1]] = detrend(sets['forced_3p5'],covariates,train)
    if frozen:
        contrast_suspect_visit(sets,ids,groups[2],visit_ids,test,record,out)
        star_set = set(frozen['stars'])
        chosen = [j for j in members if int(ids[j]) in star_set]
        if len(chosen)!=len(star_set):
            raise ValueError('Frozen stars disagree with the reference catalog')
        final = np.arange(CUT,len(rows))
        selected = frozen['method']
        report = {'visits':len(rows),'frozen_method':selected,'stars':frozen['stars'],
                  'span_hours':float(np.ptp(times)/3600),'new_visit_span_hours':float(np.ptp(times[final])/3600)}
        for label,segment in (('new_visits',final),('all_held_out',np.r_[test,final])):
            per_star,summary = summarize(sets,ids,chosen,times,segment)
            report[label] = summary
            csv_output(out/f'{label}_precision.csv',per_star)
            record('evaluate_longer_precision_holdout','succeeded',segment=label,methods=summary,
                   selected_method=selected)
        write_json(out/'longer_precision_report.json',report)
    else:
        diagnosis(sets,ids,rows,times,test,telemetry,out,record)
        ranking = []
        for j in members:
            score = precision(tuple(col[:,j] for col in sets[BASE]),times,train)
            if score and score['valid']>=np.ceil(.7*len(train)):
                ranking.append((max(score['point_to_point'],score['rms']),j))
        chosen = [j for _,j in sorted(ranking)[:12]]
        j, = np.flatnonzero(ids==DIAGNOSTIC_STAR)
        if j not in chosen:
            chosen.append(j)
        per_star,summary = summarize(sets,ids,chosen,times,test)
        if len(chosen)<3 or not summary[BASE]['paired']:
            raise ValueError('Insufficient paired measurements to freeze an improvement')
        selected = min(ARMS,key=lambda method:(-summary[method]['sustained_targets'],
                                              summary[method]['paired_median_worst_noise']))
        stars = [int(ids[j]) for j in chosen]
        csv_output(out/'tuning_precision.csv',per_star)
        record('freeze_precision_improvement','succeeded',method=selected,stars=stars,methods=summary)
        write_json(out/'precision_followup_frozen.json',{'method':selected,'stars':stars,
                   'development_visits':visit_ids,'methods':summary})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--archive',type=Path,default=Path('/archive'))
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--frozen',type=Path)
    args = parser.parse_args()
    frozen = json.loads(args.frozen.read_text()) if args.frozen else None
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','roman_precision_followup') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            evaluate(args.data,args.archive,args.manifest,args.output,record,frozen)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
