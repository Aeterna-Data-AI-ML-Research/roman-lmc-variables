"""Remove the measured narrow-band pointing term and score every source before ranking."""
import json
import sqlite3
from contextlib import closing

import numpy as np
from scipy.stats import beta

from roman_dense_cutouts import sha
from roman_lmc_discovery_pixels import FRESH,PATCHES
from roman_lmc_discovery_search import SCORES,blocks,calibrate,measures,standardized
from validate_source import csv_output

PERIOD = 23.42/60
ALIAS_BAND = (.38,.42)
FOLDS = 4
RIDGE = 8.


def trace_basis(time,centers,eligible,ratio,brightness):
    ref=np.flatnonzero(eligible&(ratio<=.15))
    if len(ref)<20:
        ref=np.flatnonzero(eligible)
    ref=ref[np.argsort(-brightness[ref])][:128]
    offsets=centers[:,ref].astype(float)
    trace=np.full((len(time),2),np.nan)
    phase=2*np.pi*(time-time[0])/PERIOD
    harmonic=np.column_stack((np.sin(phase),np.cos(phase)))
    group_id=np.zeros(len(time),dtype=int)
    for k,segment in enumerate(blocks(time,.5)):
        sample=offsets[segment]
        counts=np.isfinite(sample).sum(axis=1).min(axis=1)
        anchor=np.nanmedian(sample,axis=0)
        good=counts>=5
        trace[segment[good]]=np.nanmedian(sample[good]-anchor,axis=1)
        group_id[segment]=k
    good=np.isfinite(trace).all(axis=1)
    base=np.eye(group_id.max()+1)[group_id]
    design=np.column_stack((harmonic,base))
    solution=np.linalg.lstsq(design[good],trace[good],rcond=None)[0][:2]
    measured=harmonic@solution
    rms=np.sqrt(np.mean(measured[good]**2,axis=0))
    predictors=measured/np.maximum(rms,1e-6)
    return trace,measured,predictors,base,good,ref


def corrected_curve(flux,error,predictors,base,good,fold):
    valid=np.isfinite(flux)&np.isfinite(error)&(error>0)&good
    if valid.sum()<24:
        return flux.copy(),False
    corrected=flux.copy()
    level=np.median(flux[valid])
    if level<=0:
        return corrected,False
    typical=np.median(error[valid])
    if typical<=0:
        return corrected,False
    weight=np.square(typical/np.maximum(error,.3*typical))
    applied=False
    for i in range(FOLDS):
        train=valid&(fold!=i)
        evaluation=valid&(fold==i)
        if train.sum()<18 or not evaluation.any():
            continue
        s=np.column_stack((base[train],predictors[train]))
        w=weight[train]
        normal=s.T@(w[:,None]*s)
        normal[-2:,-2:]+=RIDGE*np.eye(2)
        for _ in range(2):
            fit=np.linalg.lstsq(normal,s.T@(w*(flux[train]/level)),rcond=None)[0]
            residual=flux[train]/level-s@fit
            scatter=max(1.4826*np.median(abs(residual-np.median(residual))),typical/level,1e-8)
            robust=np.minimum(1.,2.5*scatter/np.maximum(abs(residual),1e-10))
            w=weight[train]*robust
            normal=s.T@(w[:,None]*s)
            normal[-2:,-2:]+=RIDGE*np.eye(2)
        coeff=np.linalg.lstsq(normal,s.T@(w*(flux[train]/level)),rcond=None)[0][-2:]
        corrected[evaluation]-=level*(predictors[evaluation]@coeff)
        applied=True
    return corrected,applied


def rate_cutoff(n,count):
    return float(beta.ppf(.95,count+1,n-count)) if n and count<n else 1.


def in_alias(period):
    return period is not None and ALIAS_BAND[0]<=period<=ALIAS_BAND[1]


def preservation(time,flux,error,predictors,base,good,fold,stars):
    values={}
    for period in (PERIOD,.55,1.1):
        ratios=[]
        for j in stars:
            f,e=flux[:,j],error[:,j]
            mask=np.isfinite(f)&np.isfinite(e)&(e>0)&good
            if mask.sum()<36:
                continue
            clock=time[mask]
            if np.ptp(clock)<2*period:
                continue
            level=np.median(f[mask])
            phase=2*np.pi*(time-time[0])/period+.75
            signal=.03*level*np.sin(phase)
            old,_=corrected_curve(f,e,predictors,base,good,fold)
            new,_=corrected_curve(f+signal,e,predictors,base,good,fold)
            design=np.column_stack((np.sin(phase[mask]),np.cos(phase[mask]),base[mask]))
            coeff=np.linalg.lstsq(design/e[mask,None],(new-old)[mask]/e[mask],rcond=None)[0]
            ratios.append(float(np.linalg.norm(coeff[:2])/(.03*level)))
        values[f'{60*period:.2f}min']=dict(controls=len(ratios),
             median_amplitude_retained=float(np.median(ratios)) if ratios else None)
    return values


def run(work,analysis,archive,record):
    baseline_queue=json.loads((archive/'candidate_queue.json').read_text())
    by_patch={p:[r for r in baseline_queue if r['patch']==p] for p in (*PATCHES,FRESH)}
    baseline_db=f'file:{archive}/progress.sqlite3?mode=ro'
    tables,reports,new_lcs=[],{},[]
    with closing(sqlite3.connect(baseline_db,uri=True)) as db:
        for patch in (*PATCHES,FRESH):
            path=work/f'{patch}_pixels.npz'
            meta=json.loads((archive/f'{patch}_extraction.json').read_text())
            if sha(path)!=meta['checkpoint_sha256']:
                raise ValueError(f'{patch}: photometry checksum mismatch')
            with np.load(path,allow_pickle=False) as saved:
                v={k:saved[k] for k in ('time','flux','error','centers','eligible','ratio','brightness',
                                        'role','reserved','bins','trials','sky','utc','visit')}
            t=v['time']
            raw,harmonic,predictors,base,good,refs=trace_basis(t,v['centers'],v['eligible'],v['ratio'],v['brightness'])
            # Every prediction is made from other time blocks of the source.
            fold=((np.arange(len(t))//6)%FOLDS).astype(int)
            csv_output(analysis/f'{patch}_pointing_trace.csv',[
                dict(visit=str(visit),time_hours=float(t[i]),dx=float(raw[i,0]),dy=float(raw[i,1]),
                     dx_23m=float(harmonic[i,0]),dy_23m=float(harmonic[i,1]),fold=int(fold[i]),valid=bool(good[i]))
                for i,visit in enumerate(v['visit'])])
            original={j:json.loads(val) for j,val in db.execute('SELECT source,payload FROM scores WHERE patch=?',(patch,))}
            scores={}
            fluxes=np.full(v['flux'].shape,np.nan)
            corrected_n=0
            for source in np.flatnonzero(v['eligible']):
                j=int(source)
                f,applied=corrected_curve(v['flux'][:,j],v['error'][:,j],predictors,base,good,fold)
                corrected_n+=applied
                fluxes[:,j]=f
                result=measures(t,f,v['error'][:,j])
                if result is not None:
                    scores[j]=result
            calibration=calibrate(scores,v)
            base_ids={r['source'] for r in by_patch[patch]}
            rows=[]
            for j,score in scores.items():
                threshold=calibration[(int(v['ratio'][j]>.25),v['bins'][j])]
                z=standardized(score,threshold)
                if score['event']['statistic']<5:
                    z[2]=min(z[2],0.)
                k=int(np.argmax(z))
                prior=original[j]
                rows.append(dict(patch=patch,source=j,ra_deg=float(v['sky'][0,j]),dec_deg=float(v['sky'][1,j]),
                    score=float(z[k]),threshold=threshold[2],alert=bool(z[k]>=threshold[2]),detector=SCORES[k],
                    period_hours=score['period_hours'],ls_power=score['ls_power'],old_score=prior['score'],
                    old_alert=prior['alert'],old_period_hours=prior.get('period_hours'),control=prior['control'],
                    previous_queue=j in base_ids))
            rows.sort(key=lambda r:(-r['score'],r['source']))
            alerts=[r for r in rows if r['alert']]
            queue=alerts[:50]
            for k,r in enumerate(rows,1):
                r['rank']=k
                r['review_queue']=r['alert'] and k<=50
            entrants=[r for r in queue if not r['previous_queue']]
            controls=sum(r['control'] for r in rows)
            prior_controls=sum(r['control'] and r['old_alert'] for r in rows)
            after_controls=sum(r['control'] and r['alert'] for r in rows)
            reports[patch]=dict(scored=len(rows),corrected=corrected_n,pointing_reference_stars=len(refs),
               baseline_queue=len(base_ids),reranked_queue=len(queue),entrants=len(entrants),
               new_above_threshold=sum(not r['old_alert'] for r in entrants),
               near_alias_before=sum(in_alias(r['period_hours']) for r in by_patch[patch]),
               near_alias_after=sum(in_alias(r['period_hours']) for r in queue),
               baseline_alerts=sum(r['old_alert'] for r in rows),reranked_alerts=len(alerts),controls=controls,
               baseline_control_alerts=prior_controls,reranked_control_alerts=after_controls,
               reranked_control_upper95=rate_cutoff(controls,after_controls),
               injected_flux_preservation=preservation(t,v['flux'],v['error'],predictors,base,good,fold,
                  [j for j in scores if original[j]['control'] and not original[j]['alert']][:36]))
            for row in entrants:
                j=row['source']
                new_lcs.extend(dict(patch=patch,source=j,visit=str(visit),utc=float(v['utc'][i]),
                    flux_before=float(v['flux'][i,j]),flux_after=float(fluxes[i,j]),error=float(v['error'][i,j]))
                    for i,visit in enumerate(v['visit']))
            tables.extend(rows)
            record('pointing_recalibration_rerank','succeeded',patch=patch,result=reports[patch])
    csv_output(analysis/'pointing_all_scores.csv',tables)
    csv_output(analysis/'pointing_review_queue.csv',[r for r in tables if r['review_queue']],fields=list(tables[0]))
    csv_output(analysis/'pointing_entrant_light_curves.csv',new_lcs,
               fields=['patch','source','visit','utc','flux_before','flux_after','error'])
    return dict(pointing_period_min=PERIOD*60,folds=FOLDS,ridge=RIDGE,patches=reports)
