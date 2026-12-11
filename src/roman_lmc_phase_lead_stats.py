"""Test phase robustness and independent frequency-lobe repetition for six leads."""
from pathlib import Path

import numpy as np

from expanded_sample import write_json
from roman_lmc_confirmation import archived
from roman_lmc_followup_scoring import load_flux, usable
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms
from roman_lmc_night_transits import fractions, prepare
from roman_lmc_night_validation import recenter_whitened
from validate_source import csv_output

WORK,FOLLOWUP,ORIGINAL=map(Path,('/night','/followup','/original'))
SMOOTH=(212287,184508)


def harmonic_score(t,b,y,e,period,features=None):
    phase=2*np.pi*t/period
    sine=centered(np.column_stack((np.sin(phase),np.cos(phase))),b,e**-2)/e[:,None]
    if features is not None:
        nuisance=centered(features,b,e**-2)/e[:,None]
        u,s,_=np.linalg.svd(nuisance,full_matrices=False)
        q=u[:,s>max(float(s[0]),1e-15)*1e-7]
        y=y-q@(q.T@y)
        sine-=q@(q.T@sine)
    coef=np.linalg.lstsq(sine,y,rcond=None)[0]
    return float(np.linalg.norm(sine@coef)),float(np.linalg.norm(coef))


def reference_time():
    import json
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    return np.datetime64(original['visits'][0]['utc'].replace('+00:00','')).astype('datetime64[us]')


def cached_phase(stars):
    from roman_lmc_phase_test import guarded_vectors, phase_fields
    archives=[load_flux(archived(FOLLOWUP/f'{role}_flux.npz')) for role in ('develop','holdout')]
    output=[]
    for source,lead in stars.items():
        data=next(a for a in archives if source in a['source'])
        k=data['arms'].tolist().index('wcs')
        j=np.flatnonzero(data['source']==source)[0]
        rates=data['rates'][k,:,:,j].T.copy()
        phase=data['features'][:,j,4:6]
        rates[:,~np.isfinite(phase).all(axis=1)]=np.nan
        t,b=data['time'],data['segments']
        keep=usable(t,b,rates)
        if keep is None:
            continue
        dt,blocks=t[keep],b[keep]
        p=lead['period']
        box=fractions(dt,lead['best_box_period'],lead['epoch'],lead['duration_minutes']/60.)[:,None]
        e,_=error_arms(dt,blocks,rates[:,keep],(1.,0.),box)[2]
        y,err,d=prepare(blocks,rates[0,keep],e,box)
        x=phase_fields(phase[keep],1)
        if source in SMOOTH:
            raw,amplitude=harmonic_score(dt,blocks,y,err,p)
            new,corrected=harmonic_score(dt,blocks,y,err,p,x)
            mode='sine'
        else:
            raw=float(-y@d[:,0])
            amplitude=raw/max(float(np.linalg.norm(centered(box,blocks,err**-2)/err[:,None])),1e-12)
            new=float(y@guarded_vectors(box,err,blocks,x,[0])[0])
            corrected=None
            mode='box'
        output.append(dict(source=source,visits=int(keep.sum()),period_hours=p,model=mode,
                           original_score=raw,phase_adjusted_score=new,original_amplitude=amplitude,
                           phase_adjusted_amplitude=corrected))
    return output


def independent(stars,curves):
    """Test a fixed discovery lobe against a short-block sign-flip null."""
    from roman_lmc_phase_test import phase_fields
    epoch=reference_time()
    results=[]
    for j,(source,s) in enumerate(stars.items()):
        for block in (1,2):
            rows=sorted((r for r in curves if r['source']==source and r['block']==block),key=lambda r:r['utc'])
            if len(rows)<24:
                results.append(dict(source=source,block=block,visits=len(rows),status='insufficient_usable_visits'))
                continue
            t=np.array([np.datetime64(r['utc'].replace('+00:00','')).astype('datetime64[us]') for r in rows])
            t=(t-epoch).astype('timedelta64[us]').astype(float)/3.6e9
            groups=np.cumsum(np.r_[0.,np.diff(t)]>.35)
            # Sparse segments share one offset; the long, connected segments get independent baselines.
            small=[g for g in np.unique(groups) if np.count_nonzero(groups==g)<8]
            groups=np.where(np.isin(groups,small),-1,groups)
            f=np.array([r['flux'] for r in rows])
            err=np.array([r['error'] for r in rows])
            # Estimate the residual scale from adjacent visits while preserving Level 2 relative weights.
            short=(np.diff(t)<=5/60)&(np.diff(groups)==0)
            if short.sum()<15:
                results.append(dict(source=source,block=block,visits=len(rows),status='insufficient_adjacent_pairs'))
                continue
            level=np.median(f)
            ref=np.diff(f)[short]/np.hypot(err[1:],err[:-1])[short]
            scale=max(1.4826*np.median(abs(ref-np.median(ref))),.01)
            e=err*scale/level
            y=centered(f/level-1,groups,e**-2)/e
            phase=np.array([[r['phase_x'],r['phase_y']] for r in rows])
            nuisance=centered(phase_fields(phase,1),groups,e**-2)/e[:,None]
            u,v,_=np.linalg.svd(nuisance,full_matrices=False)
            q=u[:,v>max(float(v[0]),1e-15)*1e-7]
            y=y-q@(q.T@y)
            frequencies=np.linspace(1/s['period']-1/(2*21.14),1/s['period']+1/(2*21.14),25)
            _,bins=np.unique(np.floor((t-t.min())/.5).astype(int),return_inverse=True)
            if len(np.unique(bins))<8:
                results.append(dict(source=source,block=block,visits=len(rows),status='insufficient_null_blocks'))
                continue
            rng=np.random.default_rng(1018+block+j)
            signs=1-2*rng.integers(0,2,size=(512,int(bins.max())+1))
            null=recenter_whitened(y[None,:]*signs[:,bins],e,groups)
            vectors=np.vstack((y,null))
            vectors-=vectors@q@q.T
            if source in SMOOTH:
                tests=[]
                for frequency in frequencies:
                    angle=2*np.pi*t*frequency
                    basis=centered(np.column_stack((np.sin(angle),np.cos(angle))),groups,e**-2)/e[:,None]
                    basis-=q@(q.T@basis)
                    orth=np.linalg.qr(basis,mode='reduced')[0]
                    tests.append(np.sum((vectors@orth)**2,axis=1))
                scores=np.stack(tests,axis=1)
                order=frequencies
            else:
                frequency,phase=np.meshgrid(frequencies,np.arange(32)/32,indexing='ij')
                period=1/frequency.ravel()
                box=fractions(t[:,None],period,phase.ravel()*period,s['duration_minutes']/60.)
                inside=box>=.5
                counts=inside.sum(axis=0)
                cyc=np.floor((t[:,None]-phase.ravel()*period)/period+.5)
                events=np.array([len(np.unique(cyc[:,i][inside[:,i]])) for i in range(len(period))])
                allowed=(counts>=6)&(events>=2)&((len(t)-counts)>=10)
                basis=centered(box[:,allowed],groups,e**-2)/e[:,None]
                if not basis.shape[1]:
                    results.append(dict(source=source,block=block,visits=len(rows),status='insufficient_event_coverage'))
                    continue
                basis-=q@(q.T@basis)
                basis/=np.maximum(np.linalg.norm(basis,axis=0),1e-15)
                scores=-vectors@basis
                order=frequency.ravel()[allowed]
            best=int(np.argmax(scores[0]))
            p=(1+np.count_nonzero(scores[1:].max(axis=1)>=scores[0,best]))/len(scores)
            span=float(np.ptp(t))
            cycles=span/s['period']
            results.append(dict(source=source,block=block,visits=len(rows),status='tested',
                                discovery_period_hours=s['period'],independent_period_hours=float(1/order[best]),
                                span_hours=span,cycles_at_discovery_period=cycles,
                                block_sign_p=float(p),passes_six_source_threshold=bool(p<=.05/12 and cycles>=1.5)))
    return results


def assess(stars,curves,record):
    cached=cached_phase(stars)
    independent_results=independent(stars,curves)
    output=dict(cached_phase=cached,independent=independent_results)
    write_json(WORK/'lead_phase_and_repeat.json',output)
    record('lead_phase_and_repeat','succeeded',cached=len(cached),
           independent_tests=sum(r['status']=='tested' for r in independent_results))
    return output
