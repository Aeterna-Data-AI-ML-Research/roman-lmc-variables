"""Blind time-series transit benchmark on paired dense Roman controls."""
import json

import numpy as np
from scipy.stats import beta

from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_night_validation import recenter_whitened,rotations
from roman_lmc_microstamps_secondary import centered
from validate_source import csv_output

PERIODS=np.arange(2.5,7.0001,.125)
DURATIONS=np.array([.25,.5,.75,1.])
PHASES=32
EXPOSURE=66.4/3600
INJECTION_PERIODS=np.array([3.,4.,5.,6.,7.])
INJECTION_DURATIONS=np.array([20.,40.,60.])/60
TRIALS=320
NULL_TRIALS=512


def fractions(time,period,epoch,duration):
    distance=(time-epoch+period/2)%period-period/2
    left=np.maximum(distance-EXPOSURE/2,-duration/2)
    right=np.minimum(distance+EXPOSURE/2,duration/2)
    return np.maximum(right-left,0.)/EXPOSURE


def coverage(components,events):
    inside=components>=.5
    yes=[]
    for mask,ids in zip(inside.T,events.T,strict=True):
        cycles=ids[mask]
        yes.append(len(cycles)>=6 and np.count_nonzero(np.bincount(cycles-cycles.min())>=2)>=3
                   and np.count_nonzero(~mask)>=10)
    return np.array(yes,dtype=bool)


def templates(time):
    period,duration,phase=np.meshgrid(PERIODS,DURATIONS,np.arange(PHASES)/PHASES,indexing='ij')
    period,duration,phase=[a.ravel() for a in (period,duration,phase)]
    epoch=phase*period
    t=time[:,None]
    component=fractions(t,period,epoch,duration)
    events=np.floor((t-epoch)/period+.5).astype(np.int16)
    allowed=coverage(component,events)
    return component[:,allowed],period[allowed]


def indices(f,e,b):
    good=good_flux(f[0],e[0])&good_flux(f[1],e[1])
    groups=[x for x in np.unique(b[good]) if np.sum(good&(b==x))>=6]
    return np.flatnonzero(good&np.isin(b,groups))


def prepare(b,raw,err,component):
    f,e=raw.copy(),err.copy()
    for group in np.unique(b):
        use=b==group
        level=float(np.median(f[use]))
        if level<=0:
            return None
        f[use],e[use]=f[use]/level-1,e[use]/level
    if not component.shape[1]:
        return None
    y=centered(f,b,e**-2)/e
    design=centered(component,b,e**-2)/e[:,None]
    scales=np.linalg.norm(design,axis=0)
    basis=design/np.maximum(scales,1e-15)
    return y,e,basis


def peak(signal,basis):
    scores=-signal@basis
    idx=np.argmax(scores,axis=1)
    return scores[np.arange(len(idx)),idx],idx


def randomized_parameters(time,source):
    rng=np.random.default_rng(7751+source)
    period=rng.choice(INJECTION_PERIODS,TRIALS)
    duration=rng.choice(INJECTION_DURATIONS,TRIALS)
    epoch=rng.uniform(0,1,TRIALS)*period
    t=time[:,None]
    common=fractions(t,period,epoch,duration)
    events=np.floor((t-epoch)/period+.5).astype(np.int16)
    use=coverage(common,events)
    return common[:,use],period[use]


def tested_injections(signal,error,b,design,component,periods,cube,truth_period,threshold,oracle_threshold,
                      *,depths=(.01,.02),score_rescale=None):
    scores0,winning=peak(signal[None],design)
    baseline=scores0[0]
    changed=centered(cube,b,error**-2).T/error
    size=np.linalg.norm(changed,axis=1)
    reference=-np.divide(changed@signal,size,out=np.zeros(len(size)),where=size>0)
    output=[]
    for depth in depths:
        rescale=score_rescale(depth) if score_rescale is not None and len(changed) else 1.
        if not len(changed):
            measured=0
        else:
            scores,match=peak(signal[None,:]-depth*changed,design)
            scores=scores*rescale
            hits=scores>=threshold
            predicted=component[:,match]>=.5
            intended=cube>=.5
            overlap=np.sum(predicted&intended,axis=0)/np.maximum(np.sum(predicted|intended,axis=0),1)
            measured=int(np.sum(hits&(abs(periods[match]-truth_period)<=.126)&(overlap>=.5))) if baseline<threshold else 0
        oracle_score=(reference+depth*size)*rescale
        oracle=int(np.sum((reference<oracle_threshold)&(oracle_score>=oracle_threshold)&(size>0)))
        output.append(dict(depth=depth,covered=len(changed),recovered=measured,oracle_recovered=oracle,trials=TRIALS,
                           baseline_alert=bool(baseline>=threshold),baseline_score=float(baseline),
                           winning_period_hours=float(periods[winning[0]]),oracle_threshold=oracle_threshold,
                           median_exact_depth_error=float(np.median(1/size[size>0])) if np.any(size>0) else None))
    return output


def load_controls(archive):
    controls=json.loads(archived(archive/'dense_control_catalog.json').read_text())
    with np.load(archived(archive/'dense_control_series.npz')) as f:
        t,b,series=[f[k] for k in ('time','segments','series')]
    return controls,t,b,series


def calibrate_nulls(controls,t,b,series,record):
    cache={}
    # Build each discovery null from other stamp footprints, excluding the evaluated star's entire stamp.
    for j,r in enumerate(controls):
        f,e=series[:,0,:,j],series[:,1,:,j]
        ii=indices(f,e,b)
        if len(ii)<100:
            continue
        component,period=templates(t[ii])
        prepared=[prepare(b[ii],f[k,ii],e[k,ii],component) for k in range(2)]
        if any(x is None for x in prepared):
            continue
        cube,truth=randomized_parameters(t[ii],r['source'])
        if not len(truth):
            continue
        scores=[]
        for y,err,design in prepared:
            null=recenter_whitened(rotations(y,b[ii],NULL_TRIALS,np.random.default_rng(106+j)),err,b[ii])
            oracle=centered(cube,b[ii],err**-2).T/err
            size=np.linalg.norm(oracle,axis=1)
            oracle=oracle/np.maximum(size[:,None],1e-15)
            fixed=np.random.default_rng(1304+j).integers(0,len(oracle),size=NULL_TRIALS)
            scores.append((peak(null,design)[0],-np.sum(null*oracle[fixed],axis=1)))
        cache[j]=scores
        if len(cache)%8==0:
            record('null_calibration_checkpoint','succeeded',stars=len(cache))
    return cache


def thresholds(controls,cache,anchor,method):
    parents=[scores[method] for i,scores in cache.items() if controls[i]['anchor']!=anchor]
    return tuple(float(np.quantile(np.concatenate(samples),.99,method='higher'))
                 for samples in zip(*parents,strict=True))


def run(archive,output,record):
    controls,t,b,series=load_controls(archive)
    cache=calibrate_nulls(controls,t,b,series,record)
    groups={controls[i]['anchor'] for i in cache}
    if len(cache)<10 or len(groups)<4:
        return dict(status='insufficient_matched_controls',stars=len(cache),footprints=len(groups))
    results=[]
    for j in cache:
        r=controls[j]; f,e=series[:,0,:,j],series[:,1,:,j]
        ii=indices(f,e,b)
        component,periods=templates(t[ii])
        cube,truth=randomized_parameters(t[ii],r['source'])
        for k,method in enumerate(('native','aperture')):
            threshold,oracle_threshold=thresholds(controls,cache,r['anchor'],k)
            y,err,basis=prepare(b[ii],f[k,ii],e[k,ii],component)
            for row in tested_injections(y,err,b[ii],basis,component,periods,cube,truth,threshold,oracle_threshold):
                results.append(dict(row,method=method,patch=r['patch'],source=r['source'],stamp=r['anchor'],
                                    visits=len(ii),threshold=threshold))
        if (len(results)//4)%8==0:
            record('transit_injection_checkpoint','succeeded',stars=len(results)//4)
    csv_output(output/'dense_transit_benchmark.csv',results)
    metrics=[]
    for method in ('native','aperture'):
        for depth in (.01,.02):
            rows=[r for r in results if r['method']==method and r['depth']==depth]
            recovered,oracle,covered,trials=[sum(r[k] for r in rows) for k in ('recovered','oracle_recovered','covered','trials')]
            alerts=sum(r['baseline_alert'] for r in rows)
            metrics.append(dict(method=method,depth=depth,stars=len(rows),alerts=alerts,trials=trials,covered=covered,
                                recovered=recovered,conditional=recovered/covered if covered else None,
                                oracle_recovered=oracle,oracle_conditional=oracle/covered if covered else None,
                                median_exact_depth_error=float(np.median([r['median_exact_depth_error'] for r in rows
                                                                        if r['median_exact_depth_error'] is not None])),
                                overall=recovered/trials,upper_95=1. if alerts==len(rows) else float(beta.ppf(.95,alerts+1,len(rows)-alerts))))
    return dict(status='succeeded',stars=len(cache),footprints=len(groups),metrics=metrics,
                period_grid_hours=PERIODS.tolist(),duration_grid_minutes=(DURATIONS*60).tolist(),
                fixed_period_tolerance_hours=.126,minimum_event_mask_overlap=.5,
                coverage='At least three events with two half-covered visits each, and ten other visits',
                simultaneous_calibration='99th percentile of shifted segments from all other stamp footprints',
                injections='Exposure-integrated box dips in original light curves. Recovery needs a threshold pass, matching period and a quiet original.' )
