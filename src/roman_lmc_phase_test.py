"""Protected pixel-phase and common-mode regression for WFI09 transit searches."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_scoring import load_flux, templates, usable, vet
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms
from roman_lmc_night_transits import peak, prepare, randomized_parameters
from roman_lmc_offline_refinement import archive_results
from validate_source import csv_output

WORK,OUT,FOLLOWUP,ORIGINAL = map(Path,('/night','/reported','/followup','/original'))
ARMS = {'original':(0,0),'phase':(1,0),'phase_cbv':(1,2),'phase2_cbv':(2,2)}
DEPTH = .01


def phase_fields(phase,order):
    angles = [(1,0),(0,1),(1,1),(1,-1),(2,0),(0,2)] if order==2 else [(1,0),(0,1),(1,1),(1,-1)]
    position=2*np.pi*phase@np.asarray(angles).T
    return np.column_stack((np.sin(position),np.cos(position)))


def compute_cbv(data, folds, excluded=None):
    """Build two common modes from stars outside the scored detector stripe."""
    r=data['rates'][data['arms'].tolist().index('wcs'),:,0]
    allowed=np.ones(r.shape[1],dtype=bool) if excluded is None else folds!=excluded
    r=r[:,allowed]
    b=data['segments']
    normalized=np.full_like(r,np.nan)
    for group in np.unique(b):
        use=b==group
        eligible=np.isfinite(r[use]).any(axis=0)
        level=np.nanmedian(r[use][:,eligible],axis=0)
        good=np.flatnonzero(eligible)[level>0]
        normalized[np.ix_(use,good)]=r[np.ix_(use,good)]/level[level>0]-1
    # Winsorization prevents the brightest pulsators from defining a common mode.
    eligible=np.isfinite(normalized).sum(axis=0)>=100
    v=normalized[:,eligible]
    scale=np.maximum(1.4826*np.nanmedian(abs(v),axis=0),.003)
    v=np.nan_to_num(np.clip(v/scale,-3,3))
    u,_,_=np.linalg.svd(v,full_matrices=False)
    return u[:,:2]*np.sqrt(len(b))


def project(y,bank,b,error,features):
    x=centered(features,b,error**-2)/error[:,None]
    u,s,_=np.linalg.svd(x,full_matrices=False)
    q=u[:,s>max(float(s[0]),1e-15)*1e-7]
    adjusted=bank-q@(q.T@bank)
    return y-(y@q)@q.T,adjusted/np.maximum(np.linalg.norm(adjusted,axis=0),1e-15)


def guarded_vectors(component, error, b, features, selected):
    """Construct a linear dip score whose nuisance estimate sees zero in-event samples."""
    indicators=(b[:,None]==np.unique(b)).astype(float)
    X=np.column_stack((indicators,features))/error[:,None]
    vectors={}
    ridge=np.r_[np.full(indicators.shape[1],1e-9),np.full(features.shape[1],1.)]
    for i in np.unique(selected):
        box=component[:,i]
        outside=box<=1e-10
        # An entire segment in transit supplies no reference level for the guarded contrast.
        supported=np.sum(indicators[outside],axis=0)>=3
        dip=(box/error)*(indicators@supported)
        xo=X[outside]
        lhs=xo.T@xo+np.diag(ridge)
        correction=np.linalg.solve(lhs,X.T@dip)
        contrast=-dip
        contrast[outside]+=xo@correction
        vectors[i]=contrast/max(float(np.linalg.norm(contrast)),1e-15)
    return vectors


def measure_search(t,b,f,e,identifier,features,thresholds,response=None,*,details=False):
    bank=templates(t)
    component,periods,_,_=bank
    cube,truth=randomized_parameters(t,identifier)
    if not len(truth) or not component.shape[1]:
        return None
    injections=cube if response is None else cube*response[:,None]
    errors,rescale=error_arms(t,b,np.array([f,e]),(1.,0.),injections)[2]
    original,error,basis=prepare(b,f,errors,component)
    delta=centered(injections,b,error**-2).T/error
    y=np.vstack((original,original-DEPTH*delta))
    scale=np.r_[1.,rescale(DEPTH)]
    if features is None:
        z,winner=peak(y,basis)
    else:
        projected,nominations=project(y,basis,b,error,features)
        _,winner=peak(projected,nominations)
        weight=guarded_vectors(component,error,b,features,winner)
        z=np.einsum('ij,ij->i',y,np.stack([weight[i] for i in winner]))
    above=z*scale>=thresholds[0]
    predicted,intended=component[:,winner[1:]]>=.5,cube>=.5
    overlap=np.sum(predicted&intended,axis=0)/np.maximum(np.sum(predicted|intended,axis=0),1)
    hits=above[1:]&(abs(periods[winner[1:]]-truth)<=.126)&(overlap>=.5)
    retain=np.r_[above[0],hits]
    if retain.any():
        flags,_=vet(y[retain],t,b,error,bank,basis,winner[retain],scale[retain])
        retain[retain]=~flags.any(axis=1)
    recovered=int(retain[1:].sum()) if not retain[0] else 0
    result=dict(covered=len(truth),trials=320,recovered=recovered,alert=bool(retain[0]),
                unvetted_alert=bool(above[0]),max_guard_z=float(z[0]),period=float(periods[winner[0]]))
    if details:
        result.update(raw_recovered=int(hits.sum()) if not above[0] else 0)
    return result


def arm_features(arm,phase,cbv):
    order,n=ARMS[arm]
    if not order:
        return None
    return np.column_stack((phase_fields(phase,order),cbv[:,:n]))


def cohort(data,selected,cbvs,folds,thresholds,record,*,responses=None):
    i=data['arms'].tolist().index('wcs')
    rates,features=data['rates'][i],data['features']
    output=[]
    for j,source in enumerate(data['source']):
        r=rates[:,:,j].T.copy()
        phases=features[:,j,4:6]
        valid=np.isfinite(phases).all(axis=1)
        if responses is not None:
            valid &= np.isfinite(responses[:,j])
        r[:,~valid]=np.nan
        t,b=data['time'],data['segments']
        keep=usable(t,b,r)
        if keep is None or data['saturation'][j]:
            continue
        for k in selected:
            fit=arm_features(k,phases[keep],cbvs[int(folds[j])][keep])
            response=None if responses is None else responses[keep,j]
            result=measure_search(t[keep],b[keep],*r[:,keep],int(source),fit,thresholds,response)
            if result:
                output.append(dict(source=int(source),arm=k,visits=int(keep.sum()),**result))
        if (j+1)%25==0 or j+1==len(data['source']):
            record('phase_search_checkpoint','succeeded',stars=j+1,methods=list(selected),native=responses is not None)
    return output


def metrics(rows,arms):
    result={}
    for arm in arms:
        group=[r for r in rows if r['arm']==arm]
        n=len(group)
        if not n:
            result[arm]=dict(stars=0)
            continue
        total={k:sum(r[k] for r in group) for k in ('covered','trials','recovered','alert','unvetted_alert')}
        alerts=total['alert']
        result[arm]=dict(stars=n,**total,covered_recovery=total['recovered']/total['covered'],
                         overall_recovery=total['recovered']/total['trials'],
                         alert_upper_95=float(beta.ppf(.95,alerts+1,n-alerts)) if alerts<n else 1.)
    return result


def code():
    directory=Path(__file__).parent
    return {k:sha(directory/k) for k in ('roman_lmc_phase_test.py','roman_lmc_night_transits.py',
                                        'roman_lmc_followup_scoring.py')}


def phase(record):
    development=load_flux(archived(FOLLOWUP/'develop_flux.npz'))
    split=json.loads(archived(FOLLOWUP/'split.json').read_text())
    if set(development['source'])!=set(split['develop']):
        raise ValueError('Unexpected stars in development')
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    coords={x['source']:x['xy'] for x in original['stars']}
    folds=np.array([int(coords[int(s)][1]//512)%5 for s in development['source']])
    cbvs={j:compute_cbv(development,folds,j) for j in set(folds)}
    fitted=cohort(development,ARMS,cbvs,folds,original['thresholds'],record)
    csv_output(WORK/'phase_development_trials.csv',fitted)
    estimates=metrics(fitted,ARMS)
    eligible=[k for k in ARMS if k!='original' and estimates[k]['stars']>=285
              and estimates[k]['alert']<=estimates['original']['alert']]
    chosen=max(eligible,key=lambda k:estimates[k]['overall_recovery']) if eligible else 'phase_cbv'
    save_npz(WORK/'phase_cbv.npz',cbv=compute_cbv(development,folds))
    seal=dict(chosen=chosen,thresholds=original['thresholds'],code=code(),
              cbv_sha256=sha(WORK/'phase_cbv.npz',retries=5),validation=split['holdout'])
    write_json(WORK/'phase_freeze.json',seal)
    record('phase_method_frozen','succeeded',chosen=chosen)
    return dict(chosen=chosen,metrics=estimates,eligible_methods=eligible)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('phase','native'))
    stage=parser.parse_args().stage
    with progress_run(WORK/'progress.sqlite3',f'roman_phase_{stage}') as record:
        with resource_log(WORK/f'{stage}_resources.csv',working_set_guard=True) as resource:
            record(stage,'started')
            if stage=='phase':
                report=phase(record)
            else:
                from roman_lmc_phase_native import validate
                report=validate(record)
            write_json(WORK/f'{stage}_report.json',report)
            record(stage,'succeeded')
        record('resources','succeeded',**resource)
    archive_results(WORK,OUT)


if __name__=='__main__':
    main()
