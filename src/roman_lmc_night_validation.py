"""Fixed-frequency inference, reference-only model validation, and paired injections."""
from collections import Counter

import numpy as np
from scipy.stats import f as fisher_f

from roman_lmc_night_pixels import calibrate
from roman_lmc_microstamps_secondary import centered
from roman_lmc_confirmation_stats import good_flux
from roman_visit_precision import differential
from validate_source import csv_output


def usable_segments(blocks,condition):
    counts=Counter(blocks[condition]); keep=[k for k,n in counts.items() if k>=2 and n>=8]
    return np.flatnonzero(condition&np.isin(blocks,keep))


def period_design(phase,error,blocks):
    harmonics = np.column_stack((np.sin(2*np.pi*phase),np.cos(2*np.pi*phase)))
    matrix = centered(harmonics,blocks,error**-2)/error[:,None]
    basis = np.linalg.qr(matrix,mode='reduced')[0]
    return matrix,basis,len(error)-len(np.unique(blocks))-2


def score_batch(samples,basis,dof):
    explained=np.sum((samples@basis)**2,axis=1)
    total=np.sum(samples**2,axis=1)
    return fisher_f.sf(explained*dof/(2*np.maximum(total-explained,1e-15)),2,dof)


def fit(phase,flux,error,blocks):
    matrix,basis,dof=period_design(phase,error,blocks)
    values=centered(flux,blocks,error**-2)/error
    amp=np.linalg.lstsq(matrix,values,rcond=None)[0]
    return dict(p=float(score_batch(values[None],basis,dof)[0]),amplitude=float(np.linalg.norm(amp)),
                coefficients=amp.tolist(),visits=len(values),segments=np.unique(blocks).tolist()),(values,matrix,basis,dof)


def grouped_sign_p(values,basis,blocks):
    groups=np.unique(blocks)
    contributions=np.array([values[blocks==b]@basis[blocks==b] for b in groups])
    encoded=np.arange(2**len(groups))[:,None]
    signs=1-2*((encoded>>np.arange(len(groups)))&1)
    power=np.sum((signs@contributions)**2,axis=1)
    return float(np.mean(power>=power[0]-1e-12))


def recenter_whitened(signal,error,blocks):
    for block in np.unique(blocks):
        yes=blocks==block
        w=1/error[yes]
        signal[:,yes]-=(signal[:,yes]@w)[:,None]*w[None,:]/(w@w)
    return signal


def rotations(values,blocks,trial_count,rng,indices=None):
    indices = np.arange(len(values)) if indices is None else indices
    result = np.empty((trial_count,len(indices)))
    for block in np.unique(blocks[indices]):
        slots=np.flatnonzero(blocks[indices]==block)
        selected=indices[slots]
        shifts=rng.integers(0,len(slots),size=(trial_count,1))
        rolled=(np.arange(len(slots))[None,:]+shifts)%len(slots)
        result[:,slots]=values[selected[rolled]]
    return result


def check_localization(data,trials):
    blocks,t,period=data['segments'],data['time'],float(data['period_hours'])
    phase=t/period
    tests={}
    for kind in ('native','alternate'):
        flux,error,_=calibrate(data,kind)
        scale=np.nanmedian(flux[:,0])
        results={}
        for j,source in enumerate(data['source_ids']):
            use=usable_segments(blocks,good_flux(flux[:,j],error[:,j]))
            if len(use)<35:
                continue
            y,e,b=flux[use,j]/scale,error[use,j]/scale,blocks[use]
            item,(values,_,basis,dof)=fit(phase[use],y,e,b)
            if j==0:
                rng=np.random.default_rng(7751)
                empirical=recenter_whitened(rotations(values,b,trials,rng),e,b)
                p=score_batch(empirical,basis,dof)
                item['segment_shift_p']=float((1+np.count_nonzero(p<=item['p']))/(trials+1))
                item['whole_segment_sign_p']=grouped_sign_p(values,basis,b)
                deleted=[]
                for group in np.unique(b):
                    keep=b!=group
                    deleted.append(dict(segment=int(group),**fit(phase[use][keep],y[keep],e[keep],b[keep])[0]))
                item['leave_segment_out']=deleted
                item['leave_segment_out_max_p']=max(r['p'] for r in deleted)
            results[str(source)]=item
        tests[kind]=results
    return dict(scale='Median target light in calibrated units for every source',trials=trials,scene_models=tests)


def ml_features(features,degree):
    if degree==1:
        return features
    # Limited interactions express dependence of intrapixel response on background and dither.
    phase,observing=features[:,:4],features[:,4:]
    return np.column_stack((features,observing**2,(phase[:,:,None]*observing[:,None,:]).reshape((len(features),16))))


def predict_ridge(x,y,visit,degree):
    center=x.mean(axis=0); width=np.maximum(x.std(axis=0),1e-8)
    train=ml_features(np.clip((x-center)/width,-4.,4.),degree)
    predict=ml_features(np.clip((visit-center)/width,-4.,4.),degree)
    # Fixed ridge penalty. The target never selects the model or sets the regularization.
    penalty=.15*len(train)*np.eye(train.shape[1]); level=y.mean()
    coefficients=np.linalg.solve(train.T@train+penalty,train.T@(y-level))
    return predict@coefficients+level


def learn_reference_correction(data):
    blocks,raw=data['segments'],data['ref']
    features=data['ref_features']; target=data['features']
    curves=np.full(raw.shape[:2],np.nan)
    for star in range(raw.shape[1]):
        refs=np.array([j for j in range(raw.shape[1]) if j!=star])
        for group in np.unique(blocks):
            use=blocks==group
            f,e,_=differential(raw[use],refs,np.arange(use.sum()),True)
            valid=good_flux(f[:,star],e[:,star]); local=f[:,star].copy()
            if np.count_nonzero(valid)>=8 and (med:=np.median(local[valid]))>0:
                curves[use,star]=local/med-1
    return validate_correction(features,target,curves,blocks,data['reference_ids'],np.arange(curves.shape[1]),
                               'Reference-only ridge with both the evaluated reference and its entire segment excluded')


def validate_correction(features,target,curves,blocks,ids,footprint,description):
    good=np.isfinite(features).all(axis=2)&np.isfinite(curves)
    all_blocks=np.broadcast_to(blocks[:,None],curves.shape)
    footprints=np.broadcast_to(footprint,curves.shape)
    all_stars=np.broadcast_to(np.arange(curves.shape[1]),curves.shape)
    learning={d:np.full_like(curves,np.nan) for d in (1,2)}
    correction={d:np.full(len(target),np.nan) for d in (1,2)}
    for group in np.unique(blocks):
        training=good&(all_blocks!=group)
        visit=(blocks==group)&np.isfinite(target).all(axis=1)
        if np.count_nonzero(training)>=100:
            for degree in correction:
                correction[degree][visit]=predict_ridge(features[training],curves[training],target[visit],degree)
        for star in range(curves.shape[1]):
            fit_rows=training&(footprints!=footprint[star])
            test=good&(all_blocks==group)&(all_stars==star)
            if np.count_nonzero(fit_rows)<100 or not test.any():
                continue
            for degree in learning:
                learning[degree][test]=predict_ridge(features[fit_rows],curves[fit_rows],features[test],degree)
    paired=good&np.isfinite(learning[1])&np.isfinite(learning[2])&(all_blocks>=2)
    per_ref=[]
    for j,key in enumerate(ids):
        select=paired[:,j]
        if select.sum()<30:
            continue
        y=curves[select,j]
        rms=[float(np.sqrt(np.mean((y-pred)**2))) for pred in (np.zeros(len(y)),learning[1][select,j],learning[2][select,j])]
        per_ref.append(dict(id=str(key),visits=int(select.sum()),rms_no_model=rms[0],rms_linear=rms[1],rms_nonlinear=rms[2]))
    median={name:float(np.median([r[name] for r in per_ref])) for name in ('rms_no_model','rms_linear','rms_nonlinear')} if per_ref else {}
    degree=min((1,2),key=lambda d:median.get({1:'rms_linear',2:'rms_nonlinear'}[d],1.))
    selected=degree if len(per_ref)>=5 and median[{1:'rms_linear',2:'rms_nonlinear'}[degree]]<=.95*median['rms_no_model'] else 0
    return dict(selected_degree=selected,median=median,held_out_reference_curves=per_ref,
                training=description),correction


def injection_response(data,correction,ml,trial_count,output):
    flux,error,factor=calibrate(data)
    blocks,phase=data['segments'],data['time']/float(data['period_hours'])
    use=usable_segments(blocks,good_flux(flux[:,0],error[:,0])&np.isfinite(data['response'][:,0,0]))
    b=blocks[use]; f,e=flux[use,0],error[use,0]
    median=np.median(f); e=e/median; f=f/median
    _,basis,dof=period_design(phase[use],e,b)
    models={'without_ml':np.zeros(len(use))}
    for degree,label in ((1,'linear'),(2,'nonlinear')):
        learned=correction[degree][use]
        if np.isfinite(learned).all():
            models[label]=learned
    rng=np.random.default_rng(1717)
    angle=rng.uniform(0,2*np.pi,size=(trial_count,1))
    wave=np.sin(2*np.pi*phase[use]+angle)
    rows=[]; observed={}
    response=data['response'][use,0,:]
    for name,removal in models.items():
        y=f-removal
        observed[name]=fit(phase[use],y,e,b)[0]
        base=centered(y,b,e**-2)/e
        trials=recenter_whitened(rotations(base,b,trial_count,rng=np.random.default_rng(1952)),e,b)
        cutoff=.0125
        for origin,label in enumerate(data['source_ids']):
            for depth in (0.,.005,.01,.0138,.02,.05):
                # Match the injected detector signal to the calibrated target scale in each visit.
                excess=depth*wave*response[:,origin]*f
                centered_signal=centered(excess.T,b,e**-2).T/e
                p=score_batch(trials+centered_signal,basis,dof)
                rows.append(dict(model=name,injection_source=int(label),relative_to='target light',semiamplitude=depth,
                                 recovered=int(np.count_nonzero(p<cutoff)),trials=trial_count,
                                 recovery=float(np.mean(p<cutoff))))
    csv_output(output/'injection_recovery.csv',rows)
    target=int(data['source_ids'][0]); selection={0:'without_ml',1:'linear',2:'nonlinear'}[ml['selected_degree']]
    recovered={r['model']:r['recovery'] for r in rows if r['injection_source']==target and r['semiamplitude']==.0138}
    if selection not in recovered or recovered[selection]<recovered['without_ml']-.05:
        selection='without_ml'
    return dict(observed=observed,retained_model=selection,nominal_p_cutoff=.0125,
                injection_trials_per_cell=trial_count,controls='Circular segment shifts of the same observed visit series',
                recovery_at_1_38pct=recovered,native_response_median=np.median(response,axis=0).tolist(),results=rows)
