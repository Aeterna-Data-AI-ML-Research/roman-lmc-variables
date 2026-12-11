"""Cross-validate red-noise likelihoods on dense unmodified Roman controls."""
from collections import Counter

import numpy as np
from scipy.linalg import solve_triangular

from roman_lmc_confirmation_stats import good_flux
from roman_lmc_night_pixels import calibrate
from roman_lmc_night_validation import grouped_sign_p,score_batch,usable_segments
from validate_source import csv_output

GRID=((0.,0.),*((rho,tau) for rho in (.35,.65,.85) for tau in (6.,15.,40.)))
CUTOFF=.0125


def projected_data(time,period,blocks,flux,error,model):
    rho,tau=model
    waveform=np.column_stack((np.sin(2*np.pi*time/period),np.cos(2*np.pi*time/period)))
    signal=np.zeros(len(time)); design=np.zeros((len(time),2))
    logdet=0.
    for group in np.unique(blocks):
        use=blocks==group
        t,e=time[use],error[use]
        if rho:
            dist=60*np.abs(t-t[:,None])
            cov=np.outer(e,e)*rho*np.exp(-dist/tau)+np.diag(e**2*(1-rho))
            L=np.linalg.cholesky(cov)
            values=solve_triangular(L,np.column_stack((np.ones(len(t)),flux[use],waveform[use])),lower=True)
            logdet+=2*np.log(np.diag(L)).sum()
        else:
            values=np.column_stack((np.ones(len(t)),flux[use],waveform[use]))/e[:,None]
            logdet+=2*np.log(e).sum()
        constant=values[:,0]
        norm=constant@constant
        logdet+=np.log(norm)
        projected=values[:,1:]-constant[:,None]*(constant@values[:,1:])[None,:]/norm
        signal[use],design[use]=projected[:,0],projected[:,1:]
    dof=len(time)-len(np.unique(blocks))
    chi=float(signal@signal)
    reml=(dof*np.log(max(chi/dof,1e-12))+logdet)/dof
    basis=np.linalg.qr(design,mode='reduced')[0]
    return signal,design,basis,dof-2,float(reml)


def result(projected,blocks):
    signal,design,basis,dof,_=projected
    fit=np.linalg.lstsq(design,signal,rcond=None)[0]
    return dict(p=float(score_batch(signal[None,:],basis,dof)[0]),phase_sign_p=grouped_sign_p(signal,basis,blocks),
                amplitude=float(np.linalg.norm(fit)),visits=len(signal),segments=len(np.unique(blocks)))


def recover(projected,rng,truth,depth,phases):
    signal,design,basis,dof,_=projected
    offsets=rng.uniform(0,2*np.pi,size=phases)
    beta=np.column_stack((np.cos(offsets),np.sin(offsets)))
    injected=signal[None,:]+depth*truth*(beta@design.T)
    return float(np.mean(score_batch(injected,basis,dof)<CUTOFF))


def choose(scores,indices):
    # Use an equal contribution per control star and compare shape to white noise.
    relative=scores[indices]-scores[indices,0,None]
    return int(np.argmin(np.median(relative,axis=0)))


def run(output,controls_data,controls,target,record):
    period=float(target['period_hours'])
    blocks=controls_data['segments']; time=controls_data['time']
    flux,error=controls_data['series'][0]
    series={}; holdout=[]; score=[]
    for i,c in enumerate(controls):
        f,e=flux[:,i],error[:,i]
        use=usable_segments(blocks,good_flux(f,e))
        if len(use)<100 or np.median(f[use])<=0:
            continue
        level=float(np.median(f[use]))
        t,b,y,s=time[use],blocks[use],f[use]/level,e[use]/level
        inputs=(t,period,b,y,s)
        values=[projected_data(*inputs,h) for h in GRID]
        series[i]=(b,values)
        holdout.append(i)
        score.append([v[-1] for v in values])
    if len(holdout)<8 or len({controls[i]['anchor'] for i in holdout})<4:
        return dict(status='insufficient_dense_control_coverage',controls=len(holdout))
    score=np.asarray(score)
    footprints=np.array([controls[i]['anchor'] for i in holdout])
    rows=[]; choices=Counter()
    for index,i in enumerate(holdout):
        c=controls[i]; b,values=series[i]
        selected=choose(score,np.flatnonzero(footprints!=c['anchor']))
        choices[selected]+=1
        white,trained=result(values[0],b),result(values[selected],b)
        r=dict(patch=c['patch'],source=c['source'],anchor=c['anchor'],visits=len(b),baseline_p=white['p'],trained_p=trained['p'],
               baseline_sign_p=white['phase_sign_p'],trained_sign_p=trained['phase_sign_p'],rho=GRID[selected][0],tau_minutes=GRID[selected][1],
               delta_reml_per_visit=float(score[index,selected]-score[index,0]))
        for label,idx,fit in [('white',0,white),('trained',selected,trained)]:
            for depth in (.01,.0138,.02):
                key=f'{label}_recovery_{depth}'
                r[key]=recover(values[idx],np.random.default_rng(7751),1.,depth,256) if fit['p']>=CUTOFF else None
        rows.append(r)
    csv_output(output/'correlated_noise_controls.csv',rows)
    selected=choose(score,np.arange(len(holdout)))
    flux,error,_=calibrate(target)
    f,e=flux[:,0],error[:,0]
    target_blocks=target['segments']
    use=usable_segments(target_blocks,good_flux(f,e))
    norm=np.median(f[use]); b=target_blocks[use]
    measurements=(target['time'][use],period,b,f[use]/norm,e[use]/norm)
    comparisons={name:result(projected_data(*measurements,h),b) for name,h in
                 [('white',GRID[0]),('learned',GRID[selected])]}
    summary={}
    for name in ('baseline_p','trained_p','baseline_sign_p','trained_sign_p'):
        summary[name]=sum(r[name]<CUTOFF for r in rows)
    for name in ('white','trained'):
        for depth in (.01,.0138,.02):
            key=f'{name}_recovery_{depth}'
            rates=[r[key] for r in rows if r[key] is not None]
            summary[key]=dict(stars=len(rates),mean_recovered=float(np.mean(rates)) if rates else None)
    return dict(status='succeeded',controls=len(rows),footprints=len(set(footprints)),
                chosen_for_target=dict(rho=GRID[selected][0],tau_minutes=GRID[selected][1]),
                control_training_choices=[dict(rho=GRID[i][0],tau_minutes=GRID[i][1],count=n) for i,n in choices.items()],
                target=comparisons,controls_summary=summary,nominal_cutoff=CUTOFF,
                median_heldout_delta_reml=float(np.median([r['delta_reml_per_visit'] for r in rows])),
                train_split='One entire stamp excluded per evaluation. The candidate is excluded from covariance selection.',
                injection_trials_per_control=256,injection_scope='Light-curve sinusoid at the fixed period. Previously alerted controls excluded.')
