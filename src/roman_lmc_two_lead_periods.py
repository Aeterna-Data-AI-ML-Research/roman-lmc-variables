"""Test period aliases, phase prediction, and modeled blends for the two Roman leads."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize, minimize_scalar

from expanded_sample import write_json
from roman_lmc_confirmation import archived
from roman_lmc_followup_scoring import load_flux
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import scaled_mad
from roman_lmc_night_validation import recenter_whitened
from validate_source import csv_output

WORK,OUT,LEADS,FOLLOWUP=map(Path,('/night','/reported','/lead-archive','/followup'))
SOURCES=(212287,184508)
BANDS={'F062':.62,'F087':.87,'F106':1.06,'F129':1.29,'F146':1.46,'F158':1.58,'F184':1.84,'F213':2.13}
BOOT=384


def timestamps(events):
    clock=np.asarray([r['utc'].replace('+00:00','').replace(' ','T') for r in events],dtype='datetime64[us]')
    late=np.array([r['detector']=='WFI09' for r in events])
    return (clock-clock[late].min()).astype('timedelta64[us]').astype(float)/3.6e9,late


def prepare(t, f, err, groups):
    """Scale positive and signed scene components using adjacent error-normalized differences."""
    diff=(np.diff(t)*3600<=300)&(np.diff(groups)==0)
    e=err.copy()
    for group in np.unique(groups):
        in_group=(groups[:-1]==group)&diff
        delta=np.diff(f)[in_group]/np.hypot(err[:-1],err[1:])[in_group]
        scale=float(scaled_mad(delta)) if len(delta)>=15 else 1.
        e[groups==group]*=max(scale,.05)
    return centered(f,groups,e**-2)/e,e


def sincos(t, frequency, harmonics=1):
    phase=2*np.pi*t[:,None]*frequency*np.arange(1,harmonics+1)
    return np.column_stack((np.sin(phase),np.cos(phase)))


def fit(t,y,e,g,f,harmonics=1):
    x=centered(sincos(t,f,harmonics),g,e**-2)/e[:,None]
    coeff=np.linalg.lstsq(x,y,rcond=None)[0]
    prediction=x@coeff
    return coeff,prediction,float(prediction@(2*y-prediction))


def bases(t,e,g,grid,remove=None):
    blocks=[]
    for f in grid:
        x=centered(sincos(t,f),g,e**-2)/e[:,None]
        if remove is not None:
            x-=remove@(remove.T@x)
        blocks.append(np.linalg.qr(x,mode='reduced')[0])
    return np.concatenate(blocks,axis=1)


def aliases(t,y,e,g,grid,q=None,*,count=6):
    if q is None:
        q=bases(t,e,g,grid)
    scores=np.sum((y@q).reshape(-1,2)**2,axis=1)
    remaining=scores.copy()
    picks=[]
    for _ in range(count):
        j=int(np.argmax(remaining))
        if not np.isfinite(remaining[j]):
            break
        lower,upper=grid[max(0,j-1)],grid[min(len(grid)-1,j+1)]
        best=minimize_scalar(lambda f:-fit(t,y,e,g,f)[2],bounds=(lower,upper),method='bounded',
                             options={'xatol':1e-9})
        frequency=float(best.x)
        coeff,_,power=fit(t,y,e,g,frequency)
        picks.append(dict(frequency=frequency,period_hours=1/frequency,power=power,
                          semi_amplitude=float(np.linalg.norm(coeff))))
        remaining[np.abs(grid-frequency)<.65/np.ptp(t)]=-np.inf
    best=picks[0]
    for row in picks:
        delta=row['frequency']-best['frequency']
        row.update(delta_chi2=best['power']-row['power'],
                   window_power=float(abs(np.mean(np.exp(2j*np.pi*t*delta)))**2))
    return picks,q


def rotations(t,g,values,rng,trials=BOOT):
    # 30-minute sign flips retain short-lag structure within each detector episode.
    _,bins=np.unique(np.column_stack((g,np.floor((t-t.min())/.5).astype(int))),axis=0,return_inverse=True)
    factors=1-2*rng.integers(0,2,size=(trials,int(bins.max())+1))
    return values[None,:]*factors[:,bins]


def period_samples(t,y,e,g,grid,q,frequency,seed):
    rng=np.random.default_rng(seed)
    coeff,model,_=fit(t,y,e,g,frequency)
    residual=y-model
    generated=recenter_whitened(rotations(t,g,residual,rng),e,g)+model
    peaks=np.sum((generated@q).reshape(len(generated),len(grid),2)**2,axis=2).argmax(axis=1)
    found=grid[peaks]
    # Locally refine the bootstrap winners without reevaluating the whole grid.
    for j,i in enumerate(peaks):
        lo,hi=grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]
        opt=minimize_scalar(lambda f:-fit(t,generated[j],e,g,f)[2],bounds=(lo,hi),method='bounded',
                            options={'xatol':1e-8})
        found[j]=opt.x
    same=np.abs(found-frequency)<.65/np.ptp(t)
    return found,generated,dict(period_q025_q50_q975=np.quantile(1/found,[.025,.5,.975]).tolist(),
                                principal_lobe_fraction=float(same.mean()),
                                semi_amplitude_pp=float(np.linalg.norm(coeff)*100))


def secondary(t,y,e,g,f,seed):
    primary,fit1,p1=fit(t,y,e,g,f)
    harmonic,fit2,p2=fit(t,y,e,g,f,2)
    use_harmonic=bool(p2-p1>2*np.log(len(t))+6)
    h=2 if use_harmonic else 1
    x=centered(sincos(t,f,h),g,e**-2)/e[:,None]
    q=np.linalg.qr(x,mode='reduced')[0]
    residual=y-(fit2 if use_harmonic else fit1)
    grid=np.arange(.06,3.0001,1/(12*np.ptp(t)))
    grid=grid[np.all(np.abs(grid[:,None]-f*np.arange(1,h+1))>1/np.ptp(t),axis=1)]
    basis=bases(t,e,g,grid,remove=q)
    trial=np.sum((residual@basis).reshape(len(grid),2)**2,axis=1)
    best=int(trial.argmax())
    null=recenter_whitened(rotations(t,g,residual,np.random.default_rng(seed)),e,g)
    null-=null@q@q.T
    draws=np.sum((null@basis).reshape(len(null),len(grid),2)**2,axis=2).max(axis=1)
    p=(1+np.count_nonzero(draws>=trial[best]))/(1+len(draws))
    half=f/2
    h2=fit(t,y,e,g,half,2)
    return dict(primary_harmonic_kept=use_harmonic,primary_harmonic_pp=float(np.linalg.norm(harmonic[[1,3]])*100),
                harmonic_delta_bic=float(p2-p1-2*np.log(len(t))),strongest_residual_period_hours=float(1/grid[best]),
                residual_global_p=float(p),half_frequency_model_delta_bic=float(h2[2]-p1-2*np.log(len(t))))


def timing_transfer(late,early,found,draws,f):
    t,y,e,b=late
    tt,yy,ee,bb=early
    c,_,_=fit(t,y,e,b,f)
    wave=sincos(tt,f)@c
    template=centered(wave,bb,ee**-2)/ee
    scale=float(yy@template/max(template@template,1e-15))
    early_coef,_,early_power=fit(tt,yy,ee,bb,f)
    same_phase=max(scale,0.)**2*float(template@template)

    def phase(c):
        return np.arctan2(c[1],c[0])/(2*np.pi)

    t0=float(np.median(tt))
    delta=(phase(early_coef)-phase(c)+.5)%1-.5
    initial=phase(c)+f*t0
    predictive=[]
    for ff,yy_late in zip(found,draws,strict=True):
        co,_,_=fit(t,yy_late,e,b,ff)
        predictive.append((phase(co)+ff*t0-initial+.5)%1-.5)
    predictive=np.array(predictive)
    # Compare integer-cycle aliases across both blocks with a common phase
    # and positive, detector-dependent sinusoid amplitudes.
    grid=np.arange(f-.7/np.ptp(t),f+.7/np.ptp(t),1/(16*np.ptp(np.r_[t,tt])))
    theta=2*np.pi*np.arange(128)/128.
    directions=np.column_stack((np.cos(theta),np.sin(theta)))
    coherent=[]
    for hz in grid:
        scores=np.zeros(len(directions))
        for times,signal,err,group in (late,early):
            x=centered(sincos(times,hz),group,err**-2)/err[:,None]
            design=x@directions.T
            scores+=np.maximum(signal@design,0.)**2/np.maximum(np.sum(design**2,axis=0),1e-14)
        coherent.append(float(scores.max()))
    coherent=np.array(coherent)
    strongest=coherent.max()
    picks=[]
    for _ in range(6):
        j=int(np.argmax(coherent))
        if not np.isfinite(coherent[j]):
            break
        picks.append(dict(period_hours=float(1/grid[j]),delta_chi2=float(strongest-coherent[j]),
                          cycle_count=float((np.median(t)-t0)*grid[j])))
        coherent[np.abs(grid-grid[j])<.65/np.ptp(np.r_[t,tt])]=-np.inf
    return dict(early_visits=len(tt),late_frequency_cycles_per_hour=f,
                early_amplitude_pp=float(np.linalg.norm(early_coef)*100),
                phase_displacement_cycles=float(delta),prediction_amplitude_scale=scale,
                fixed_late_phase_minus_free_phase_chi2=float(early_power-same_phase),
                extrapolated_phase_q10_q90_cycles=np.quantile(predictive,[.1,.9]).tolist(),
                phase_resultant_length=float(abs(np.mean(np.exp(2j*np.pi*predictive)))),
                compatible_aliases=picks)


def archived_aperture(source,events):
    data=load_flux(archived(FOLLOWUP/'develop_flux.npz'))
    i=np.flatnonzero(data['source']==source)[0]
    k=data['arms'].tolist().index('wcs')
    curves=dict(zip(data['visits'].tolist(),data['rates'][k,:,:,i],strict=True))
    with archived(LEADS/'lead_independent_lightcurves.csv').open() as stream:
        for r in csv.DictReader(stream):
            if int(r['source'])==source:
                if r['visit'] in curves:
                    raise ValueError('The two aperture sets overlap')
                curves[r['visit']]=[float(r['flux']),float(r['error'])]
    return np.asarray([curves.get(r['visit'],[np.nan,np.nan]) for r in events]).T


def dataset(t,rate,groups,select,*,normalization=None):
    f,e=rate
    good=select & np.isfinite(f)&np.isfinite(e)&(e>0)
    scale=float(np.median(f[good])) if normalization is None else normalization
    y,e2=prepare(t[good],f[good]/scale,e[good]/scale,groups[good])
    return (t[good],y,e2,groups[good]),good


def neighbor_audit(source,t,rates,transfer,support,offset,groups,late,layout,f):
    output=[]
    f0=abs(float(np.nanmedian(rates[late,0,0])))
    if f0<=0:
        raise ValueError('Target baseline is not positive')
    target_ds,_=dataset(t,rates[:,:,0].T,groups,late)
    target_coeff,_,_=fit(*target_ds,f)
    target_amp=float(np.linalg.norm(target_coeff))
    for j,s in enumerate(layout):
        if j==0:
            continue
        good=late & np.isfinite(rates[:,0,j]) & np.isfinite(rates[:,1,j])
        item=dict(source=source,component=s['label'],separation_arcsec=s['separation_arcsec'],
                  median_in_frame_psf_fraction=float(np.nanmedian(support[late,j])),
                  alt_response_q95=float(np.nanquantile(abs(transfer[late,j]),.95)),measured_visits=int(good.sum()))
        if good.sum()>=35:
            series,valid=dataset(t,rates[:,:,j].T,groups,late,normalization=f0)
            coeff,_,power=fit(*series,f)
            neighbor=np.linalg.norm(coeff)
            oscillation=sincos(t[valid],f)@coeff
            predicted=oscillation*transfer[valid,j]
            projection=np.linalg.lstsq(centered(sincos(t[valid],f),groups[valid],np.ones(valid.sum())),
                                       centered(predicted,groups[valid],np.ones(valid.sum())),rcond=None)[0]
            item.update(neighbor_semiamplitude_relative_target_pp=float(neighbor*100),
                        projected_blend_fraction=float(np.linalg.norm(projection)/max(target_amp,1e-12)),
                        neighbor_coherent_score=float(np.sqrt(max(power,0.))))
        else:
            item.update(neighbor_semiamplitude_relative_target_pp=None,projected_blend_fraction=None,
                        neighbor_coherent_score=None)
        output.append(item)
    centroid=[]
    for axis in range(2):
        good=late & np.isfinite(offset[:,axis])
        raw=offset[good,axis]
        ds=dataset(t,np.array([offset[:,axis],np.full(len(t),.03)]),groups,good,normalization=1.)[0]
        coeff,_,power=fit(*ds,f)
        centroid.append(dict(semimagnitude_px=float(np.linalg.norm(coeff)),score=float(np.sqrt(max(power,0))),
                             scatter_px=float(scaled_mad(raw))))
    return output,dict(target_semiamplitude_pp=target_amp*100,photocenter=centroid)


def colors(source):
    rows=[r for r in json.loads(archived(LEADS/'lead_q_apertures.json').read_text()) if r['source']==source]
    good=[r for r in rows if r['status']=='measured']
    by_filter={r['filter']:r for r in good}
    selected=('F062','F213') if source==212287 else ('F129','F213')
    a,b=(by_filter[k] for k in selected)
    f=np.array([r['flux_microjy'] for r in good])
    err=np.array([r['error_microjy'] for r in good])
    nu=np.array([1/BANDS[r['filter']] for r in good])
    x=np.log(nu/np.median(nu))
    fit_color=least_squares(lambda c:(np.exp(c[0]+c[1]*x)-f)/err,[np.log(np.median(f)),1.])
    sigma=float(np.sqrt(np.linalg.pinv(fit_color.jac.T@fit_color.jac)[1,1]))
    width=2.5/np.log(10)*np.hypot(a['error_microjy']/a['flux_microjy'],b['error_microjy']/b['flux_microjy'])
    return dict(measured=len(good),upper_limits=sum(r['status']=='nondetection' for r in rows),
                flagged=sum(r['status']=='fit_requires_review' for r in rows),
                color_filters=selected,color_ab=float(a['ab_mag']-b['ab_mag']),color_error=float(width),
                fnu_spectral_index=float(fit_color.x[1]),index_formal_error=sigma,
                continuum_fit_chi2=float(2*fit_color.cost))


def analyze(record):
    results={}
    neighbors=[]
    for source in SOURCES:
        index=json.loads(archived(OUT/f'{source}_scene_index.json').read_text())
        with np.load(archived(OUT/f'{source}_scenes.npz')) as saved:
            rates,transfer,support,offset=(saved[k] for k in ('rates','transfer','support','offset'))
        events=index['events']
        t,late=timestamps(events)
        # Independent zeropoints for the original acquisition and the follow-up exposures.
        groups=np.array([0 if r['origin']=='original' else 1 if r['detector']=='WFI09' else 2 for r in events])
        aperture=archived_aperture(source,events)
        series,mask=dataset(t,aperture,groups,late)
        tt,y,e,g=series
        grid=np.arange(.05,3.0001,1/(14*np.ptp(tt)))
        peaks,q=aliases(*series,grid)
        freq=peaks[0]['frequency']
        found,draws,uncertainty=period_samples(*series,grid,q,freq,source)
        result=dict(late_visits=int(mask.sum()),late_span_hours=float(np.ptp(tt)),aliases=peaks,
                    uncertainty=uncertainty,secondary=secondary(*series,freq,source+1),
                    dataset_q=colors(source))
        if np.count_nonzero(~late):
            early,good=dataset(t,aperture,groups,~late)
            if good.sum()>=20:
                result['cross_detector']=timing_transfer(series,early,found,draws,freq)
        cross={}
        for j,label in enumerate(('wcs_native','locally_centered_native')):
            new,m=dataset(t,rates[:,j,:,0].T,groups,late)
            if m.sum()<30:
                continue
            p,_=aliases(*new,grid,count=3)
            cross[label]=dict(visits=int(m.sum()),peaks=p)
            if np.count_nonzero(~late):
                early_scene,early_mask=dataset(t,rates[:,j,:,0].T,groups,~late)
                if early_mask.sum()>=20:
                    c,_,score=fit(*early_scene,freq)
                    cross[label]['early_wfi08_at_late_frequency']=dict(
                        visits=int(early_mask.sum()),semi_amplitude_pp=float(np.linalg.norm(c)*100),
                        phase_cycles=float(np.arctan2(c[1],c[0])/(2*np.pi)),power=score)
        halves=[]
        for origin in ('original','independent'):
            matches=np.array([r['origin']==origin for r in events])
            signal,m=dataset(t,aperture,groups,late&matches)
            if m.sum()>=30:
                cc,_,power=fit(*signal,freq)
                comparison,_=aliases(*signal,grid,count=1)
                halves.append(dict(subset=origin,visits=int(m.sum()),best_period_hours=comparison[0]['period_hours'],
                                   fixed_frequency_semi_amplitude_pp=float(np.linalg.norm(cc)*100),
                                   fixed_frequency_phase=float(np.arctan2(cc[1],cc[0])/(2*np.pi)),power=power))
        signal_table,blend=neighbor_audit(source,t,rates[:,1],transfer[:,1],support[:,1],offset,
                                          groups,late,index['components'],freq)
        neighbors.extend(signal_table)
        result.update(native_aliases=cross,epochs=halves,blend=blend)
        results[str(source)]=result
        record('alias_and_neighbor_test','succeeded',source=source,late_visits=result['late_visits'],
               best_period=peaks[0]['period_hours'])
    csv_output(WORK/'neighbor_leakage.csv',neighbors)
    write_json(WORK/'two_lead_results.json',results)


def paired_fit(series,frequencies):
    time,flux,error,groups=series
    wave=np.column_stack([sincos(time,f) for f in frequencies])
    design=centered(wave,groups,error**-2)/error[:,None]
    coefficients=np.linalg.lstsq(design,flux,rcond=None)[0]
    residual=flux-design@coefficients
    return coefficients,residual,float(residual@residual)


def fixed_modes(series,frequencies,seed):
    time,flux,error,groups=series
    coefficients,residual,chi_pair=paired_fit(series,frequencies)
    _,single_residual,chi_single=paired_fit(series,frequencies[:1])
    primary,secondary=(centered(sincos(time,f),groups,error**-2)/error[:,None] for f in frequencies)
    q=np.linalg.qr(primary,mode='reduced')[0]
    test=np.linalg.qr(secondary-q@(q.T@secondary),mode='reduced')[0]
    draws=recenter_whitened(rotations(time,groups,single_residual,np.random.default_rng(seed)),error,groups)
    delta=chi_single-chi_pair
    phase=np.arctan2(coefficients[1::2],coefficients[::2])/(2*np.pi)
    return dict(visits=len(time),semi_amplitudes=np.linalg.norm(coefficients.reshape(2,2),axis=1).tolist(),
                phase_cycles=phase.tolist(),second_delta_chi2=delta,
                fixed_frequency_p=float((1+np.count_nonzero(np.sum((draws@test)**2,axis=1)>=delta))/(1+len(draws))),
                reduced_chi2=float(residual@residual/(len(time)-len(np.unique(groups))-4)))


def neighbor_modes(t,groups,late,rates,response,components,frequencies):
    normalization=float(np.nanmedian(rates[late,0,0]))
    target,_=dataset(t,rates[:,:,0].T,groups,late)
    target_coefficients,_,_=paired_fit(target,frequencies)
    amplitudes=np.linalg.norm(target_coefficients.reshape(2,2),axis=1)
    output=[]
    for j,component in enumerate(components[1:],1):
        series,good=dataset(t,rates[:,:,j].T,groups,late,normalization=normalization)
        row=dict(component=component['label'],visits=len(series[0]))
        if len(series[0])>=35:
            coefficients,_,_=paired_fit(series,frequencies)
            wave=np.column_stack([sincos(t[good],f) for f in frequencies])
            predicted=(wave@coefficients)*response[good,j]
            weights=series[2]**-2
            design=centered(wave,groups[good],weights)/series[2][:,None]
            spill=np.linalg.lstsq(design,centered(predicted,groups[good],weights)/series[2],rcond=None)[0]
            row.update(semi_amplitude_relative_target_pp=(100*np.linalg.norm(coefficients.reshape(2,2),axis=1)).tolist(),
                       projected_fractions=(np.linalg.norm(spill.reshape(2,2),axis=1)/amplitudes).tolist())
        output.append(row)
    return output


def diagnose_modes(record):
    previous=json.loads(archived(OUT/'two_lead_results.json').read_text())
    results={}
    for source in SOURCES:
        primary=previous[str(source)]['aliases'][0]['frequency']
        second=1/previous[str(source)]['secondary']['strongest_residual_period_hours']
        index=json.loads(archived(OUT/f'{source}_scene_index.json').read_text())
        events=index['events']
        t,late=timestamps(events)
        original=np.array([r['origin']=='original' for r in events])
        groups=np.where(original,0,np.where(late,1,2))
        aperture=archived_aperture(source,events)
        base,_=dataset(t,aperture,groups,late)
        span=np.ptp(base[0])
        bounds=[(f-.30/span,f+.30/span) for f in (primary,second)]
        opt=minimize(lambda f:paired_fit(base,f)[2],[primary,second],bounds=bounds,method='L-BFGS-B')
        frequencies=opt.x
        midpoint=(base[0].min()+base[0].max())/2
        splits={'combined':late,'original':late&original,'additional':late&~original,
                'first_time_half':late&(t<midpoint),'second_time_half':late&(t>=midpoint)}
        with np.load(archived(OUT/f'{source}_scenes.npz')) as saved:
            rates,offset,transfer=(saved[k] for k in ('rates','offset','transfer'))
        curves={'aperture':aperture,'wcs_native':rates[:,0,:,0].T,'recentered_native':rates[:,1,:,0].T}
        tests={}
        for label,curve in curves.items():
            tests[label]={}
            for i,(subset,selection) in enumerate(splits.items()):
                series,_=dataset(t,curve,groups,selection)
                tests[label][subset]=fixed_modes(series,frequencies,source+i)
        astrometry={}
        for axis,label in enumerate(('dx','dy')):
            curve=np.array([offset[:,axis],np.full(len(t),.03)])
            series,_=dataset(t,curve,groups,late,normalization=1.)
            astrometry[label]=fixed_modes(series,frequencies,source+axis+8)
            coeff,_,power=fit(*series,60/23.42)
            astrometry[label]['at_23_42_min']=dict(semi_amplitude_px=float(np.linalg.norm(coeff)),power=power)
        neighbors=neighbor_modes(t,groups,late,rates[:,1],transfer[:,1],index['components'],frequencies)
        results[str(source)]=dict(periods_hours=(1/frequencies).tolist(),tests=tests,
                                  centroid_pixels=astrometry,neighbor_modes=neighbors)
        record('mode_and_pointing_check','succeeded',source=source,periods_hours=(1/frequencies).tolist())
    write_json(WORK/'mode_diagnostics.json',results)
