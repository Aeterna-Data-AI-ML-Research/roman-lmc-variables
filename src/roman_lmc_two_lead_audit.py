"""Retrospective split validation and field controls for the two WFI09 variables."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from expanded_sample import write_json
from roman_lmc_confirmation import archived
from roman_lmc_followup_scoring import load_flux
from roman_lmc_microstamps_secondary import centered
from roman_lmc_two_lead_periods import (
    FOLLOWUP, LEADS, OUT, WORK, aliases, archived_aperture, bases, dataset, fit, paired_fit, sincos, timestamps,
)
from validate_source import csv_output

BASELINE = Path('/two-lead-baseline')
CONTROL_PERIODS = {'212287_primary': 10.067, '184508_primary': 2.641,
                   '184508_secondary': 2.310, 'pointing': 23.42/60}
SEED = 184508


def source_events(source):
    index = json.loads(archived(BASELINE/f'{source}_scene_index.json').read_text())
    events = index['events']
    time,late = timestamps(events)
    original = np.array([row['origin']=='original' for row in events])
    if np.count_nonzero(original)!=438 or np.count_nonzero(late & ~original)!=141:
        raise ValueError('Unexpected WFI09 visit counts')
    if len({row['visit'] for row in events})!=len(events):
        raise ValueError('Duplicate Roman visit')
    groups = np.where(original,0,np.where(late,1,2))
    return events,time,late,original,groups


def original_aperture(source,events):
    archive = load_flux(archived(FOLLOWUP/'develop_flux.npz'))
    star = np.flatnonzero(archive['source']==source)[0]
    arm = archive['arms'].tolist().index('wcs')
    original_flux = dict(zip(archive['visits'],archive['rates'][arm,:,:,star],strict=True))
    return np.asarray([original_flux.get(row['visit'],[np.nan,np.nan]) for row in events]).T


def discover(series):
    time,flux,error,groups = series
    span = np.ptp(time)
    step = 1/(12*span)
    minimum_spacing = .5/span
    grid = np.arange(.05,3.00001,step)
    single,_ = aliases(*series,grid,count=8)
    single_frequency = single[0]['frequency']
    _,_,single_chi2 = paired_fit(series,[single_frequency])
    candidates = []
    for peak in single:
        frequency = peak['frequency']
        primary = centered(sincos(time,frequency),groups,error**-2)/error[:,None]
        basis = np.linalg.qr(primary,mode='reduced')[0]
        allowed = grid[np.abs(grid-frequency)>=minimum_spacing]
        bank = bases(time,error,groups,allowed,remove=basis)
        residual = flux-basis@(basis.T@flux)
        scores = np.sum((residual@bank).reshape(-1,2)**2,axis=1)
        second = allowed[np.argmax(scores)]
        initial = np.sort([frequency,second])
        bounds = [(max(.05,f-.75/span),min(3.,f+.75/span)) for f in initial]
        fit_pair = minimize(lambda f: paired_fit(series,f)[2],initial,bounds=bounds,method='SLSQP',
                            constraints=({'type':'ineq','fun':lambda f: f[1]-f[0]-minimum_spacing},),
                            options={'ftol':1e-9})
        frequencies = fit_pair.x if fit_pair.success else initial
        coefficients,_,loss = paired_fit(series,frequencies)
        candidates.append((loss,frequencies,coefficients.reshape(2,2)))
    chi_pair,frequencies,coefficients = min(candidates,key=lambda value:value[0])
    order = np.argsort(abs(frequencies-single_frequency))
    coefficients = coefficients[order]
    frequencies = frequencies[order]
    phase = np.arctan2(coefficients[:,1],coefficients[:,0])/(2*np.pi)
    return dict(visits=len(time),span_hours=float(span),periods_hours=(1/frequencies).tolist(),
                coefficients=coefficients.tolist(),phase_cycles=phase.tolist(),
                delta_chi2=single_chi2-chi_pair,minimum_spacing_cycles_per_hour=float(minimum_spacing),
                single_period_hours=1/single_frequency)


def freeze(record):
    events,time,late,original,groups = source_events(SEED)
    aperture = original_aperture(SEED,events)
    midpoint = float((time[original].min()+time[original].max())/2)
    result = {'time_zero_utc':events[np.flatnonzero(late)[0]]['utc'],'midpoint_hours':midpoint,
              'frequency_limits_cycles_per_hour':[.05,3.], 'peak_seeds':8,
              'phase_test_block_hours':[.5,1.,2.], 'null_draw_limit':16384}
    for label,selection in (('original_to_additional',original),('first_to_second_half',original&(time<midpoint))):
        train,good = dataset(time,aperture,groups,selection)
        result[label] = discover(train)
        result[label]['training_visits'] = [row['visit'] for row,yes in zip(events,good,strict=True) if yes]
        record('audit_discovery_frozen','succeeded',split=label,visits=len(train[0]),
               periods_hours=result[label]['periods_hours'])
    write_json(WORK/'phase_transfer_freeze.json',result)


def sign_tail(time, contributions, duration, *, seed):
    _,index = np.unique(np.floor(time/duration).astype(int),return_inverse=True)
    block_sums = np.bincount(index,weights=contributions)
    count = len(block_sums)
    observed = float(block_sums.sum())
    if count<=14:
        assignments = np.arange(2**count,dtype=np.uint32)[:,None]
        signs = 1-2*((assignments>>np.arange(count,dtype=np.uint32))&1).astype(int)
        exact = True
    else:
        signs = 1-2*np.random.default_rng(seed).integers(0,2,size=(16384,count))
        exact = False
    exceed = np.count_nonzero(signs@block_sums >= observed-1e-10)
    p_value = exceed/len(signs) if exact else (1+exceed)/(1+len(signs))
    return dict(block_hours=duration,blocks=count,p_one_sided=float(p_value),exact=exact,draws=len(signs))


def phase_transfer(series,lock):
    time,flux,error,groups = series
    first,second = 1/np.asarray(lock['periods_hours'])
    primary = centered(sincos(time,first),groups,error**-2)/error[:,None]
    q = np.linalg.qr(primary,mode='reduced')[0]
    residual = flux-q@(q.T@flux)
    expected = np.asarray(lock['coefficients'][1])
    expected /= np.linalg.norm(expected)
    design = centered(sincos(time,second),groups,error**-2)/error[:,None]
    design -= q@(q.T@design)
    template = design@expected
    norm = float(np.linalg.norm(template))
    weights = template/norm
    contributions = weights*residual
    signed_z = float(contributions.sum())
    diagnostic_coefficients = np.linalg.lstsq(design,residual,rcond=None)[0]
    recovered_phase = np.arctan2(diagnostic_coefficients[1],diagnostic_coefficients[0])/(2*np.pi)
    phase_difference = float((recovered_phase-lock['phase_cycles'][1]+.5)%1-.5)
    return dict(visits=len(time), span_hours=float(np.ptp(time)),signed_semi_amplitude_percent=100*signed_z/norm,
                delta_chi2=max(0.,signed_z)**2,phase_offset_cycles_diagnostic=phase_difference,
                null=[sign_tail(time,contributions,duration,seed=SEED) for duration in (.5,1.,2.)])


def test_transfer(record):
    path = archived(OUT/'phase_transfer_freeze.json')
    lock = json.loads(path.read_text())
    events,time,late,original,groups = source_events(SEED)
    aperture = archived_aperture(SEED,events)
    with np.load(archived(BASELINE/f'{SEED}_scenes.npz')) as data:
        native = data['rates'][:,1,:,0].T
    tests = {}
    for name,selection in (('original_to_additional',late&~original),
                           ('first_to_second_half',original&(time>=lock['midpoint_hours']))):
        tested_ids = {r['visit'] for r,yes in zip(events,selection,strict=True) if yes}
        if tested_ids & set(lock[name]['training_visits']):
            raise ValueError('Discovery and evaluation visits overlap')
        tests[name] = {}
        for arm,curve in (('aperture',aperture),('recentered_native',native)):
            series,_ = dataset(time,curve,groups,selection)
            tests[name][arm] = phase_transfer(series,lock[name])
        record('audit_phase_transfer','succeeded',split=name,**tests[name]['aperture'])
    write_json(WORK/'phase_transfer_results.json',tests)


def control_curve(series,frequency,block_count):
    time,flux,error,groups = series
    design = centered(sincos(time,frequency),groups,error**-2)/error[:,None]
    inverse = np.linalg.pinv(design)
    coefficients = inverse@flux
    score = np.linalg.norm(design@coefficients)
    bins = np.floor(time/.5).astype(int)
    contributions = np.column_stack([
        np.bincount(bins,weights=row*flux,minlength=block_count) for row in inverse
    ])
    return coefficients,float(score),contributions


def field_summary(coefficients,scores,draws,target):
    vectors = coefficients[:,0]+1j*coefficients[:,1]
    simulated = draws[:,:,0]+1j*draws[:,:,1]
    amplitudes = abs(vectors)
    target_amp,target_score = target
    unit = vectors/np.maximum(amplitudes,1e-15)
    simulated_unit = simulated/np.maximum(abs(simulated),1e-15)
    observed = np.array([abs(np.mean(vectors)),abs(np.mean(unit)),abs(np.mean(unit**2))])
    null = np.column_stack([abs(simulated.mean(axis=1)),abs(simulated_unit.mean(axis=1)),
                            abs((simulated_unit**2).mean(axis=1))])
    p = (1+np.count_nonzero(null>=observed,axis=0))/(1+len(null))
    return dict(stars=len(scores),median_amplitude_percent=float(100*np.median(amplitudes)),
                p95_amplitude_percent=float(100*np.quantile(amplitudes,.95)),
                median_noise_scaled_score=float(np.median(scores)),
                target_amplitude_percent=float(100*target_amp),target_noise_scaled_score=target_score,
                score_at_least_target=int(np.count_nonzero(scores>=target_score)),
                amplitude_at_least_target=int(np.count_nonzero(amplitudes>=target_amp)),
                mean_coherent_amplitude_percent=float(100*observed[0]),phase_resultant=float(observed[1]),
                twofold_phase_resultant=float(observed[2]),
                block_p_mean_coherent=float(p[0]),block_p_phase_resultant=float(p[1]),
                block_p_twofold_phase_resultant=float(p[2]))


def field_controls(record):
    events,time,_,original,groups = source_events(SEED)
    visit_times = {r['visit']:t for r,t,yes in zip(events,time,original,strict=True) if yes}
    event_index = {r['visit']:j for j,r in enumerate(events)}
    stars = json.loads(archived(Path('/original/holdout_freeze.json')).read_text())['stars']
    patches = {r['source']:r['patch'] for r in stars}
    coordinates = {r['source']:np.array(r['xy']) for r in stars}
    curves = {}
    for arm in ('develop','holdout'):
        cache = load_flux(archived(FOLLOWUP/f'{arm}_flux.npz'))
        visits = cache['visits'].tolist()
        if len(visits)!=438 or set(visits)!=set(visit_times):
            raise ValueError('The comparison-star visit set changed')
        order = np.asarray([event_index[v] for v in visits])
        aper = cache['arms'].tolist().index('wcs')
        for i,source in enumerate(cache['source'].tolist()):
            if source in curves:
                raise ValueError('The cached comparison cohorts overlap')
            rates = np.full((2,len(events)),np.nan)
            rates[:,order] = cache['rates'][aper,:,:,i].T
            curves[source],_ = dataset(time,rates,groups,original)
    target_ids = (184508,212287)
    control_ids = [source for source in curves if source not in target_ids]
    if len(control_ids)!=374 or not all(source in curves for source in target_ids):
        raise ValueError('Expected both targets and 374 comparison stars')
    if min(len(series[0]) for series in curves.values())<30:
        raise ValueError('Fewer than 30 usable samples in a comparison light curve')
    with archived(FOLLOWUP/'alert_audit.csv').open() as stream:
        known = {int(row['source']):row['known_catalog_id'] for row in csv.DictReader(stream)
                 if row['known_catalog_id']}
    uncataloged = np.array([source not in known for source in control_ids])
    block_count = int(time[original].max()/.5)+1
    signs = 1-2*np.random.default_rng(SEED+1).integers(0,2,size=(4096,block_count))
    tables = []
    summary = {}
    for label,period in CONTROL_PERIODS.items():
        frequency = 1/period
        target_id = 212287 if label in ('212287_primary','pointing') else 184508
        coefficients,scores,contrib = zip(*(control_curve(curves[s],frequency,block_count) for s in control_ids),strict=True)
        coefficients,scores,contrib = map(np.asarray,(coefficients,scores,contrib))
        two,score,_ = control_curve(curves[target_id],frequency,block_count)
        target = float(np.linalg.norm(two)),score
        draws = np.einsum('rb,sbj->rsj',signs,contrib,optimize=True)
        here = np.array([patches[s]==patches[target_id] for s in control_ids])
        distances = np.array([np.linalg.norm(coordinates[s]-coordinates[target_id]) for s in control_ids])
        nearest = np.argsort(np.where(here,distances,np.inf))[:min(20,int(here.sum()))]
        result = dict(period_hours=period,target_source=target_id,target_phase_cycles=float(np.arctan2(two[1],two[0])/(2*np.pi)))
        subsets = (('wfi09',slice(None)),('target_patch',here),('nearest_same_patch',nearest),
                   ('wfi09_excluding_known',uncataloged),('target_patch_excluding_known',here&uncataloged))
        for name,selection in subsets:
            result[name] = field_summary(coefficients[selection],scores[selection],draws[:,selection],target)
        result['target_patch_name'] = patches[target_id]
        result['score_at_least_target_source_ids'] = [s for s,z in zip(control_ids,scores,strict=True) if z>=score]
        summary[label] = result
        tables.extend(dict(source=s,patch=patches[s],period=label,visits=len(curves[s][0]),
                           amplitude_percent=float(100*np.linalg.norm(c)),noise_scaled_score=float(z),
                           phase_cycles=float(np.arctan2(c[1],c[0])/(2*np.pi)),known_variable_id=known.get(s))
                      for s,c,z in zip(control_ids,coefficients,scores,strict=True))
    record('audit_field_controls','succeeded',stars=len(control_ids),known_variables=known,periods_hours=CONTROL_PERIODS)
    csv_output(WORK/'field_control_periods.csv',tables)
    write_json(WORK/'field_control_summary.json',summary)


def pointing_trace(record):
    analysis = Path('/evidence/offline-refinement')
    findings = {}
    for patch in ('wfi09-development','wfi09-fresh','wfi09-holdout'):
        with archived(analysis/f'{patch}_pointing_trace.csv').open() as stream:
            rows = [r for r in csv.DictReader(stream) if r['valid']=='True']
        time = np.array([float(r['time_hours']) for r in rows])
        groups = np.zeros(len(time),dtype=int)
        axes = {}
        for axis in ('dx','dy'):
            rates = np.array([[float(r[axis]) for r in rows],np.ones(len(rows))])
            series,_ = dataset(time,rates,groups,np.ones(len(time),dtype=bool),normalization=1.)
            _,flux,_,_ = series
            axes[axis] = {}
            for label,period in CONTROL_PERIODS.items():
                coefficients,_,power = fit(*series,1/period)
                axes[axis][label] = dict(amplitude_px=float(np.linalg.norm(coefficients)),
                                        fraction_variance=float(power/(flux@flux)))
        findings[patch] = dict(visits=len(time),span_hours=float(np.ptp(time)),axes=axes)
    write_json(WORK/'pointing_control.json',findings)
    record('audit_pointing_positive_control','succeeded',patches=len(findings))


def luminosity(record):
    catalog = json.loads(archived(LEADS/'lead_catalogs.json').read_text())
    magnitudes = json.loads(archived(LEADS/'lead_q_apertures.json').read_text())
    distance_modulus = 18.477  # Pietrzynski et al. (2019), doi:10.1038/s41586-019-0999-4
    result = {}
    for source in (184508,212287):
        gaia = min(catalog['gaia_dr3']['result'][str(source)],key=lambda row:row['separation_arcsec'])
        vmc = min(catalog[f'vizier_{source}']['result']['vista_vmc'],key=lambda row:row['separation_arcsec'])
        q = {row['filter']:dict(ab_mag=row['ab_mag'],
                               ab_error=2.5/np.log(10)*row['error_microjy']/row['flux_microjy'])
             for row in magnitudes if row['source']==source and row['status']=='measured'}
        result[str(source)] = dict(gaia=gaia,vmc=vmc,roman=q,
                                   absolute_G_before_extinction_at_lmc=float(gaia['phot_g_mean_mag'])-distance_modulus)
    # Galactic empirical relations as a comparison at the LMC distance. Jayasinghe et al. (2020), Tables 1–2.
    fundamental = {'G':(-3.047,1.532,.210),'J':(-3.330,.997,.188),'Ks':(-3.397,.868,.183)}
    overtone = {'G':(-1.969,.659,.263),'J':(-2.045,.170,.223),'Ks':(-2.439,.021,.209)}
    target = result['184508']
    # Approximate proxies in Vega magnitudes. Roman offsets from Lancaster et al. (2022), Table 1.
    observed = {'G':float(target['gaia']['phot_g_mean_mag']),
                'J':target['roman']['F129']['ab_mag']-.950,'Ks':target['roman']['F213']['ab_mag']-1.819}
    relative_extinction = {'G':.85926,'J':.29434,'Ks':.11838}
    target['plr_checks'] = []
    for period in (CONTROL_PERIODS['184508_primary'],CONTROL_PERIODS['184508_secondary']):
        log_period = np.log10(period/2.4)  # P / (0.1 days)
        for label,relation in (('fundamental',fundamental),('population_overtone',overtone)):
            bands = {band:dict(expected_at_lmc_unextincted=float(distance_modulus+slope*log_period+offset),
                              reference_scatter=dispersion,observed=observed[band])
                     for band,(slope,offset,dispersion) in relation.items()}
            for band,row in bands.items():
                row['observed_minus_predicted'] = {
                    f'A_V={a_v:.1f}':row['observed']-row['expected_at_lmc_unextincted']-relative_extinction[band]*a_v
                    for a_v in (0.,.5,1.)
                }
            target['plr_checks'].append(dict(period_hours=period,relation=label,bands=bands))
    result['assumed_lmc_distance_modulus']=distance_modulus
    write_json(WORK/'catalog_luminosity.json',result)
    record('audit_catalog_luminosity','succeeded',sources=2)


def evaluate(record):
    test_transfer(record)
    field_controls(record)
    pointing_trace(record)
    luminosity(record)
