"""Audit blind misses and compare physical transit vetoes on disjoint Roman stars."""
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_discovery_search import catalog_matches
from roman_lmc_followup_pixels import ORIGINAL, WORK, csv_rows, extract
from roman_lmc_microstamps_secondary import centered
from roman_lmc_night_errors import error_arms, neighbor_pairs, scaled_mad
from roman_lmc_night_transits import (
    DURATIONS, PERIODS, PHASES, TRIALS, coverage, fractions, peak, prepare, randomized_parameters,
)
from validate_source import csv_output

DEPTH = .01
VETO = dict(max_depth=.05, secondary_sigma=4., secondary_fraction=.30, odd_even_sigma=4.,
            odd_even_fraction=.30, harmonic_chi2=9., single_visit_fraction=.60)
SOURCE_FILES = ('roman_lmc_followup.py','roman_lmc_followup_pixels.py','roman_lmc_followup_scoring.py',
                'roman_lmc_night_transits.py','roman_lmc_night_errors.py','roman_lmc_offline_colors.py',
                'roman_visit_precision.py')


def templates(t):
    grids = np.meshgrid(PERIODS,DURATIONS,np.arange(PHASES)/PHASES,indexing='ij')
    period,duration,phase = [x.ravel() for x in grids]
    epoch = period*phase
    box = fractions(t[:,None],period,epoch,duration)
    labels = np.floor((t[:,None]-epoch)/period+.5).astype(np.int16)
    use = coverage(box,labels)
    return box[:,use],period[use],duration[use],epoch[use]


def vet(signal,time,segments,err,bank,basis,indices,rescale):
    """Test the same winner for an alternate eclipse, periodic shape, or single-visit leverage."""
    box,period,duration,epoch = bank
    use = np.asarray(indices,dtype=int)
    y = np.atleast_2d(signal)
    w = err**-2
    p,d,when = period[use],duration[use],epoch[use]
    c = box[:,use]
    original = centered(c,segments,w)/err[:,None]
    direction = basis[:,use]
    score = -np.einsum('ij,ji->i',y,direction)*rescale
    depth = score/np.maximum(np.linalg.norm(original,axis=0)*rescale,1e-12)

    def contrast(secondary):
        model = centered(secondary,segments,w)/err[:,None]
        model -= direction*np.sum(model*direction,axis=0)
        norm = np.linalg.norm(model,axis=0)
        amplitude = -np.einsum('ij,ji->i',y,model)/np.maximum(norm**2,1e-12)
        return amplitude,amplitude*norm*rescale

    twin = fractions(time[:,None],p,when+p/2,d)
    amplitude,secondary = contrast(twin)
    cycle = np.floor((time[:,None]-when)/p+.5).astype(np.int16)
    odd_even,contrast_score = contrast(c*np.where(cycle%2==0,1.,-1.))
    harm = {}
    for ratio in (1.,2.,.5):
        for val in np.unique(p*ratio):
            phi = 2*np.pi*time/val
            model = centered(np.column_stack((np.sin(phi),np.cos(phi))),segments,w)/err[:,None]
            harm[float(val)] = np.linalg.qr(model,mode='reduced')[0]
    gain = np.zeros(len(p))
    for j,val in enumerate(p):
        sinusoid = max(np.sum((y[j]@harm[float(val*ratio)])**2) for ratio in (1.,2.,.5))
        gain[j] = sinusoid*np.broadcast_to(rescale,score.shape)[j]**2-score[j]**2
    positive = np.maximum(0.,-y*c.T/err)
    leverage = positive.max(axis=1)/np.maximum(positive.sum(axis=1),1e-12)

    flags = np.column_stack((
        depth>VETO['max_depth'],
        (secondary>VETO['secondary_sigma']) & (amplitude>VETO['secondary_fraction']*depth),
        (abs(contrast_score)>VETO['odd_even_sigma']) & (2*abs(odd_even)>VETO['odd_even_fraction']*depth),
        gain>VETO['harmonic_chi2'],
        leverage>VETO['single_visit_fraction'],
    ))
    reasons = ('deep','secondary','odd_even','harmonic','single_visit')
    return flags, [dict(depth=float(depth[j]),secondary_depth=float(amplitude[j]),
                        secondary_z=float(secondary[j]),odd_even_z=float(contrast_score[j]),
                        harmonic_delta_chi2=float(gain[j]),visit_leverage=float(leverage[j]),
                        period=float(p[j]),duration_minutes=float(d[j]*60),epoch=float(when[j]),
                        reasons='|'.join(name for name,flag in zip(reasons,flags[j],strict=True) if flag))
                   for j in range(len(p))]


def score(time,segments,flux,err,source,thresholds):
    bank = templates(time)
    component,periods,_,_ = bank
    cube,truth = randomized_parameters(time,source)
    if not len(truth) or not component.shape[1]:
        return None
    studentized,rescale = error_arms(time,segments,np.array([flux,err]),(1.,0.),cube)[2]
    prepared = prepare(segments,flux,studentized,component)
    if prepared is None:
        return None
    signal,error,basis = prepared
    cutoff,oracle_cutoff = thresholds
    raw,match0 = peak(signal[None],basis)
    flags,base = vet(signal,time,segments,error,bank,basis,match0,1.)
    baseline = raw[0]>=cutoff
    baseline_vetted = bool(baseline and not flags.any())

    changed = centered(cube,segments,error**-2).T/error
    norm = np.linalg.norm(changed,axis=1)
    reference = -(changed@signal)/np.maximum(norm,1e-12)
    weight = rescale(DEPTH)
    injected = signal[None,:]-DEPTH*changed
    strength,match = peak(injected,basis)
    above = strength*weight>=cutoff
    agree = abs(periods[match]-truth)<=.126
    predicted,intended = component[:,match]>=.5,cube>=.5
    overlap = np.sum(predicted&intended,axis=0)/np.maximum(np.sum(predicted|intended,axis=0),1)
    matched = above & agree & (overlap>=.5)
    recovered = int(matched.sum()) if not baseline else 0
    veto_loss = np.zeros(len(truth),dtype=bool)
    if matched.any():
        veto_flags,_ = vet(injected[matched],time,segments,error,bank,basis,match[matched],weight[matched])
        veto_loss[matched] = veto_flags.any(axis=1)
    retained = int(np.sum(matched & ~veto_loss)) if not baseline_vetted else 0
    exact = (reference<oracle_cutoff) & ((reference+DEPTH*norm)*weight>=oracle_cutoff)
    causes = dict(already_alerted=len(truth) if baseline else 0,
                  below_threshold=int((~above).sum()) if not baseline else 0,
                  period_mismatch=int((above & ~agree).sum()) if not baseline else 0,
                  event_mask_mismatch=int((above & agree & (overlap<.5)).sum()) if not baseline else 0)
    return dict(covered=len(truth),trials=TRIALS,raw_recovered=recovered,vetted_recovered=retained,
                oracle_recovered=int(exact.sum()),raw_alert=bool(baseline),vetted_alert=baseline_vetted,
                z=float(raw[0]),veto_lost_matches=int(veto_loss.sum()),
                formal_depth=float(np.median(1/np.maximum(norm,1e-12))),visit_error=float(np.median(error)),
                **causes,**base[0])


def usable(t,b,rates):
    good = good_flux(*rates)
    groups = [g for g in np.unique(b[good]) if np.count_nonzero(good & (b==g))>=6]
    use = good & np.isin(b,groups)
    if np.count_nonzero(use)<100 or neighbor_pairs(t[use],b[use]).sum()<25:
        return None
    if any(np.median(rates[0,use & (b==g)])<=0 for g in groups):
        return None
    return use


def rate_metrics(rows):
    sums = {k:sum(r[k] for r in rows) for k in ('trials','covered','raw_recovered','vetted_recovered',
            'oracle_recovered','raw_alert','vetted_alert','already_alerted','below_threshold','period_mismatch',
            'event_mask_mismatch','veto_lost_matches')}
    n = len(rows)
    if not n:
        return dict(stars=0,**sums)
    coverage_count = sums['covered']
    return dict(stars=n,**sums,raw_covered=sums['raw_recovered']/coverage_count,
                vetted_covered=sums['vetted_recovered']/coverage_count,
                raw_all=sums['raw_recovered']/sums['trials'],vetted_all=sums['vetted_recovered']/sums['trials'],
                raw_alert_upper_95=1. if sums['raw_alert']==n else float(beta.ppf(.95,sums['raw_alert']+1,n-sums['raw_alert'])),
                vetted_alert_upper_95=1. if sums['vetted_alert']==n else float(beta.ppf(.95,sums['vetted_alert']+1,n-sums['vetted_alert'])),
                median_visit_error=float(np.median([r['visit_error'] for r in rows])))


def candidate_correlations(features,flux,segments):
    values = []
    for f in features.T:
        valid = np.isfinite(f)&np.isfinite(flux)
        if valid.sum()<30:
            values.append(None)
            continue
        g = segments[valid]
        a,b = (centered(x[valid],g,np.ones(valid.sum())) for x in (f,flux))
        den = np.linalg.norm(a)*np.linalg.norm(b)
        values.append(float(a@b/den) if den>0 else None)
    return values


def native_profile_depth(data, index, fit):
    """Estimate which scene component follows the winning box on the independently fitted pixels."""
    t,b = data['time'],data['segments']
    components = data['features'][:,index,6:8]
    good = np.isfinite(components).all(axis=1)
    if good.sum()<30:
        return None,None
    observed = components[good]/np.median(components[good,0])
    box = fractions(t[good],fit['period'],fit['epoch'],fit['duration_minutes']/60.)
    if (box>=.5).sum()<6:
        return None,None
    weights = np.ones(good.sum())
    model = centered(box,b[good],weights)
    flux = centered(observed,b[good],weights)
    depth = -(flux.T@model)/max(float(model@model),1e-12)
    return float(depth[0]),float(depth[1])


def build_alert_audit(rows,values):
    raw = {r['source']:r for r in rows if r['arm']=='original' and r['raw_alert']}
    local = {r['source']:r for r in rows if r['arm']=='local'}
    published = csv_rows(archived(ORIGINAL/'holdout_transit_trials.csv'))
    candidates = [dict(source=int(r['source']),patch=r['patch'],ra_deg=float(r['sky_ra']),
                       dec_deg=float(r['sky_dec'])) for r in published if r['baseline_alert']=='True']
    cache = {}
    for patch in sorted({r['patch'] for r in candidates}):
        cache.update(catalog_matches([r for r in candidates if r['patch']==patch],Path('/evidence'),
                                     patch,reuse_cones=True))
    write_json(WORK/'alert_catalog_matches.json',cache)
    output = []
    for source,old in raw.items():
        idx = np.flatnonzero(values['source']==source)[0]
        trial = local.get(source,{})
        refs = candidate_correlations(values['features'][:,idx,:],values['rates'][0,:,0,idx],values['segments'])
        signs = [r for r in refs[:6] if r is not None]
        center_r = max(signs,key=abs,default=None)
        psf_r,neighbor_r = refs[6:8]
        repeats = bool(trial and trial['raw_alert'] and
                       min(abs(old['period']-trial['period']*ratio) for ratio in (.5,1.,2.))<=.25)
        morphology = trial.get('reasons','') if repeats else old['reasons']
        target_depth,neighbor_depth = native_profile_depth(values,idx,trial if repeats else old)
        catalog = cache.get(source,{}).get('matches',[])
        counterpart = sorted((r for r in catalog if r['variable_catalog']),key=lambda r:r['separation_arcsec'])
        identified = next((r for r in counterpart if r['separation_arcsec']<=.3),None)
        if identified:
            disposition = 'known_variable_counterpart'
        elif repeats and any(v in morphology for v in ('secondary','odd_even')):
            disposition = 'binary_like_repeating_signal'
        elif repeats and 'harmonic' in morphology:
            disposition = 'smooth_periodic_variable_candidate'
        elif repeats and 'deep' in morphology:
            disposition = 'deep_repeating_variable_candidate'
        elif trial and not trial['raw_alert'] and center_r is not None and abs(center_r)>=.25:
            disposition = 'centering_sensitive_alert'
        elif trial and not trial['raw_alert']:
            disposition = 'photometry_sensitive_unresolved'
        elif repeats:
            disposition = 'repeat_survives_unclassified'
        else:
            disposition = 'period_or_coverage_sensitive_unresolved'
        output.append(dict(source=source,original_z=old['z'],original_period_hr=old['period'],
                           original_depth=old['depth'],original_flags=old['reasons'],
                           local_z=trial.get('z'),local_period_hr=trial.get('period'),local_depth=trial.get('depth'),
                           local_flags=trial.get('reasons'),profile_target_flux_r=psf_r,
                           profile_neighbor_flux_r=neighbor_r,largest_position_r=center_r,assessment=disposition,
                           profile_target_box_depth=target_depth,profile_neighbor_box_depth=neighbor_depth,
                           known_catalog_id=identified['identifier'] if identified else None,
                           known_catalog_separation_arcsec=identified['separation_arcsec'] if identified else None))
    return output


def load_flux(path):
    sha(path,retries=5)
    with np.load(path) as pack:
        return {k:pack[k] for k in pack.files}


def cohort_scores(data,thresholds,record,name,*,paired=False):
    t,b = data['time'],data['segments']
    rows = []
    for j,source in enumerate(data['source']):
        individual = [usable(t,b,arm[:,:,j].T) for arm in data['rates']]
        if paired:
            if any(u is None for u in individual):
                continue
            common = np.logical_and.reduce(individual)
            shared = usable(t,b,np.where(common,data['rates'][0,:,:,j].T,np.nan))
            individual = [shared]*len(individual)
        for k,arm in enumerate(data['arms']):
            keep = individual[k]
            if keep is None or data['saturation'][j]:
                continue
            f,e = data['rates'][k,:,:,j].T
            result = score(t[keep],b[keep],f[keep],e[keep],int(source),thresholds)
            if result:
                rows.append(dict(source=int(source),arm=str(arm),visits=int(keep.sum()),**result))
        if (j+1)%25==0 or j+1==len(data['source']):
            record(name,'succeeded',stars=j+1)
    return rows


def hashes():
    return {name:sha(Path(__file__).with_name(name)) for name in SOURCE_FILES}


def summarize(rows,arms):
    return {str(k):rate_metrics([r for r in rows if r['arm']==k]) for k in arms}


def patch_members(lock,data):
    labels = {r['source']:r['patch'] for r in lock['stars']}
    return np.array([labels[int(x)] for x in data['source']])


def add_gain_arm(data,lock,*,frozen=None):
    """Estimate gains from development apertures and exclude each scored development source."""
    k = data['arms'].tolist().index('local')
    raw = data['rates'][k]
    b,t = data['segments'],data['time']
    labels = patch_members(lock,data)
    corrected = raw.copy()
    if frozen is not None:
        for j,patch in enumerate(labels):
            corrected[:,:,j] /= frozen[patch][:,None]
        gains = None
    else:
        normalized = np.full(raw[:,0].shape,np.nan)
        quality = np.full(len(data['source']),np.inf)
        alerts = {int(r['source']) for r in csv_rows(archived(ORIGINAL/'holdout_transit_trials.csv'))
                  if r['baseline_alert']=='True'}
        for j,source in enumerate(data['source']):
            if source in alerts or data['saturation'][j]:
                continue
            valid = good_flux(*raw[:,:,j].T) & (raw[:,0,j]>0)
            adjacent = neighbor_pairs(t[valid],b[valid])
            if valid.sum()<150 or adjacent.sum()<100:
                continue
            for group in np.unique(b[valid]):
                use = valid & (b==group)
                x = raw[use,0,j]
                normalized[use,j] = x/np.median(x)
            quality[j] = scaled_mad(np.diff(normalized[valid,j])[adjacent])

        def level(indices):
            series = normalized[:,indices]
            ok = np.isfinite(series).sum(axis=1)>=8
            output = np.ones(len(t))
            output[ok] = np.nanmedian(series[ok],axis=1)
            return output

        gains = {}
        for patch in np.unique(labels):
            good = np.flatnonzero((labels==patch)&np.isfinite(quality))
            order = good[np.argsort(quality[good],kind='stable')]
            gains[str(patch)] = level(order[:24])
            for j in np.flatnonzero(labels==patch):
                corrected[:,:,j] /= level(order[order!=j][:24])[:,None]
    data['rates'] = np.concatenate((data['rates'],corrected[None]))
    data['arms'] = np.append(data['arms'],'local_gain')
    return gains


def freeze(split,record):
    if (WORK/'followup_freeze.json').is_file():
        raise ValueError('This follow-up is already frozen')
    if json.loads((WORK/'split.json').read_text())!=split:
        raise ValueError('Role split differs from the predeclared cohorts')
    data = load_flux(archived(Path('/reported/develop_flux.npz')))
    if set(data['source'])!=set(split['develop']):
        raise ValueError('Development flux contains a disallowed target')
    lock = json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    gain = add_gain_arm(data,lock)
    save_npz(WORK/'frozen_development_gains.npz',**gain)
    rows = cohort_scores(data,lock['thresholds'],record,'development_search')
    csv_output(WORK/'development_trials.csv',rows)
    metrics = summarize(rows,data['arms'])
    orig = metrics['original']
    if (orig['covered'],orig['raw_recovered'],orig['raw_alert']) != (78450,44753,10):
        raise ValueError(f'Frozen original replay failed: {orig}')
    audit = build_alert_audit(rows,data)
    csv_output(WORK/'alert_audit.csv',audit)
    # Prioritize recovery among arms with reduced development alerts and broad coverage.
    admissible = [k for k,m in metrics.items()
                  if m['stars']>=285 and m['vetted_alert']<orig['raw_alert']]
    selected = max(admissible,key=lambda k:metrics[k]['vetted_all']) if admissible else 'original'
    use_vet = bool(admissible)
    write_json(WORK/'followup_freeze.json',dict(code=hashes(),thresholds=lock['thresholds'],vet=VETO,
               original_sha256=sha(ORIGINAL/'holdout_freeze.json'),source=split['holdout'],arm=selected,
               gain_sha256=sha(WORK/'frozen_development_gains.npz',retries=5),
               apply_vetting=use_vet))
    return dict(metrics=metrics,selected=selected,apply_vetting=use_vet,
                physical_veto=VETO,audit=Counter(r['assessment'] for r in audit))


def validate(split,record):
    lock=json.loads(archived(Path('/reported/followup_freeze.json')).read_text())
    if (lock['code']!=hashes() or lock['vet']!=VETO or lock['source']!=split['holdout']
            or lock['original_sha256']!=sha(ORIGINAL/'holdout_freeze.json')):
        raise ValueError('Validation inputs do not match the frozen holdout and search')
    record('fresh_photometry','started',stars=len(lock['source']),arm=lock['arm'])
    extract('holdout',split['holdout'],record,arm='local' if lock['arm']=='local_gain' else lock['arm'])
    data=load_flux(WORK/'holdout_flux.npz')
    if set(data['source'])!=set(lock['source']):
        raise ValueError('Validation photometry contains development stars')
    if lock['arm']=='local_gain':
        path=archived(Path('/reported/frozen_development_gains.npz'))
        if sha(path)!=lock['gain_sha256']:
            raise ValueError('Frozen development gains changed')
        original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
        add_gain_arm(data,original,frozen=load_flux(path))
    rows=cohort_scores(data,lock['thresholds'],record,'fresh_search')
    csv_output(WORK/'fresh_trials.csv',rows)
    paired_rows=cohort_scores(data,lock['thresholds'],record,'fresh_common_visit_search',paired=True)
    csv_output(WORK/'fresh_common_visit_trials.csv',paired_rows)
    return dict(candidate_arm=lock['arm'],apply_vetting=lock['apply_vetting'],planned_stars=len(lock['source']),
                native_visit_masks=summarize(rows,data['arms']),common_visit_masks=summarize(paired_rows,data['arms']))
