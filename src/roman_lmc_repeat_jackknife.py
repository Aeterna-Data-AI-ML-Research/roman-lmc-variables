"""Visit deletion, error decomposition, and cached counterpart audit for LMC repeats."""
from collections import Counter
import json
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np

from roman_lmc_confirmation import (archived, calibrated_curves, dataset_clock, independent_difference,
                                    read_independent, read_patch, select_leads)
from roman_lmc_confirmation_stats import excess_test, good_flux
from roman_lmc_repeat_controls import read_repeats
from roman_lmc_repeat_geometry import corr
from validate_source import csv_output

SPECIAL = '0101802001001001001'
CORRELATED = {('wfi09-development',j) for j in (959,3428,3712,6804)}


def finite_number(value):
    try:
        result = float(value)
    except (ValueError,TypeError):
        return None
    return result if np.isfinite(result) else None


def counterpart_rows(archive, leads):
    path = archive/'repeat-audit'/'repeat-catalogs_report.json'
    audit = json.loads(archived(path,path.parent/'SHA256SUMS').read_text())['queries']
    span = Time('2026-11-30').jyear-2016.
    rows = []
    for lead in leads:
        tag = f'{lead["patch"]}-{lead["source"]}'
        sky = SkyCoord(lead['ra_deg'],lead['dec_deg'],unit=u.deg)
        gaia = []
        for match in audit['gaia_dr3']['matches'].get(tag,[]):
            d = match['columns']
            ra,dec = float(d['ra']),float(d['dec'])
            a,b = finite_number(d['pmra']),finite_number(d['pmdec'])
            if a is not None and b is not None:
                ra += span*a/(3.6e6*np.cos(np.deg2rad(dec)))
                dec += span*b/3.6e6
            s = float(sky.separation(SkyCoord(ra,dec,unit=u.deg)).arcsec)
            gaia.append(dict(source_id=d['source_id'],reference_separation_arcsec=match['separation_arcsec'],
                             propagated_separation_arcsec=s if a is not None and b is not None else None,
                             separation_for_ranking=s,G=finite_number(d.get('phot_g_mean_mag')),
                             pmra_mas_year=a,pmdec_mas_year=b,bp_rp=finite_number(d.get('bp_rp')),
                             parallax_mas=finite_number(d.get('parallax'))))
        vmc = []
        for match in audit['vizier'][tag]['results']['II/375/vmc_dr6']['matches']:
            d = match['columns']
            y,j,k = [finite_number(d.get(b+'ap3')) for b in ('Y','J','Ks')]
            vmc.append(dict(source_id=d['SrcID'],separation_arcsec=match['separation_arcsec'],Y=y,J=j,Ks=k,
                            Y_minus_J=None if y is None or j is None else y-j,
                            J_minus_Ks=None if j is None or k is None else j-k,
                            flags={b:d.get(b) for b in ('Yerrb','Jerrb','Kserrb','Var','Prim','Cl')}))
        gaia.sort(key=lambda r:r['separation_for_ranking']); vmc.sort(key=lambda r:r['separation_arcsec'])
        close_g = [r for r in gaia if r['separation_for_ranking']<=.15]
        close_v = [r for r in vmc if r['separation_arcsec']<=.15]
        rows.append(dict(patch=lead['patch'],source=lead['source'],gaia=gaia,vmc=vmc,
                         close_gaia=len(close_g),close_vmc=len(close_v),
                         membership='unresolved_from_cached_astrometry',
                         color='nearby_vmc_photometry_only' if vmc and not close_v else
                               'close_vmc_photometry' if close_v else 'no_vmc_match'))
    return rows


def validation_diagnostics(x, y):
    good = np.isfinite(x).all(axis=1)&np.isfinite(y)
    x,y = x[good],y[good]
    if len(y)<12 or np.max(np.std(x,axis=0))<1e-8:
        return dict(visits=len(y),held_out_r2=None)
    prediction, baseline = np.zeros(len(y)),np.zeros(len(y))
    for test in np.array_split(np.arange(len(y)),4):
        train = ~np.isin(np.arange(len(y)),test)
        center = x[train].mean(axis=0)
        scale = x[train].std(axis=0)
        scale = np.where(scale>1e-6,scale,1.)
        design = np.column_stack((np.ones(len(y)),(x-center)/scale))
        weights = np.linalg.lstsq(design[train],y[train],rcond=1e-5)[0]
        prediction[test] = design[test]@weights
        baseline[test] = y[train].mean()
    den = np.sum((y-baseline)**2)
    return dict(visits=len(y),held_out_r2=float(1-np.sum((y-prediction)**2)/den) if den>0 else None)


def geometry_predictors(detector_scene, flux):
    xy = np.array([s[0] for s in detector_scene]); centers = xy-np.nanmedian(xy,axis=0)
    phase = np.column_stack((np.sin(2*np.pi*xy),np.cos(2*np.pi*xy)))
    angles = np.array([np.arctan2(*(s[1]-s[0])[::-1]) if len(s)>1 else np.nan for s in detector_scene])
    valid = np.isfinite(angles)
    direction = np.array([np.mean(np.cos(angles[valid])),np.mean(np.sin(angles[valid]))]) if valid.any() else np.full(2,np.nan)
    projected = np.column_stack((centers@direction,centers@np.array([-direction[1],direction[0]])))
    x = xy[:,0]+4  # The 4088 science array trims four physical reference columns at each edge.
    dist = np.minimum(np.mod(x,128),128-np.mod(x,128))
    channels = Counter(np.floor(x[np.isfinite(x)]/128).astype(int))
    return dict(pixel_phase=validation_diagnostics(phase,flux),neighbor_shift=validation_diagnostics(projected,flux),
                projected_along_neighbor=corr(projected[:,0],flux),projected_across_neighbor=corr(projected[:,1],flux),
                channel_counts={str(k):v for k,v in channels.items()},aperture_crosses_seam=int(np.sum(dist<3)),
                seam_distance=corr(dist,flux),minimum_seam_distance_px=float(np.nanmin(dist)),
                median_neighbor_angle_deg=float(np.rad2deg(np.arctan2(direction[1],direction[0]))) if valid.any() else None)


def error_split(context,j,visits,epochs,flux,error,col,clock):
    valid = good_flux(flux[:,col],error[:,col]); indices = np.flatnonzero(valid)
    errors,detector,primary = [],[],[]
    for i in indices:
        epoch = epochs[i]
        primary.append(epoch['raw'][j][0])
        errors.append(epoch['errors'][j])
        detector.append(epoch['detector_scene'][j])
    native_rate = np.asarray(primary)
    error_terms = np.asarray(errors) / np.maximum(abs(native_rate[:,None]),1e-12)
    coherent = float(np.median(error_terms[:,2]))
    residual_split = float(1.4826*np.median(abs(error_terms[:,2]-coherent)))
    aligned = np.array([clock[visits[i]]['epoch'] for i in indices])
    delta = np.diff(flux[indices,col])[np.diff(aligned)<=300]
    ptp = float(1.4826*np.median(abs(delta-np.median(delta)))/np.sqrt(2)) if len(delta)>=3 else None
    return dict(usable_visits=len(indices),close_pairs=len(delta),sigma_ptp=ptp,
                median_formal_fraction=float(np.median(error_terms[:,0])),
                median_core_adjusted_fraction=float(np.median(error_terms[:,1])),
                signed_static_psf_scale=coherent,variable_psf_mismatch_mad=residual_split,
                detector=geometry_predictors(detector,flux[indices,col]))


def audited_patch(context, clock, repeats, alpha, record):
    visits,epochs,_,blocks,flux,error,factor,index = calibrated_curves(context,clock,record)
    omits = {visit:calibrated_curves(context,clock,lambda *a,**k:None,drop_visit=visit) for visit in visits}
    results = []
    for row in context['leads']:
        j = row['source']; col = index[j]; controls = [index[k] for k in row['controls']]
        values,noise = flux[:,col],error[:,col]
        valid = good_flux(values,noise)
        baseline = excess_test(values,noise,blocks,flux[:,controls].T,error[:,controls].T)
        trials = []
        for visit, pack in omits.items():
            if visit!=SPECIAL and not valid[visits.index(visit)]:
                continue
            _,ep,_,b,f,e,a,_ = pack
            use = good_flux(f[:,col],e[:,col])
            score = excess_test(f[:,col],e[:,col],b,f[:,controls].T,e[:,controls].T)
            stamp,_,_ = independent_difference(context,j,ep,b,f[:,col],use,a[:,col])
            trials.append(dict(omitted_visit=visit,omitted_target_measurement=bool(valid[visits.index(visit)]),
                               f_test=score,localization=stamp['status'],
                               passed=bool(score.get('p_value',1.)<alpha and stamp['status']=='target_supported')))
        scored = [t for t in trials if t['omitted_target_measurement']]
        robust = bool(scored and all(t['passed'] for t in scored) and baseline.get('p_value',1.)<alpha)
        result = dict(patch=context['patch'],source=j,correlated=(context['patch'],j) in CORRELATED,
                      baseline=baseline,archived_p_value=repeats[context['patch'],j]['phase_free']['p_value'],
                      folds=len(scored),f_passes=sum(t['f_test'].get('p_value',1.)<alpha for t in scored),
                      full_passes=sum(t['passed'] for t in scored),robust=robust,trials=trials,
                      uncertainty=error_split(context,j,visits,epochs,flux,error,col,clock))
        results.append(result)
        record('jackknife_result','succeeded',result=result)
    return results


def run(work, analysis, archive, record):
    repeats,alpha = read_repeats(archive)
    targets = {(r['patch'],r['source']):r for r in repeats}
    data,metadata = Path('/data'),Path('/metadata')
    clock = dataset_clock(metadata)
    all_leads = select_leads(archive)
    contexts = {}
    for patch in sorted({r['patch'] for r in repeats}):
        context = read_patch(work,archive,patch,[r for r in all_leads if r['patch']==patch])
        selected = [r for r in context['leads'] if (patch,r['source']) in targets]
        wanted = {r['source'] for r in selected}
        comparison = {k for r in selected for k in r['controls']}
        context['leads'] = selected
        context['stars'] = [*sorted(wanted),*context['calibrators'],*sorted(comparison)]
        context['error_diagnostics'] = True
        contexts[patch] = context
    optical = counterpart_rows(archive,repeats)
    counterpart = {(r['patch'],r['source']):r for r in optical}
    for row in optical:
        record('cached_counterpart','succeeded',result=row)
    read_independent(contexts,data,clock,record)
    results = [r for c in contexts.values() for r in audited_patch(c,clock,targets,alpha,record)]
    fields = ['patch','source','correlated','folds','f_passes','full_passes','robust','p_full','p_without_1001',
              'closest_gaia_arcsec','closest_vmc_arcsec','close_gaia','close_vmc','sigma_ptp',
              'signed_static_psf_scale','variable_psf_mismatch_mad']
    summary = []
    for r in results:
        c = counterpart[r['patch'],r['source']]
        special = next((t for t in r['trials'] if t['omitted_visit']==SPECIAL),None)
        entry = dict(r,**r['uncertainty'],p_full=r['baseline'].get('p_value'),
                     p_without_1001=special['f_test'].get('p_value') if special else None,
                     closest_gaia_arcsec=c['gaia'][0]['separation_for_ranking'] if c['gaia'] else None,
                     closest_vmc_arcsec=c['vmc'][0]['separation_arcsec'] if c['vmc'] else None,
                     close_gaia=c['close_gaia'],close_vmc=c['close_vmc'])
        summary.append({k:entry[k] for k in fields})
    csv_output(analysis/'jackknife_summary.csv',summary,fields=fields)
    return dict(threshold=alpha,special_visit=SPECIAL,results=results,counterparts=optical)
