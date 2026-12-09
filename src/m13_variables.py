"""Screen the outer M13 field and compare nearby-source variability hypotheses."""

import argparse
import json
import signal
from pathlib import Path

import numpy as np
from astropy.stats import mad_std
from scipy.linalg import lstsq
from scipy.spatial import cKDTree
from scipy.stats import chi2

from crowded_psf import scene_matrix
from expanded_photometry import benjamini_hochberg, to_epoch
from expanded_sample import stop, write_json
from m13_focus import measure_mode
from m13_local_psf import prepare
from progress import progress_run
from real_photometry import resource_log
from validate_source import FOLDS, HALF, HEIGHT, csv_output


MINIMUM_VISITS = 6
Q_LIMIT = 0.01
NEIGHBOR_RADIUS = 9
REVIEW_TOP = 3


def p_value(z):
    return float(chi2.sf(z @ z, len(z)-1))


def finite(value):
    return float(value) if np.isfinite(value) else None


def variability_screen(epochs, scene, record, *, label='primary'):
    fit = [item[0] for item in epochs]
    flux, error, residual, flags = (np.stack([r[k] for r in fit],axis=1)
                                    for k in ('flux_fit','flux_err','reduced_chi2','flags'))
    dq = np.stack([item[1] for item in epochs],axis=1)
    calibrated = flux / scene['scale']
    uncertainty = np.hypot(error / scene['scale'] * np.sqrt(np.maximum(residual,1)),
                           scene['floor'] * calibrated)
    usable = ((flags==0)&(dq==0)&np.isfinite(calibrated)&(calibrated>0)&np.isfinite(uncertainty)
              &(uncertainty>0)&np.isfinite(residual)&(residual<15))
    counts = usable.sum(axis=1)
    eligible = counts>=MINIMUM_VISITS
    pvalues = np.ones(len(counts))
    z = np.full(usable.shape,np.nan)
    means = np.full(len(counts),np.nan)
    for i in np.flatnonzero(counts>=3):
        select = usable[i]
        rate, sigma = calibrated[i,select],uncertainty[i,select]
        means[i] = np.average(rate,weights=1/sigma**2)
        z[i,select] = (rate-means[i])/sigma
        if eligible[i]:
            pvalues[i] = p_value(z[i,select])
    adjusted = np.ones(len(counts))
    if eligible.any():
        adjusted[eligible] = benjamini_hochberg(pvalues[eligible])
    excursions = np.sum(np.abs(z)>=3,axis=1)
    flags_pass = eligible & (adjusted<=Q_LIMIT) & (excursions>=2)
    record('real_variability_screen','succeeded',sources=len(counts),eligible=int(eligible.sum()),
           screen=label,passes_q_cut=int(np.count_nonzero(eligible & (adjusted<=Q_LIMIT))),
           variability_flags=int(flags_pass.sum()),floor=scene['floor'],minimum_visits=MINIMUM_VISITS)
    return {'flux':calibrated,'error':uncertainty,'residual':residual,'dq':dq,'usable':usable,
            'eligible':eligible,'mean':means,'z':z,'p':pvalues,'q':adjusted,'excursions':excursions,
            'flagged':flags_pass}


def check_local_floor(result, scene, record):
    distance = cKDTree(scene['positions']).query(scene['positions'],k=2)[0][:,1]
    high_snr = result['usable'] & (result['flux'] > 10*result['error'])
    ensemble=(distance>NEIGHBOR_RADIUS) & (high_snr.sum(axis=1)>=MINIMUM_VISITS)
    if np.count_nonzero(ensemble)<8:
        record('empirical_floor','succeeded',controls=int(ensemble.sum()),used=False)
        return None
    control=np.where(high_snr[ensemble],result['flux'][ensemble],np.nan)
    ratios=control/np.nanmedian(control,axis=1)[:,None]
    raw=float(mad_std(ratios.ravel(),ignore_nan=True))
    floor=max(raw,scene['aperture_floor'])
    record('empirical_floor','succeeded',controls=int(ensemble.sum()),psf_scatter=raw,
           aperture_floor=scene['aperture_floor'],adopted=floor,used=floor<scene['floor'])
    return floor if floor<scene['floor'] else None


def named_components(scene, source):
    ref_sources = np.vstack((scene['positions'],scene['neighbors']))
    distance = np.linalg.norm(ref_sources - ref_sources[source],axis=1)
    nearby = sorted((int(i) for i in np.flatnonzero(distance<=NEIGHBOR_RADIUS) if i!=source),
                    key=lambda i:distance[i])
    total = len(scene['positions'])
    labels = [str(i+1) if i<total else f'neighbor-{i-total+1}' for i in [source,*nearby]]
    return [source,*nearby],labels,distance


def native_fold(scene, epoch, index, component_ids):
    frame = scene['frames'][index]
    image,error,_,mask,_ = frame
    bounds = scene['bounds'][index]
    coords = epoch[2]-bounds[:2]
    shift = np.array([scene['indicators'][index][k] for k in ('dx','dy')])
    extra = to_epoch(scene['ref'],scene['wcs'][index],scene['neighbors']) - bounds[:2] + scene['aligned'][index][1]+shift
    positions = np.vstack((coords,extra))
    psf = scene['models']['local'][index]
    center = np.round(positions[component_ids[0]]).astype(int)
    low,high = center-HALF,center+HALF+1
    region = np.s_[low[1]:high[1],low[0]:high[0]]
    if np.any(low<0) or image[region].shape!=(HEIGHT,HEIGHT):
        raise ValueError('Candidate stamp crosses the native patch')
    ordered = np.vstack((positions[component_ids],np.delete(positions,component_ids,axis=0)))-low
    radius = getattr(psf,'fit_radius',8)
    inside = np.all((ordered>=-radius)&(ordered<HEIGHT+radius),axis=1)
    if not np.all(inside[:len(component_ids)]):
        raise ValueError('Candidate source omitted from its own stamp')
    good = ~mask[region].ravel()
    weight = 1/error[region].ravel()[good]
    design = scene_matrix((HEIGHT,HEIGHT),ordered[inside],psf).toarray()[good]
    design *= (weight * scene['scale'][index])[:,None]
    data = image[region].ravel()[good]*weight
    star,nuisance = design[:,:len(component_ids)],design[:,len(component_ids):]
    yy,xx = np.indices((HEIGHT,HEIGHT))
    field = np.zeros((HEIGHT,HEIGHT),dtype=bool)
    for x,y in ordered[:len(component_ids)]:
        field |= (xx-x)**2+(yy-y)**2<=16
    roi = field.ravel()[good]
    fold_id = ((xx+2*yy)%FOLDS).ravel()[good]
    folds=[]
    for fold in range(FOLDS):
        train = fold_id!=fold
        held = ~train & roi
        z = np.column_stack((data[train],star[train]))
        coefficients = lstsq(nuisance[train],z,cond=1e-9,lapack_driver='gelsy')[0]
        profile = z-nuisance[train] @ coefficients
        basis = profile[:,1:]
        folds.append((basis.T@basis,basis.T@profile[:,0],star[held],
                      nuisance[held],coefficients,data[held]))
    return folds


def blend_scores(stamps, labels):
    num=len(labels)
    cases={'constant':set(),'target_varies':{0}}
    if num>1:
        cases['neighbors_vary']=set(range(1,num))
        cases['target_and_neighbors_vary']=set(range(num))
        if num>2:
            cases.update({f'only_{labels[i]}_varies':{i} for i in range(1,num)})
    scores={}
    for name,variable in cases.items():
        keys=[[(star, epoch if star in variable else -1) for star in range(num)]
              for epoch in range(len(stamps))]
        mapping={key:i for i,key in enumerate(sorted({k for g in keys for k in g}))}
        selectors=[np.array([mapping[k] for k in group]) for group in keys]
        total,pixels=0.,0
        for fold in range(FOLDS):
            gram=np.zeros((len(mapping),len(mapping)))
            rhs=np.zeros(len(mapping))
            for stamp,cols in zip(stamps,selectors,strict=True):
                h,v,*_=stamp[fold]
                gram[np.ix_(cols,cols)]+=h
                rhs[cols]+=v
            sol,_,rank,_=np.linalg.lstsq(gram,rhs,rcond=1e-9)
            if rank<len(mapping):
                total=np.nan
                break
            for stamp,cols in zip(stamps,selectors,strict=True):
                _,_,target,nuisance,coef,data=stamp[fold]
                flux=sol[cols]
                residual=data-target@flux-nuisance@(coef[:,0]-coef[:,1:]@flux)
                pixels+=len(data)
                total+=float(residual@residual)
        scores[name]={'weighted_mse':finite(total/pixels) if pixels else None,'test_pixels':pixels}
    return scores


def review_source(scene, epochs, result, source, label, record):
    components,labels,distance = named_components(scene,source)
    target_epochs=np.flatnonzero(result['usable'][source])
    departures=np.flatnonzero(np.abs(result['z'][source])>=3)
    visit_ids=[e['uid'] for e in scene['visits']]
    neighbor_report=[]
    for i,neighbor_label in zip(components[1:],labels[1:],strict=True):
        known=i<len(scene['positions'])
        z=result['z'][i] if known else np.full(len(epochs),np.nan)
        neighbor_report.append({
            'neighbor_id':neighbor_label,'separation_px':float(distance[i]),'catalog_light_curve':known,
            'usable_visits':int(result['usable'][i].sum()) if known else None,
            'target_excursions_checked':int(np.isfinite(z[departures]).sum()),
            'coincident_excursions':[visit_ids[j] for j in departures if np.isfinite(z[j]) and abs(z[j])>=3],
            'z_at_target_excursions':{visit_ids[j]:finite(z[j]) for j in departures},
        })
    stamps=[native_fold(scene,epochs[i],i,components) for i in target_epochs]
    scores=blend_scores(stamps,labels)
    ranked=sorted((item['weighted_mse'],name) for name,item in scores.items() if item['weighted_mse'] is not None)
    best=ranked[0][1] if ranked else None
    alternatives=[v for v,k in ranked if k=='neighbors_vary' or k.startswith('only_')]
    neighbor_mse=min(alternatives,default=None)
    peak=np.argmax(np.abs(result['z'][source,target_epochs]))
    remaining=np.delete(target_epochs,peak)
    remaining_flux=result['flux'][source,remaining]
    remaining_error=result['error'][source,remaining]
    remaining_mean=np.average(remaining_flux,weights=1/remaining_error**2)
    no_peak=(remaining_flux-remaining_mean)/remaining_error
    eligible_checks = [n for n in neighbor_report if n['catalog_light_curve']]
    coincident=any(n['coincident_excursions'] for n in eligible_checks)
    uncovered=bool(len(departures) and any(n['target_excursions_checked']<len(departures)
                                           for n in eligible_checks))
    item={'source_id':source+1,'screen':label,'flagged':bool(result['flagged'][source]),'usable_visits':len(target_epochs),
          'p':float(result['p'][source]),'q':float(result['q'][source]),
          'excursion_visits':[visit_ids[j] for j in departures],'neighbors':neighbor_report,
          'pixel_models':scores,'best_pixel_model':best,'best_neighbor_only_mse':neighbor_mse,
          'p_omit_largest_excursion':p_value(no_peak),'neighbor_coincident':coincident,
          'neighbor_coverage_incomplete':uncovered}
    if not item['flagged']:
        item['status']='below_selection_threshold'
    elif not ranked or (coincident or uncovered) or best!='target_varies':
        item['status']='needs_blend_or_systematic_review'
    elif label=='primary':
        item['status']='preliminary_target_variability'
    else:
        item['status']='sensitivity_only_candidate'
    log_details={k:v for k,v in item.items() if k!='status'}
    record('candidate_neighbor_review','succeeded',disposition=item['status'],**log_details)
    return item


def run(args,record):
    scene=prepare(args,record)
    epochs=[]
    measure_mode(scene['frames'],scene['bounds'],scene['visits'],scene['wcs'],scene['ref'],
                 scene['positions'],scene['neighbors'],scene['aligned'],scene['models']['local'],
                 scene['truth'],scene['indicators'],[],'focus_pooled',scene['scale'],scene['floor'],
                 args.output,record,on_epoch=epochs.append)
    result=variability_screen(epochs,scene,record)
    local_floor=check_local_floor(result,scene,record)
    sensitivity=(variability_screen(epochs,{**scene,'floor':local_floor},record,label='empirical_sensitivity')
                 if local_floor is not None else None)
    order=sorted(np.flatnonzero(result['eligible']).tolist(),key=lambda i:(result['q'][i],result['p'][i]))
    selected=np.flatnonzero(result['flagged']).tolist()
    sensitivity_ids=np.flatnonzero(sensitivity['flagged']).tolist() if sensitivity is not None else []
    reference_distance=cKDTree(scene['positions']).query(scene['positions'],k=2)[0][:,1]
    blend_ranks=[i for i in order if reference_distance[i]<=NEIGHBOR_RADIUS][:REVIEW_TOP]
    review_ids=list(dict.fromkeys(selected+sensitivity_ids+order[:REVIEW_TOP]+blend_ranks))
    ra,dec=scene['ref'](*scene['positions'].T)
    review=[]
    for i in review_ids:
        record('candidate_neighbor_review','started',source_id=int(i)+1)
        secondary=i in sensitivity_ids and i not in selected
        row=review_source(scene,epochs,sensitivity if secondary else result,i,
                          'empirical_sensitivity' if secondary else 'primary',record)
        row.update(ra_deg=float(ra[i]),dec_deg=float(dec[i]),
                   top_blended_rank=blend_ranks.index(i)+1 if i in blend_ranks else None)
        review.append(row)
    ranked=[]
    for i in order:
        vals=result['z'][i,result['usable'][i]]
        flux=result['flux'][i,result['usable'][i]]
        ranked.append({'source_id':i+1,'ra_deg':float(ra[i]),'dec_deg':float(dec[i]),
                       'usable_visits':len(vals),'p':float(result['p'][i]),'q':float(result['q'][i]),
                       'excursions_ge_3':int(result['excursions'][i]),'peak_abs_z':float(np.max(np.abs(vals))),
                       'peak_to_peak_fraction':float(np.ptp(flux)/result['mean'][i]),
                       'flagged':bool(result['flagged'][i]),
                       'empirical_q':float(sensitivity['q'][i]) if sensitivity is not None else None,
                       'empirical_flag':bool(sensitivity['flagged'][i]) if sensitivity is not None else None})
    photometry=[]
    for i in range(len(ra)):
        for j,row in enumerate(scene['visits']):
            photometry.append({'source_id':i+1,'exposure':row['uid'],'utc':row['utc'],
                'flux':finite(result['flux'][i,j]),'uncertainty':finite(result['error'][i,j]),
                'reduced_chi2':finite(result['residual'][i,j]),'dq_core':int(result['dq'][i,j]),
                'usable':bool(result['usable'][i,j]),'standardized_residual':finite(result['z'][i,j])})
    csv_output(args.output/'field_photometry.csv',photometry)
    csv_output(args.output/'ranked_sources.csv',ranked)
    output={'exposures':len(epochs),'sources':len(ra),'eligible':len(order),
            'flagged':len(selected),'aperture_scatter_floor':scene['floor'],
            'empirical_scatter_floor':local_floor,'empirical_flagged':len(sensitivity_ids),'review':review}
    write_json(args.output/'variable_candidates.json',output)
    record('write_m13_candidate_report','succeeded',sources=len(ra),eligible=len(order),
           flagged=len(selected),reviewed=len(review))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--previous',type=Path,default=Path('/previous'))
    parser.add_argument('--comparison',type=Path,default=Path('/comparison'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','m13_outer_real_variable_search') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            run(args,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
