"""Diagnose M13 focus and compare fixed and focus-conditioned pooled PSFs."""

import argparse
from collections import Counter
import csv
import json
import signal
import warnings
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.nddata import NDData
from astropy.table import Table
from photutils.psf import EPSFBuilder, ImagePSF, extract_stars
from roman_datamodels import datamodels
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from crowded_psf import fit_crowded_scene
from expanded_photometry import MARGIN, SIZE, common_catalog, sources, to_epoch
from expanded_sample import stop, write_json
from m13_comparison import aperture_controls, aperture_scale, quality_summary
from m13_sample import check_manifest
from patch_comparison import enough_core_pixels, heldout_score, missing_stamp, read_patches, scene_positions
from progress import progress_run
from real_photometry import footprints, psf_training_stars, resource_log
from validate_source import cadence_experiment, csv_output, make_cutout


MODES = ('baseline','wide_pooled','focus_pooled','focus_original_centers')
STEPS = (0,3,7,11)
RADIUS = 14
OVERSAMPLE = 2
PATCH_ORIGIN = np.array([1785,2994])


def read_epoch(data, visits, record):
    wcs, shapes = [], []
    for row in visits:
        with datamodels.open(data/row['path']) as model:
            wcs.append(model.meta.wcs)
            shapes.append(model.data.shape[::-1])
    reference = wcs[len(wcs)//2]
    corners = np.array([[0,0],[0,SIZE-1],[SIZE-1,0],[SIZE-1,SIZE-1]])+PATCH_ORIGIN
    frames, exposures, limits = [], [], []
    for j,row in enumerate(visits):
        xy = to_epoch(reference,wcs[j],corners)
        lo = np.floor(xy.min(axis=0)).astype(int)-MARGIN
        hi = np.ceil(xy.max(axis=0)).astype(int)+MARGIN+1
        if np.any(lo<0) or np.any(hi>shapes[j]):
            raise ValueError(f'Archived M13 patch falls outside {row["uid"]}')
        bound = (*lo.tolist(),*hi.tolist())
        lookup,exposure = read_patches(data/row['path'],{'m13':bound})
        frames.append(lookup['m13'])
        exposures.append(exposure)
        limits.append(bound)
        record('read_native_frame','succeeded',exposure=row['uid'],bounds=bound)
    return frames,exposures,limits,wcs,reference


def original_catalog(frames,bounds,wcs,ref,record):
    ri=len(frames)//2
    _,detections=sources(frames[ri][0],frames[ri][3],frames[ri][4])
    detections += bounds[ri][:2]
    positions=detections[np.all((detections>=PATCH_ORIGIN+22)&(detections<PATCH_ORIGIN+SIZE-22),axis=1)]
    nddata,tables,reps=[],[],[]
    original_training=set()
    aligned=[]
    for i,frame in enumerate(frames):
        catalog,xy,actual,shift,nmatch,residual=scene_positions(frame,bounds[i],ref,wcs[i],positions)
        aligned.append((actual,shift))
        record('dao_registration','succeeded',step=i,shift=shift.tolist(),matches=nmatch,residual_px=residual)
        if i not in STEPS:
            continue
        reps.append((1 if len(reps)<2 else 2,to_epoch(wcs[i],ref,xy+bounds[i][:2]-shift)))
        good=psf_training_stars(frame[3],catalog,xy)
        bright=good[np.argsort(np.asarray(catalog['flux'])[good])[::-1]][:35]
        if len(bright)>=6:
            nddata.append(NDData(frame[0],mask=frame[3]))
            tables.append(Table({'x':xy[bright,0],'y':xy[bright,1]}))
            dist,index=cKDTree(actual).query(xy[bright])
            original_training.update(index[dist<0.75].tolist())
    samples=extract_stars(nddata,tables,size=17)
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        psf,_=EPSFBuilder(oversampling=4,maxiters=7,progress_bar=False)(samples)
    record('baseline_psf','succeeded',training_stamps=len(samples),training_ids=len(original_training),
           warnings=[str(n.message) for n in notices])
    return positions,common_catalog(detections,positions,reps),aligned,psf,original_training


def local_profile(frame,center,nearby):
    """Measure the centroid and radial shape from unmasked native pixels of an isolated star."""
    image,error,_,mask,_=frame
    ix,iy=np.round(center).astype(int)
    h,w=image.shape
    if not (17<=ix<w-17 and 17<=iy<h-17):
        return None,'edge'
    yy,xx=np.mgrid[iy-17:iy+18,ix-17:ix+18]
    original_r=np.hypot(xx-center[0],yy-center[1])
    useful=~mask[yy,xx]
    for x_other,y_other in nearby:
        useful &= (xx-x_other)**2+(yy-y_other)**2>4**2
    annulus=useful&(original_r>=13)&(original_r<=16)
    if annulus.sum()<50 or np.mean(useful[original_r<=5])<0.9:
        return None,'mask'
    patch=image[yy,xx]-np.median(image[yy[annulus],xx[annulus]])
    correction=np.zeros(2)
    for _ in range(3):
        r=np.hypot(xx-center[0]-correction[0],yy-center[1]-correction[1])
        weight=np.maximum(patch,0)*useful*(r<=6)
        total=weight.sum()
        if total<=0:
            return None,'centroid'
        correction=(np.array([np.sum(xx*weight),np.sum(yy*weight)])/total)-center
    if np.linalg.norm(correction)>2.4:
        return None,'centroid_shift'
    x,y=center+correction
    radius=np.hypot(xx-x,yy-y)
    core=(radius<=12)&useful
    inner=(radius<=8)&useful
    flux=np.sum(patch[core])
    sigma=np.sqrt(np.sum(error[yy[inner],xx[inner]]**2))
    if not flux>0 or not np.sum(patch[inner])>12*sigma:
        return None,'snr'
    order=np.argsort(radius[core])
    signed=patch[core][order]
    # Monotonic encircled energy is used as a shape diagnostic, with signed sky-subtracted flux.
    energy=np.maximum.accumulate(np.cumsum(signed))/flux
    r50=float(np.interp(0.5,energy,radius[core][order]))
    outer=float(np.sum(patch[(radius>5)&core])/flux)
    coords=np.arange(-RADIUS*OVERSAMPLE,RADIUS*OVERSAMPLE+1)/OVERSAMPLE
    dy,dx=np.meshgrid(coords,coords,indexing='ij')
    coordinates=[dy+y-(iy-17),dx+x-(ix-17)]
    template=map_coordinates(np.where(useful,patch,0),coordinates,order=1,mode='constant')/flux
    clean=map_coordinates(useful.astype(float),coordinates,order=1,mode='constant')>0.99
    template[~clean]=np.nan
    return (template,outer,r50,correction,flux),'ok'


def profile_samples(frames,aligned,positions,neighbor_xy,sites,visits,record,baseline_ids):
    dist,_=cKDTree(positions).query(positions,k=2)
    forbidden={star-1 for site in sites for star in site['ids']}
    ids=[i for i in range(len(positions)) if dist[i,1]>9 and i not in forbidden]
    # Reserve an independent subset for injection templates and centroid diagnostics.
    train_ids={i for i in ids if (i*37+13)%5<3}
    truth_ids=set(ids)-train_ids-set(baseline_ids)
    if len(truth_ids)<6:
        raise ValueError('Too few disjoint stars for the injection PSF')
    observations=[]
    for j,(frame,(xy,_)) in enumerate(zip(frames,aligned,strict=True)):
        profiles={}
        reasons=Counter()
        catalog=np.vstack((xy,neighbor_xy[j]))
        tree=cKDTree(catalog)
        for i in ids:
            near=[k for k in tree.query_ball_point(xy[i],19) if k!=i and np.linalg.norm(catalog[k]-xy[i])>3.5]
            sample,reason=local_profile(frame,xy[i],catalog[near])
            reasons[reason]+=1
            if sample is not None:
                profiles[i]=sample
        observations.append(profiles)
        record('isolated_profiles','succeeded',exposure=visits[j]['uid'],training=len(train_ids&profiles.keys()),
               validation=len(truth_ids&profiles.keys()),total=len(profiles),checks=dict(reasons))
    # Use stable repeated stars for the exposure-to-exposure focus estimate.
    usable=[i for i in train_ids if sum(i in p for p in observations)>=10]
    if len(usable)<5:
        raise ValueError(f'Only {len(usable)} repeated isolated stars for the focus indicator')
    baseline={i:np.median([p[i][1] for p in observations if i in p]) for i in usable}
    indicators=[]
    for j,profiles in enumerate(observations):
        use=[i for i in usable if i in profiles]
        if len(use)<5:
            raise ValueError(f'Insufficient repeated stars in {visits[j]["uid"]}')
        shifts=np.array([profiles[i][3] for i in use])
        offset=np.median(shifts,axis=0)
        check=np.array([profiles[i][3] for i in truth_ids if i in profiles])
        state=float(np.median([profiles[i][1]-baseline[i] for i in use]))
        indicators.append({'exposure':visits[j]['uid'],'utc':visits[j]['utc'],
            'differential_outer_fraction':state,'r50_px':float(np.median([profiles[i][2] for i in use])),
            'outer_fraction_5_to_12':float(np.median([profiles[i][1] for i in use])),
            'dx':float(offset[0]),'dy':float(offset[1]),'repeated_stars':len(use),
            'validation_stars':len(check),
            'validation_centroid_rms_before_px':float(np.sqrt(np.mean(np.sum(check**2,axis=1)))) if len(check) else None,
            'validation_centroid_rms_after_px':float(np.sqrt(np.mean(np.sum((check-offset)**2,axis=1)))) if len(check) else None})
    record('focus_indicator','succeeded',repeated_stars=len(usable),fit_ids=sorted(train_ids),truth_ids=sorted(truth_ids),
           states=indicators)
    return observations,train_ids,truth_ids,indicators


def pool(observations, indices, eligible):
    # Each star contributes one median profile so repeat detections cannot dominate the pool.
    groups={}
    for j in indices:
        for i,row in observations[j].items():
            if i in eligible:
                groups.setdefault(i,[]).append(row[0])
    if len(groups)<5:
        raise ValueError(f'Only {len(groups)} stars in a focus-state pool')
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='All-NaN slice encountered',category=RuntimeWarning)
        data=np.nanmedian([np.nanmedian(stamps,axis=0) for stamps in groups.values()],axis=0)
    data=np.nan_to_num(data)
    data=gaussian_filter(np.maximum(data,0),sigma=0.55)
    y,x=np.indices(data.shape)
    radius=np.hypot(x-RADIUS*OVERSAMPLE,y-RADIUS*OVERSAMPLE)/OVERSAMPLE
    data *= np.clip((RADIUS-radius)/2,0,1)
    data *= OVERSAMPLE**2/data.sum()
    return data,len(groups)


def as_psf(data):
    model=ImagePSF(data,oversampling=OVERSAMPLE)
    model.fit_radius=RADIUS
    return model


def focus_models(observations, train_ids, truth_ids, indicators, baseline,record):
    state=np.array([r['differential_outer_fraction'] for r in indicators])
    indices=np.argsort(state)
    low,high=np.array_split(indices,2)
    lo,hi=np.median(state[low]),np.median(state[high])
    fraction=np.clip((state-lo)/max(float(hi-lo),1e-7),0,1)
    fixed,count=pool(observations,indices,train_ids)
    lower,nlow=pool(observations,low,train_ids)
    upper,nhigh=pool(observations,high,train_ids)
    truth_lower,ntruth_lo=pool(observations,low,truth_ids)
    truth_upper,ntruth_hi=pool(observations,high,truth_ids)
    focus=[as_psf((1-f)*lower+f*upper) for f in fraction]
    truth=[as_psf((1-f)*truth_lower+f*truth_upper) for f in fraction]
    for row,weight in zip(indicators,fraction,strict=True):
        row['weight_high_focus_state']=float(weight)
    def profile(model):
        y,x=np.indices(model.data.shape)
        x=(x-model.origin[0])/model.oversampling[0]
        y=(y-model.origin[1])/model.oversampling[1]
        positive=np.maximum(model.data,0)
        r=np.hypot(x,y)
        total=positive.sum()
        return {'negative_fraction':float(np.abs(np.minimum(model.data,0)).sum()/total),
                **{f'positive_outside_{rad}px':float(positive[r>rad].sum()/total) for rad in (4,8,12)}}
    record('build_focus_psfs','succeeded',pooled_stars=count,low_state_stars=nlow,high_state_stars=nhigh,
           injection_stars_by_state=[ntruth_lo,ntruth_hi],baseline=profile(baseline),wide_pooled=profile(as_psf(fixed)),
           low_state=profile(focus[int(low[0])]),high_state=profile(focus[int(high[-1])]))
    return {'baseline':[baseline]*len(state),'wide_pooled':[as_psf(fixed)]*len(state),
            'focus_pooled':focus,'focus_original_centers':focus},truth


def measure_mode(frames,bounds,visits,wcs,ref,positions,neighbors,aligned,model_list,truth,
                 indicators,sites,name,scale,floor,out,record,*,on_epoch=None):
    rows,epochs=[],[]
    local=[[] for _ in sites]
    use_correction=name in ('wide_pooled','focus_pooled')
    for j,row in enumerate(visits):
        frame=frames[j]
        image,error,dq,mask,_=frame
        xy,offset=aligned[j]
        correction=np.array([indicators[j]['dx'],indicators[j]['dy']]) if use_correction else np.zeros(2)
        xy=xy+correction
        psf=model_list[j]
        radius=getattr(psf,'fit_radius',8)
        extra=to_epoch(ref,wcs[j],neighbors)-bounds[j][:2]+offset+correction
        keep=np.all((extra>=-radius)&(extra<np.array(image.shape[::-1])+radius),axis=1)
        fit,diag=fit_crowded_scene(image,error,mask,psf,xy,extra[keep])
        epoch=(fit,footprints(dq,xy),xy+bounds[j][:2],diag)
        epochs.append(epoch)
        if on_epoch is not None:
            on_epoch(epoch)
        for k,site in enumerate(sites):
            ids=np.array(site['ids'])-1
            catalog=np.vstack((xy[ids],np.delete(xy,ids,axis=0)))
            s,weight,score=missing_stamp(row['effective_exposure']),0,None
            if enough_core_pixels(mask,xy[ids]):
                try:
                    s=make_cutout(frame,catalog,extra,psf,truth[j],scale[j],row['effective_exposure'],j,folds=True)
                    score,weight=heldout_score(s)
                except np.linalg.LinAlgError:
                    s=missing_stamp(row['effective_exposure'])
            local[k].append(s)
            rows.append({'exposure':row['uid'],'match_id':site['match_id'],'model':name,
                         'weighted_mse':score,'pixels':weight})
        record('focus_model_visit','succeeded',model=name,exposure=row['uid'],**diag)
        print(f'{name} {j+1}/12',flush=True)
    dq=np.array([item[1] for item in epochs]).T
    fit=[item[0] for item in epochs]
    flux,error,residual,flags=(np.array([r[key] for r in fit]).T for key in
                                  ('flux_fit','flux_err','reduced_chi2','flags'))
    valid=((flags==0)&(dq==0)&np.isfinite(residual)&np.isfinite(flux)&np.isfinite(error)
           &(flux>0)&(error>0)&(residual<15))
    for pair in local:
        data=[s['flux'] for s in pair if np.all(np.isfinite(s['flux']))]
        fill=np.median(data,axis=0) if data else np.ones(2)
        for s in pair:
            if not np.all(np.isfinite(s['flux'])):
                s['flux']=fill.copy()
    info={'field_quality':quality_summary(valid,positions),
          'diagnostic':{'valid_core_star_visits':int(np.count_nonzero(dq==0)),
                        'median_chi2_clear_core':float(np.nanmedian(np.where(dq==0,residual,np.nan)))}}
    return info,rows,local


def compare_residuals(all_rows):
    areas={name:{(r['exposure'],r['match_id']):r for r in all_rows if r['model']==name and r['pixels']>0}
           for name in MODES}
    common=set.intersection(*(set(a) for a in areas.values()))
    return {name:{'pair_visits':len(common),'median_weighted_mse':float(np.median([a[key]['weighted_mse']
            for key in common]))} for name,a in areas.items()}


def paired_recovery(sim):
    tables={}
    for name in MODES:
        with (sim/name/'cadence_injections.csv').open(newline='') as stream:
            table={}
            for r in csv.DictReader(stream):
                key=tuple(r[x] for x in ('target_id','other_id','kind','amplitude','phase'))
                table[key]=r
        tables[name]=table
    keys=tables['baseline'].keys()
    if any(table.keys()!=keys for table in tables.values()):
        raise ValueError('Injection protocols differ across focus variants')
    out={}
    for label in ('all','signal_in_all','quiet_eligible_in_all','focus_modes_quiet'):
        out[label]={}
        for key in keys:
            rows=[tables[name][key] for name in MODES]
            if label=='signal_in_all' and any(int(r['visits_with_signal'])==0 for r in rows):
                continue
            if label=='quiet_eligible_in_all' and any(r['quiet_eligible_pair']!='True' for r in rows):
                continue
            if label=='focus_modes_quiet' and any(r['quiet_eligible_pair']!='True' for r in rows[1:3]):
                continue
            group=out[label].setdefault(f'{key[2]}_{key[3]}',{'trials':0,
                    **{name:{'amplitude_recovered':0,'correct_only':0,'other_only':0} for name in MODES}})
            group['trials']+=1
            for name,row in zip(MODES,rows,strict=True):
                for k in group[name]:
                    group[name][k]+=row[k]=='True'
    return out


def ablate_baseline(frames,bounds,visits,wcs,ref,pos,neighbors,aligned,baseline,sites,out,record):
    extended=baseline.copy()
    extended.fit_radius=RADIUS
    positive=np.maximum(baseline.data,0)
    positive*=np.prod(baseline.oversampling)/positive.sum()
    clipped=ImagePSF(positive,oversampling=baseline.oversampling,origin=baseline.origin)
    clipped.fit_radius=RADIUS
    models={'baseline':baseline,'extended_baseline':extended,'extended_positive_baseline':clipped}
    rows,results=[],{}
    for name,model in models.items():
        result,pixels,_=measure_mode(frames,bounds,visits,wcs,ref,pos,neighbors,aligned,[model]*len(visits),
                                      [None]*len(visits),[],sites,name,np.ones(len(visits)),0,out,record)
        rows.extend(pixels)
        results[name]=result
    areas={name:{(r['exposure'],r['match_id']):r for r in rows if r['model']==name and r['pixels']>0}
           for name in models}
    common=set.intersection(*(set(a) for a in areas.values()))
    residuals={name:{'pair_visits':len(common),
                    'median_weighted_mse':float(np.median([a[k]['weighted_mse'] for k in common]))}
               for name,a in areas.items()}
    csv_output(out/'baseline_ablation_residuals.csv',rows)
    write_json(out/'baseline_ablation.json',{'residuals':residuals,'results':results})
    record('baseline_ablation_complete','succeeded',residuals=residuals)


def run(args,record):
    data,out,sim=args.data,args.output,args.simulation
    visits=json.loads((data/'m13-f146/manifest.json').read_text())
    check_manifest(visits,'WFI14')
    visits.sort(key=lambda row:row['utc'])
    plan=json.loads((args.previous/'m13_lmc_comparison.json').read_text())
    sites=plan['sites']['m13']
    frames,exposures,bounds,wcs,ref=read_epoch(data,visits,record)
    pos,neighbors,aligned,baseline,old_training=original_catalog(frames,bounds,wcs,ref,record)
    if len(pos)!=plan['fields']['m13']['all']['sources']:
        raise ValueError('The M13 source catalog differs from the archived benchmark')
    if args.baseline_ablation:
        ablate_baseline(frames,bounds,visits,wcs,ref,pos,neighbors,aligned,baseline,sites,out,record)
        return
    neighbor_xy=[to_epoch(ref,wcs[j],neighbors)-bounds[j][:2]+aligned[j][1] for j in range(len(visits))]
    observations,train_ids,truth_ids,indicators=profile_samples(frames,aligned,pos,neighbor_xy,sites,visits,record,
                                                                old_training)
    models,truth=focus_models(observations,train_ids,truth_ids,indicators,baseline,record)
    csv_output(out/'focus_by_exposure.csv',indicators)
    isolated=cKDTree(pos).query(pos,k=2)[0][:,1]>9
    # Reproduce the prior scales and noise floor with the unchanged aperture ensemble.
    apertures=[aperture_controls(f,aligned[j][0][isolated]) for j,f in enumerate(frames)]
    scale,floor=aperture_scale(apertures,record)
    floor=max(floor,plan['injection_floor']['1'])
    times=np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    blocks=np.ones(len(visits),dtype=int)
    all_rows,results=[],{}
    for name in MODES:
        info,rows,local=measure_mode(frames,bounds,visits,wcs,ref,pos,neighbors,aligned,models[name],truth,
                                     indicators,sites,name,scale,floor,out,record)
        all_rows.extend(rows)
        results[name]=info
        loc=sim/name
        loc.mkdir(parents=True,exist_ok=True)
        with progress_run(loc/'progress.sqlite3','m13_focus_injections') as simulation_log:
            report=cadence_experiment(sites,local,times,blocks,{'1':floor},loc,simulation_log,
                                      min_visits=6,min_per_block=6)
        record('focus_mode_complete','succeeded',model=name,trials=report['trials'],**info)
    residuals=compare_residuals(all_rows)
    csv_output(out/'heldout_residuals.csv',all_rows)
    write_json(out/'m13_focus_results.json',{'residuals':residuals,'results':results,'injection_floor':floor})
    write_json(sim/'m13_focus_recovery.json',paired_recovery(sim))
    record('focus_comparison_complete','succeeded',residuals=residuals)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--previous',type=Path,default=Path('/previous'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--simulation',type=Path,default=Path('/simulation'))
    parser.add_argument('--baseline-ablation',action='store_true')
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    job='m13_baseline_psf_ablation' if args.baseline_ablation else 'm13_focus_psf_comparison'
    with progress_run(args.output/'progress.sqlite3',job) as record:
        resource_file='ablation_resources.csv' if args.baseline_ablation else 'resources.csv'
        with resource_log(args.output/resource_file,working_set_guard=True) as metrics:
            run(args,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
