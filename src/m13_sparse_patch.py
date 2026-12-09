"""Transfer the same M13 focus-aware PSF to a less crowded reference patch."""

import argparse
import csv
import json
import signal
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.stats import sigma_clipped_stats
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from expanded_photometry import MARGIN, SIZE, common_catalog, sources, to_epoch
from expanded_sample import stop, write_json
from m13_comparison import aperture_controls, aperture_scale
from m13_focus import (PATCH_ORIGIN, STEPS, focus_models, measure_mode, original_catalog,
                       profile_samples)
from m13_sample import M13, check_manifest
from patch_comparison import measurement, pair_candidates, read_patches, scene_positions
from progress import progress_run
from real_photometry import resource_log
from validate_source import cadence_experiment, csv_output


FIELDS = ('original','less_crowded')
MINIMUM = 6


def patch_bounds(origin, reference, wcs, shapes):
    corners = np.array([[0,0],[0,SIZE-1],[SIZE-1,0],[SIZE-1,SIZE-1]])+origin
    limits=[]
    for other,shape in zip(wcs,shapes,strict=True):
        xy=to_epoch(reference,other,corners)
        if not np.all(np.isfinite(xy)):
            return None
        lower=np.floor(xy.min(axis=0)).astype(int)-MARGIN
        upper=np.ceil(xy.max(axis=0)).astype(int)+MARGIN+1
        if np.any(lower<0) or np.any(upper>shape) or np.max(upper-lower)>680:
            return None
        limits.append((*lower.tolist(),*upper.tolist()))
    return limits


def detect_ref(image, error, dq, bound, origin):
    x0,y0,x1,y1=bound
    region=np.s_[y0:y1,x0:x1]
    flux=np.array(image[region],dtype=float)
    sigma=error[region]
    good=(dq[region]==0)&np.isfinite(flux)&np.isfinite(sigma)&(sigma>0)
    if good.sum()<0.40*good.size:
        return None
    _,sky,scatter=sigma_clipped_stats(flux,mask=~good)
    try:
        _,detections=sources(np.where(good,flux-sky,0),~good,scatter)
    except ValueError:
        return None
    detections+=bound[:2]
    pos=detections[np.all((detections>=origin+22)&(detections<origin+SIZE-22),axis=1)]
    if len(pos)<100:
        return None
    sep=cKDTree(pos).query(pos,k=2)[0][:,1]
    return {'stars':len(pos),'blended':int(np.count_nonzero(sep<=9)),
            'close':int(np.count_nonzero(sep<=5)), 'median_neighbor_px':float(np.median(sep)),
            'sky_rate':float(sky), 'sky_scatter':float(scatter)}


def geometry(data, visits, out, record):
    wcs,shapes=[],[]
    for row in visits:
        with datamodels.open(data/row['path']) as model:
            wcs.append(model.meta.wcs)
            shapes.append(model.data.shape[::-1])
    ri=len(visits)//2
    ref=wcs[ri]
    origin=PATCH_ORIGIN
    cluster=np.array(ref.invert(*M13))
    original_distance=np.linalg.norm(origin+(SIZE-1)/2-cluster)
    bounds={FIELDS[0]:patch_bounds(origin,ref,wcs,shapes)}
    if bounds[FIELDS[0]] is None:
        raise ValueError('Original M13 patch lost coverage')
    options=[]
    with datamodels.open(data/visits[ri]['path']) as model:
        image,error,dq=np.asarray(model.data),np.asarray(model.err),np.asarray(model.dq)
        base=detect_ref(image,error,dq,bounds[FIELDS[0]][ri],origin)
        if base is None:
            raise ValueError('Original reference patch did not produce a usable catalog')
        for x in range(224,3105,576):
            for y in range(224,3105,576):
                new=np.array([x,y])
                distance=float(np.linalg.norm(new+(SIZE-1)/2-cluster))
                if np.max(np.abs(new-origin))<576 or distance<original_distance+250:
                    continue
                limits=patch_bounds(new,ref,wcs,shapes)
                if limits is None:
                    continue
                candidate=detect_ref(image,error,dq,limits[ri],new)
                if candidate is None:
                    continue
                candidate.update(origin_xy=new.tolist(),offset_px=float(np.linalg.norm(new-origin)),
                                 cluster_radius_px=distance)
                if (candidate['stars']<=0.9*base['stars'] and candidate['blended']<=0.80*base['blended']
                        and candidate['sky_rate']<base['sky_rate']):
                    options.append((candidate,limits))
    if not options:
        raise ValueError('No non-overlapping patch with substantially fewer blends')
    # Prefer fewer reference blends among outer patches whose sky is also fainter.
    chosen,limits=min(options,key=lambda row:(row[0]['blended'],row[0]['offset_px']))
    bounds[FIELDS[1]]=limits
    origins={FIELDS[0]:origin,FIELDS[1]:np.array(chosen['origin_xy'])}
    info={}
    for name,stats in zip(FIELDS,(base,chosen),strict=True):
        c=origins[name]+(SIZE-1)/2
        info[name]={**stats,'origin_xy':origins[name].tolist(),
                    'cluster_radius_px':float(np.linalg.norm(c-cluster)),
                    'center_icrs':list(map(float,ref(*c)))}
        record('m13_patch','succeeded',patch=name,visits=len(visits),**info[name])
    write_json(out/'patch_selection.json',{'reference':visits[ri]['uid'],'selected':info,
                'eligible_alternatives':[r for r,_ in options]})
    return ri,ref,wcs,origins,bounds,info


def new_catalog(frames,bounds,wcs,ref,origin,ri,record):
    frame=frames[ri]
    _,detected=sources(frame[0],frame[3],frame[4])
    detected+=bounds[ri][:2]
    positions=detected[np.all((detected>=origin+22)&(detected<origin+SIZE-22),axis=1)]
    reps,aligned=[],[]
    for j,frame in enumerate(frames):
        _,xy,actual,shift,count,residual=scene_positions(frame,bounds[j],ref,wcs[j],positions)
        aligned.append((actual,shift))
        if j in STEPS:
            reps.append((1 if len(reps)<2 else 2,to_epoch(wcs[j],ref,xy+bounds[j][:2]-shift)))
        record('dao_registration','succeeded',patch='less_crowded',step=j,matches=count,residual_px=residual)
    return positions,common_catalog(detected,positions,reps),aligned


def matched_pairs(positions,flux,trained,record):
    pools={name:pair_candidates(positions[name],flux[name],trained if name=='original' else set())
           for name in FIELDS}
    selected={name:[] for name in FIELDS}
    used={name:set() for name in FIELDS}
    for group,older in pools['original'].items():
        possible=[]
        for i,a in enumerate(older):
            for j,b in enumerate(pools['less_crowded'].get(group,[])):
                delta=abs(a['separation_px']-b['separation_px'])
                mag=np.abs(np.log(np.asarray(a['flux'])/b['flux']))
                if delta<=1 and np.max(mag)<=np.log(1.8):
                    possible.append((float(delta+mag.sum()),i,j))
        count=0
        for _,i,j in sorted(possible):
            pair=(older[i],pools['less_crowded'][group][j])
            if any(set(item['ids'])&used[name] for name,item in zip(FIELDS,pair,strict=True)):
                continue
            for name,item in zip(FIELDS,pair,strict=True):
                selected[name].append({**item,'group':group,'match_id':len(selected[name])+1})
                used[name].update(item['ids'])
            count+=1
            if count==4:
                break
    if len(selected['original'])<6:
        raise ValueError('Too few brightness- and separation-matched blends')
    record('matched_blends','succeeded',pairs=len(selected['original']),sites=selected)
    return selected


def recovery(sim,sites,labels=FIELDS):
    trials={}
    for name in labels:
        ids={(str(p['ids'][i]),str(p['ids'][1-i])):(p['match_id'],i)
             for p in sites[name] for i in (0,1)}
        with (sim/name/'cadence_injections.csv').open(newline='') as stream:
            trials[name]={(*ids[r['target_id'],r['other_id']],r['kind'],r['amplitude'],r['phase']):r
                          for r in csv.DictReader(stream)}
    a,b=(trials[name] for name in labels)
    if a.keys()!=b.keys():
        raise ValueError('Test injections are unmatched')
    output={}
    for sample in ('all','signal_in_both','quiet_eligible_in_both'):
        groups={}
        for key,x in a.items():
            y=b[key]
            if sample=='signal_in_both' and min(int(r['visits_with_signal']) for r in (x,y))==0:
                continue
            if sample=='quiet_eligible_in_both' and any(r['quiet_eligible_pair']!='True' for r in (x,y)):
                continue
            label=f'{key[2]}_{key[3]}'
            group=groups.setdefault(label,{'trials':0,'pairs':set(),
                **{name:{'amplitude_recovered':0,'correct_only':0,'other_only':0} for name in labels}})
            group['trials']+=1
            group['pairs'].add(key[0])
            for name,row in zip(labels,(x,y),strict=True):
                for key_name in group[name]:
                    group[name][key_name]+=row[key_name]=='True'
        for group in groups.values():
            group['pairs']=len(group['pairs'])
        output[sample]=groups
    return output


def residual_summary(rows):
    per_field={n:{(r['exposure'],r['match_id']):r for r in rows if r['patch']==n and r['pixels']>0}
               for n in FIELDS}
    keys=set(per_field[FIELDS[0]])&set(per_field[FIELDS[1]])
    if not keys:
        raise ValueError('No shared usable residual measurements')
    return {n:{'pair_visits':len(keys),'median_weighted_mse':float(np.median([per_field[n][key]['weighted_mse']
                                                                           for key in keys]))}
            for n in FIELDS}


def run(args,record):
    data,out,sim=args.data,args.output,args.simulation
    visits=json.loads((data/'m13-f146/manifest.json').read_text())
    check_manifest(visits,'WFI14')
    visits.sort(key=lambda r:r['utc'])
    old=json.loads((args.previous/'m13_lmc_comparison.json').read_text())
    ri,ref,wcs,origins,bounds,location=geometry(data,visits,out,record)
    frames={name:[] for name in FIELDS}
    for j,row in enumerate(visits):
        images,_=read_patches(data/row['path'],{n:bounds[n][j] for n in FIELDS})
        for name in FIELDS:
            frames[name].append(images[name])
        record('read_both_patches','succeeded',exposure=row['uid'])
    def original_log(stage,status,**details):
        record(stage,status,patch='original',**details)
    pos,extra,orig_aligned,baseline,old_ids=original_catalog(frames['original'],bounds['original'],wcs,ref,original_log)
    if len(pos)!=old['fields']['m13']['all']['sources']:
        raise ValueError('Original patch no longer matches the archived catalog')
    new_pos,new_extra,new_aligned=new_catalog(frames['less_crowded'],bounds['less_crowded'],wcs,ref,
                                                origins['less_crowded'],ri,record)
    positions={'original':pos,'less_crowded':new_pos}
    extras={'original':extra,'less_crowded':new_extra}
    aligned={'original':orig_aligned,'less_crowded':new_aligned}
    detector_neighbors=[to_epoch(ref,wcs[j],extra)-bounds['original'][j][:2]+orig_aligned[j][1]
                        for j in range(len(visits))]
    profiles,trained,truth_ids,indicators=profile_samples(frames['original'],orig_aligned,pos,detector_neighbors,
                                                        old['sites']['m13'],visits,original_log,old_ids)
    variants,truth=focus_models(profiles,trained,truth_ids,indicators,baseline,original_log)
    models=variants['focus_pooled']
    ref_flux={}
    for name in FIELDS:
        measure,_,_=measurement(frames[name][ri],bounds[name][ri],ref,wcs[ri],positions[name],
                                extras[name],models[ri])
        ref_flux[name]=measure[0]['flux_fit']
    sites=matched_pairs(positions,ref_flux,trained|truth_ids,record)
    floors,scales={},{}
    for name in FIELDS:
        isolated=cKDTree(positions[name]).query(positions[name],k=2)[0][:,1]>9
        apertures=[aperture_controls(frame,aligned[name][j][0][isolated]) for j,frame in enumerate(frames[name])]
        scales[name],floors[name]=aperture_scale(apertures,
            lambda stage,status,**details:record(stage,status,patch=name,**details))
    floor=max(*floors.values(),old['injection_floor']['1'])
    all_rows,results=[],{}
    times=np.array([datetime.fromisoformat(row['utc']).timestamp() for row in visits])
    blocks=np.ones(len(visits),dtype=int)
    for name in FIELDS:
        def log(stage,status,**details):
            record(stage,status,patch=name,**details)
        info,rows,local=measure_mode(frames[name],bounds[name],visits,wcs,ref,positions[name],extras[name],
                    aligned[name],models,truth,indicators,sites[name],'focus_pooled',scales[name],floor,out,log)
        for row in rows:
            row['patch']=name
        all_rows.extend(rows)
        results[name]=info
        folder=sim/name
        folder.mkdir(parents=True,exist_ok=True)
        with progress_run(folder/'progress.sqlite3','m13_sparse_injections') as log_sim:
            report=cadence_experiment(sites[name],local,times,blocks,{'1':floor},folder,log_sim,
                                      min_visits=MINIMUM,min_per_block=MINIMUM)
        log('injections_complete','succeeded',trials=report['trials'],sites=len(sites[name]))
    comparison=residual_summary(all_rows)
    result={'patches':location,'matched_pairs':len(sites[FIELDS[0]]),'field_quality':results,
            'heldout_residuals':comparison,'injection_floor':floor,'sites':sites}
    csv_output(out/'paired_pixel_residuals.csv',all_rows)
    write_json(out/'m13_sparse_comparison.json',result)
    write_json(sim/'paired_recovery.json',recovery(sim,sites))
    record('sparse_comparison_complete','succeeded',pairs=result['matched_pairs'],residuals=comparison,
           quality={n:results[n]['field_quality'] for n in FIELDS})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--previous',type=Path,default=Path('/previous'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--simulation',type=Path,default=Path('/simulation'))
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','m13_less_crowded_patch') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            run(args,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
