"""Benchmark one M13 epoch against equal-size controls from the two LMC patches."""

import argparse
import collections
import csv
import json
import signal
import warnings
from datetime import datetime
from hashlib import file_digest
from pathlib import Path

import numpy as np
from astropy.stats import mad_std, sigma_clipped_stats
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from expanded_photometry import MARGIN, SIZE, common_catalog, fit_block_models, sources, to_epoch
from expanded_sample import stop, write_json
from m13_sample import M13, check_manifest
from patch_comparison import (NAMES, build_catalogs, enough_core_pixels, geometry, heldout_score,
                              measurement, missing_stamp, pair_candidates, read_patches, scene_positions)
from photometry_smoke_test import photon_psf
from progress import progress_run
from real_photometry import psf_training_stars, resource_log
from validate_source import cadence_experiment, csv_output, make_cutout


FIELDS = (*NAMES,'m13')
MINIMUM = 6


def seconds(row):
    return datetime.fromisoformat(row['utc']).timestamp()


def match_times(candidates, m13):
    """Select increasing LMC dates closest to M13 elapsed times, with no replacement."""
    early = seconds(candidates[0])
    start = seconds(m13[0])
    elapsed = np.array([seconds(row)-early for row in candidates])
    target = np.array([seconds(row)-start for row in m13])
    cost = (target[:,None]-elapsed)**2
    loss = np.full(cost.shape,np.inf)
    predecessor = np.full(cost.shape,-1,dtype=int)
    loss[0,0] = 0
    for i in range(1,len(target)):
        for j in range(i,len(elapsed)):
            previous = int(np.argmin(loss[i-1,:j]))
            loss[i,j] = cost[i,j]+loss[i-1,previous]
            predecessor[i,j] = previous
    chosen = [int(np.argmin(loss[-1]))]
    for i in range(len(target)-1,0,-1):
        chosen.append(int(predecessor[i,chosen[-1]]))
    indices = chosen[::-1]
    return [candidates[i] for i in indices],[float((elapsed[i]-t)/60) for i,t in zip(indices,target,strict=True)]


def m13_catalog(data, visits, desired_count, record):
    wcs, dims = [], []
    for row in visits:
        with (data/row['path']).open('rb') as stream:
            if file_digest(stream,'sha256').hexdigest()!=row['sha256']:
                raise ValueError(f'M13 checksum mismatch for {row["uid"]}')
        with datamodels.open(data/row['path']) as model:
            wcs.append(model.meta.wcs)
            dims.append(model.data.shape[::-1])
    ref_i = len(visits)//2
    ref = wcs[ref_i]
    center = np.array(ref.invert(*M13))
    corners = np.array([[0,0],[0,SIZE-1],[SIZE-1,0],[SIZE-1,SIZE-1]])
    proposed = [(radius,np.array([dx,dy])*radius) for radius in (600,900,1200)
                for dx,dy in ((1,0),(-1,0),(0,1),(0,-1))]
    catalogs = []
    with datamodels.open(data/visits[ref_i]['path']) as model:
        image,error,dq = np.asarray(model.data),np.asarray(model.err),np.asarray(model.dq)
        for radius,shift in proposed:
            origin = np.round(center+shift-SIZE/2).astype(int)
            bounds = []
            for other,shape in zip(wcs,dims,strict=True):
                mapped = to_epoch(ref,other,corners+origin)
                low = np.floor(mapped.min(axis=0)).astype(int)-MARGIN
                high = np.ceil(mapped.max(axis=0)).astype(int)+MARGIN+1
                if np.any(low<0) or np.any(high>shape) or np.max(high-low)>680:
                    break
                bounds.append((*low.tolist(),*high.tolist()))
            if len(bounds)!=len(visits):
                continue
            left,bottom,right,top = bounds[ref_i]
            region = np.s_[bottom:top,left:right]
            pix = np.array(image[region],dtype=float)
            sig = error[region]
            mask = ((dq[region]!=0)|~np.isfinite(pix)|~np.isfinite(sig)|(sig<=0))
            _, sky, scatter = sigma_clipped_stats(pix,mask=mask)
            catalog,xy = sources(np.where(mask,0,pix-sky),mask,float(scatter))
            isolated = len(psf_training_stars(mask,catalog,xy))
            xy += [left,bottom]
            pos = xy[np.all((xy>=origin+22)&(xy<origin+SIZE-22),axis=1)]
            if len(pos) and isolated>=12:
                catalogs.append((abs(np.log(len(pos)/desired_count)),radius,origin,bounds,xy,pos,isolated))
    if not catalogs:
        raise ValueError('No offset M13 patch with enough reference stars for pooled PSF training')
    _,radius,origin,bounds,detections,pos,isolated = min(catalogs,key=lambda row:row[0])
    record('m13_patch','succeeded',origin_xy=origin.tolist(),radius_px=radius,reference_uid=visits[ref_i]['uid'],
           stars=len(pos),reference_training_candidates=isolated,
           center_icrs=list(map(float,ref(*(origin+(SIZE-1)/2)))))
    def log(stage,status,**details):
        record(stage,status,field='m13',**details)
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        pooled, reps = fit_block_models(data,visits,bounds,wcs,ref,pos,log,block_ids=(1,))
    for notice in notices:
        log('m13_psf_training_warning','succeeded',message=str(notice.message))
    # Match detections across two disjoint sets of training exposures within this single epoch.
    catalog = common_catalog(detections,pos,[(1 if i<2 else 2,xy) for i,(_,xy) in enumerate(reps)])
    trained = set()
    for j in np.linspace(0,len(visits)-1,4,dtype=int):
        frames,_=read_patches(data/visits[j]['path'],{'m13':bounds[j]})
        frame=frames['m13']
        detected,xy,actual,_,_,_=scene_positions(frame,bounds[j],ref,wcs[j],pos)
        isolated=psf_training_stars(frame[3],detected,xy)
        bright=isolated[np.argsort(np.asarray(detected['flux'])[isolated])[::-1]][:35]
        if len(bright)>=6:
            dist,index=cKDTree(actual).query(xy[bright])
            trained.update(index[dist<0.75].tolist())
    record('m13_catalog','succeeded',stars=len(pos),neighbors=len(catalog),training_excluded=len(trained))
    return ref_i,ref,wcs,bounds,pos,catalog,pooled[1],trained


def triples(positions,ref_flux,trained,record):
    pool = {n:pair_candidates(positions[n],ref_flux[n],trained[n]) for n in FIELDS}
    selected = {n:[] for n in FIELDS}
    used = {n:set() for n in FIELDS}
    for group, anchors in pool['m13'].items():
        combos = []
        for anchor in anchors:
            best = []
            for field in NAMES:
                allowed = []
                for candidate in pool[field].get(group,[]):
                    separation = abs(anchor['separation_px']-candidate['separation_px'])
                    brightness = np.abs(np.log(np.asarray(anchor['flux'])/candidate['flux']))
                    if separation<=1 and np.max(brightness)<=np.log(1.8):
                        allowed.append((float(separation+brightness.sum()),candidate))
                best.append(sorted(allowed,key=lambda item:item[0])[:3])
            for ca,a in best[0]:
                for cb,b in best[1]:
                    combos.append((ca+cb, (a,b,anchor)))
        count=0
        for _,combo in sorted(combos,key=lambda row:row[0]):
            if any(set(item['ids'])&used[n] for n,item in zip(FIELDS,combo,strict=True)):
                continue
            for n,item in zip(FIELDS,combo,strict=True):
                selected[n].append({**item,'group':group,'match_id':len(selected[n])+1})
                used[n].update(item['ids'])
            count+=1
            if count==4:
                break
    if len(selected['m13'])<6:
        raise ValueError('Too few comparable blends for matched injection recovery')
    record('match_m13_lmc_blends','succeeded',sites=selected,triples=len(selected['m13']))
    return selected


def aperture_controls(frame, centers):
    image,error,_,mask,_ = frame
    values = np.full(len(centers),np.nan)
    height,width = image.shape
    for i,(x,y) in enumerate(centers):
        ix,iy = np.round([x,y]).astype(int)
        if not (9<=ix<width-9 and 9<=iy<height-9):
            continue
        yy,xx = np.mgrid[iy-9:iy+10,ix-9:ix+10]
        rad = (xx-x)**2+(yy-y)**2
        core = rad<=4.5**2
        good = ~mask[yy,xx]
        annulus = good&(rad>=6**2)&(rad<=9**2)
        if not np.all(good[core]) or annulus.sum()<35:
            continue
        sky = np.median(image[yy[annulus],xx[annulus]])
        rate = np.sum(image[yy[core],xx[core]]-sky)
        sigma = np.sqrt(np.sum(error[yy[core],xx[core]]**2))
        if rate>10*sigma:
            values[i]=rate
    return values


def aperture_scale(apertures,record):
    apertures = np.asarray(apertures).T
    stable = np.isfinite(apertures).sum(axis=1)>=MINIMUM
    if stable.sum()<8:
        raise ValueError('Too few isolated calibration stars')
    stars = apertures[stable]
    ratios = stars/np.nanmedian(stars,axis=1)[:,None]
    count = np.isfinite(ratios).sum(axis=0)
    scale = np.nanmedian(ratios,axis=0)
    if np.any(count<5) or not np.all(np.isfinite(scale)&(scale>0)):
        raise ValueError('A visit has too few calibrated comparison stars')
    floor = max(0.02,float(mad_std((ratios/scale).ravel(),ignore_nan=True)))
    record('photometric_calibration','succeeded',controls=int(stable.sum()),minimum_controls_per_visit=int(count.min()),
           scale=scale.tolist(),floor=floor,method='isolated aperture')
    return scale,floor


def calibration(epochs,apertures,record):
    fit = [row[0] for row in epochs]
    dq = np.array([row[1] for row in epochs]).T
    flux,error,residual,flags = (np.array([r[key] for r in fit]).T for key in
                                ('flux_fit','flux_err','reduced_chi2','flags'))
    clean = ((flags==0)&(dq==0)&np.isfinite(residual)&np.isfinite(flux)&np.isfinite(error)
             &(flux>0)&(error>0))
    valid = clean&(residual<15)
    scale,floor=aperture_scale(apertures,record)
    return scale,floor,valid


def quality_summary(valid,pos):
    dist = cKDTree(pos).query(pos,k=2)[0][:,1]
    output = {}
    for name,mask in (('all',dist>0),('blended',dist<=9),('crowded',dist<=5),('isolated',dist>9)):
        n = int(mask.sum())
        subset = valid[mask]
        output[name] = {'sources':n,'eligible':int(np.sum(subset.sum(axis=1)>=MINIMUM)),
                        'valid_star_visits':int(subset.sum()),'star_visits':int(subset.size)}
    return output


def residual_summary(rows):
    by_field = {n:{(r['step'],r['match_id']):r for r in rows if r['field']==n and r['pixels']>0}
                for n in FIELDS}
    keys = set.intersection(*(set(field) for field in by_field.values()))
    return {name:{'pair_visits':len(keys),'pixels':sum(table[key]['pixels'] for key in keys),
                  'median_weighted_mse':float(np.median([table[key]['heldout_mse'] for key in keys]))}
            for name,table in by_field.items()}


def summarize_injections(sim,sites):
    tables = {}
    for n in FIELDS:
        lookup = {(str(p['ids'][i]),str(p['ids'][1-i])):(p['match_id'],i) for p in sites[n] for i in (0,1)}
        with (sim/n/'cadence_injections.csv').open(newline='') as reader:
            table = {}
            for row in csv.DictReader(reader):
                key = (*lookup[row['target_id'],row['other_id']],row['kind'],row['amplitude'],row['phase'])
                table[key] = row
        tables[n]=table
    keys=tables['m13'].keys()
    if any(table.keys()!=keys for table in tables.values()):
        raise ValueError('Injection trial keys differ')
    groups={}
    for sample in ('all','signal_in_all','quiet_eligible_in_all'):
        groups[sample]={}
        for key in keys:
            values = [tables[n][key] for n in FIELDS]
            if sample=='signal_in_all' and any(int(r['visits_with_signal'])==0 for r in values):
                continue
            if sample=='quiet_eligible_in_all' and any(r['quiet_eligible_pair']!='True' for r in values):
                continue
            group=groups[sample].setdefault(f'{key[2]}_{key[3]}',{'trials':0,'sites':set(),
                      **{n:{'correct_only':0,'amplitude_recovered':0,'other_only':0} for n in FIELDS}})
            group['trials']+=1
            group['sites'].add(key[0])
            for n,row in zip(FIELDS,values,strict=True):
                for label in group[n]:
                    group[n][label]+=row[label]=='True'
        for group in groups[sample].values():
            group['sites']=len(group['sites'])
    return groups


def run(args,record):
    data,out,sim=args.data,args.output,args.simulation
    m13=json.loads((data/'m13-f146/manifest.json').read_text())
    check_manifest(m13,'WFI14')
    m13.sort(key=seconds)
    m13=[{**row,'block':1} for row in m13]
    lmc=json.loads((data/'lmc-sample/manifest.json').read_text())+json.loads((data/'lmc-holdout/manifest.json').read_text())
    control,offsets=match_times(sorted((row for row in lmc if row['block']==2),key=seconds),m13)
    write_json(out/'matched_cadence.json',{'m13':m13,'lmc':control,'offset_minutes_lmc_minus_m13':offsets})
    record('match_lmc_cadence','succeeded',lmc_visits=[r['visit'] for r in control],offset_minutes=offsets)
    ri,ref,wcs,origins,bounds=geometry(data,lmc,record)
    positions,neighbors,psfs,training=build_catalogs(data,lmc,ri,ref,wcs,origins,bounds,record)
    desired=np.mean([len(positions[n]) for n in NAMES])
    mi,mref,mwcs,mbounds,mpos,mneighbors,mpsf,mtrained=m13_catalog(data,m13,desired,record)
    oldframes,_=read_patches(data/lmc[ri]['path'],{n:bounds[n][ri] for n in NAMES})
    newframes,_=read_patches(data/m13[mi]['path'],{'m13':mbounds[mi]})
    ref_flux={n:measurement(oldframes[n],bounds[n][ri],ref,wcs[ri],positions[n],neighbors[n],
                            psfs[2])[0][0]['flux_fit'] for n in NAMES}
    ref_flux['m13']=measurement(newframes['m13'],mbounds[mi],mref,mwcs[mi],mpos,mneighbors,mpsf)[0][0]['flux_fit']
    positions['m13']=mpos
    neighbors['m13']=mneighbors
    sites=triples(positions,ref_flux,{'original':training,'comparison':set(),'m13':mtrained},record)
    selected={row['visit']:i for i,row in enumerate(lmc)}
    epochs={n:[] for n in FIELDS}
    raw={n:[[] for _ in sites[n]] for n in FIELDS}
    isolated={n:cKDTree(positions[n]).query(positions[n],k=2)[0][:,1]>9 for n in FIELDS}
    apertures={n:[] for n in FIELDS}
    diagnostics=[]
    models={'original':psfs[2],'comparison':psfs[2],'m13':mpsf}
    injection={n:photon_psf(model) for n,model in models.items()}
    for j,(a,b) in enumerate(zip(control,m13,strict=True)):
        index=selected[a['visit']]
        oldbounds={n:bounds[n][index] for n in NAMES}
        frames,lmc_exposure=read_patches(data/a['path'],oldbounds)
        frames2,m13_exposure=read_patches(data/b['path'],{'m13':mbounds[j]})
        frames.update(frames2)
        record('compare_epoch_slot','started',step=j+1,lmc=a['visit'],m13=b['uid'])
        for name in FIELDS:
            frame=frames[name]
            bound,reference,model,exposure,uid=(mbounds[j],mref,mwcs[j],m13_exposure,b['uid']) if name=='m13' else (
                oldbounds[name],ref,wcs[index],lmc_exposure,a['visit'])
            measured,xy,nearby=measurement(frame,bound,reference,model,positions[name],neighbors[name],models[name])
            epochs[name].append(measured)
            apertures[name].append(aperture_controls(frame,xy[isolated[name]]))
            for k,site in enumerate(sites[name]):
                pair=np.array(site['ids'])-1
                catalog=np.vstack((xy[pair],np.delete(xy,pair,axis=0)))
                pixels,score=0,None
                local=missing_stamp(exposure)
                if enough_core_pixels(frame[3],xy[pair]):
                    try:
                        fitted=make_cutout(frame,catalog,nearby,models[name],injection[name],1,exposure,j,folds=True)
                        score,pixels=heldout_score(fitted)
                        local=fitted
                    except np.linalg.LinAlgError:
                        pass
                raw[name][k].append(local)
                diagnostics.append({'field':name,'step':j,'uid':uid,'match_id':site['match_id'],
                                    'pixels':pixels,'heldout_mse':score})
        record('compare_epoch_slot','succeeded',step=j+1,lmc=a['visit'],m13=b['uid'])
        print(f'{j+1}/12 slots compared across M13 and the LMC patches',flush=True)
    floors,quality={},{ }
    for name in FIELDS:
        scale,floor,valid=calibration(epochs[name],apertures[name],
                                      lambda stage,status,**details:record(stage,status,field=name,**details))
        floors[name]=floor
        quality[name]=quality_summary(valid,positions[name])
        for pair in raw[name]:
            for s,f in zip(pair,scale,strict=True):
                s['flux']/=f
                s['error']/=f
                s['normalized_electrons_per_rate']*=f
            measured=[s['flux'] for s in pair if np.all(np.isfinite(s['flux']))]
            fallback=np.median(measured,axis=0) if measured else np.ones(2)
            for s in pair:
                if not np.all(np.isfinite(s['flux'])):
                    s['flux']=fallback.copy()
    adopted={'1':max(floors.values())}
    for name in FIELDS:
        folder=sim/name
        folder.mkdir(parents=True,exist_ok=True)
        actual=m13 if name=='m13' else control
        with progress_run(folder/'progress.sqlite3','m13_lmc_cadence_injections') as simulation_log:
            report=cadence_experiment(sites[name],raw[name],np.array(list(map(seconds,actual))),
                 np.ones(len(actual),dtype=int),adopted,folder,simulation_log,
                 min_visits=MINIMUM,min_per_block=MINIMUM)
        record('injections_complete','succeeded',field=name,sites=len(sites[name]),trials=report['trials'])
    write_json(sim/'comparative_recovery.json',summarize_injections(sim,sites))
    csv_output(out/'heldout_pixel_residuals.csv',diagnostics)
    results={'fields':quality,'heldout_residuals':residual_summary(diagnostics),'sites':sites,
             'scatter_floors':floors,'injection_floor':adopted,'cadence_offset_minutes':offsets}
    write_json(out/'m13_lmc_comparison.json',results)
    record('write_m13_lmc_comparison','succeeded',quality=quality,heldout=results['heldout_residuals'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--simulation',type=Path,default=Path('/simulation'))
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','m13_lmc_comparison') as record:
        with resource_log(args.output/'analysis_resources.csv',working_set_guard=True) as metrics:
            run(args,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
