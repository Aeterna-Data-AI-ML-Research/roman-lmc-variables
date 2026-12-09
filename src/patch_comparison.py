"""Compare two disjoint WFI09 patches with the same 45 visits and pooled PSFs."""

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

from crowded_psf import fit_crowded_scene
from expanded_photometry import (MARGIN, REFERENCE_VISIT, SIZE, common_catalog, fit_block_models,
                                 screen, sources, to_epoch)
from expanded_sample import stop, write_json
from holdout_sample import validate_selection
from photometry_smoke_test import photon_psf
from progress import progress_run
from real_photometry import align, footprints, psf_training_stars, resource_log
from validate_source import GAIN, cadence_experiment, csv_output, make_cutout


NAMES = ('original', 'comparison')
BINS = ((2, 4), (4, 6), (6, 9))
ALTERNATIVES = ((1088, 512), (512, 1088), (1088, 1088), (1664, 512))


def geometry(data, visits, record):
    wcs, shapes = [], []
    for row in visits:
        with datamodels.open(data/row['path']) as model:
            wcs.append(model.meta.wcs)
            shapes.append(model.data.shape)
    i = next(i for i,row in enumerate(visits) if row['visit'] == REFERENCE_VISIT)
    reference = wcs[i]
    corner = np.array([[0,0],[0,SIZE-1],[SIZE-1,0],[SIZE-1,SIZE-1]])
    origins, bounds = {}, {}
    for name, proposed in zip(NAMES, (((512,512),), ALTERNATIVES), strict=True):
        for origin in proposed:
            limits = []
            for model,(height,width) in zip(wcs,shapes,strict=True):
                xy = to_epoch(reference, model, corner+origin)
                if not np.all(np.isfinite(xy)):
                    break
                low = np.floor(xy.min(axis=0)).astype(int)-MARGIN
                high = np.ceil(xy.max(axis=0)).astype(int)+MARGIN+1
                if np.any(low<0) or np.any(high>[width,height]) or np.max(high-low)>680:
                    break
                limits.append((*low.tolist(),*high.tolist()))
            if len(limits)==len(visits):
                origins[name], bounds[name] = np.array(origin),limits
                break
        else:
            raise ValueError(f'No common full footprint for the {name} patch')
        record('common_patch', 'succeeded', patch=name, origin_xy=origins[name].tolist(),
               center_icrs=list(map(float,reference(*(origins[name]+(SIZE-1)/2)))),
               bounds=bounds[name], visits=len(visits))
    if not np.any(np.abs(origins[NAMES[0]]-origins[NAMES[1]])>=SIZE):
        raise ValueError('The two reference footprints overlap')
    return i,reference,wcs,origins,bounds


def read_patches(path, limits):
    frames = {}
    with datamodels.open(path) as model:
        exposure = float(model.meta.exposure.effective_exposure_time)
        for name,(left,bottom,right,top) in limits.items():
            patch = np.s_[bottom:top,left:right]
            image = np.array(model.data[patch],dtype=float)
            error = np.array(model.err[patch],dtype=float)
            dq = np.array(model.dq[patch])
            mask = (dq!=0)|~np.isfinite(image)|~np.isfinite(error)|(error<=0)
            _,sky,scatter = sigma_clipped_stats(image,mask=mask)
            frames[name] = (np.where(mask,0,image-sky),error,dq,mask,float(scatter))
    return frames,exposure


def scene_positions(frame, bound, reference, wcs, positions):
    image,_,_,mask,scatter = frame
    catalog, xy = sources(image,mask,scatter)
    base = np.array(bound[:2])
    predicted = to_epoch(reference,wcs,positions)-base
    shift,matches,residual = align(predicted,catalog,xy)
    return catalog, xy, predicted+shift, shift, matches,residual


def build_catalogs(data, visits, i, reference, wcs, origins,bounds,record):
    frames,_ = read_patches(data/visits[i]['path'],{n:bounds[n][i] for n in NAMES})
    detections, positions = {}, {}
    for name in NAMES:
        image,_,_,mask,scatter = frames[name]
        _, xy = sources(image,mask,scatter)
        xy += bounds[name][i][:2]
        detections[name] = xy
        origin = origins[name]
        positions[name] = xy[np.all((xy>=origin+22)&(xy<origin+SIZE-22),axis=1)]
    old = bounds['original'][:33]
    psfs, representatives = fit_block_models(data,visits[:33],old,wcs[:33],reference,
                                            positions['original'],record)
    alternative = []
    training = set()
    for b in (1,2):
        indices = np.flatnonzero([v['block']==b for v in visits[:33]])
        for j in indices[np.linspace(0,len(indices)-1,4,dtype=int)]:
            frames_j,_ = read_patches(data/visits[j]['path'],{n:bounds[n][j] for n in NAMES})
            for name in NAMES:
                frame = frames_j[name]
                bound = bounds[name][j]
                catalog,xy,actual,shift,_,_ = scene_positions(frame,bound,reference,wcs[j],positions[name])
                if name=='comparison':
                    alternative.append((b,to_epoch(wcs[j],reference,xy+bound[:2]-shift)))
                else:
                    isolated = psf_training_stars(frame[3],catalog,xy)
                    bright = isolated[np.argsort(np.asarray(catalog['flux'])[isolated])[::-1]][:35]
                    if len(bright)>=6:
                        distance,index = cKDTree(actual).query(xy[bright])
                        training.update(index[distance<0.75].tolist())
    reps = {'original':representatives,'comparison':alternative}
    neighbors = {n:common_catalog(detections[n],positions[n],reps[n]) for n in NAMES}
    for n in NAMES:
        record('field_catalog','succeeded',patch=n,stars=len(positions[n]),nuisance=len(neighbors[n]),
               training_excluded=len(training) if n=='original' else 0)
    return positions,neighbors,psfs,training


def measurement(frame,bound,reference,wcs,positions,neighbors,psf):
    _,_,xy,shift,matches,residual = scene_positions(frame,bound,reference,wcs,positions)
    image,error,dq,mask,_ = frame
    extra = to_epoch(reference,wcs,neighbors)-bound[:2]+shift
    keep = np.all((extra>=-8)&(extra<np.array(image.shape[::-1])+8),axis=1)
    fitted,diag = fit_crowded_scene(image,error,mask,psf,xy,extra[keep])
    diag.update(offset_xy=shift.tolist(),astrometric_matches=matches,residual_px=residual)
    epoch = (fitted,footprints(dq,xy),xy+bound[:2],diag)
    return epoch,xy,extra


def pair_candidates(positions,ref_flux,excluded):
    distance,index = cKDTree(positions).query(positions,k=2)
    pairs = set(tuple(sorted((i,int(j)))) for i,j in enumerate(index[:,1]) if 2<=distance[i,1]<9)
    pool = {}
    for ids in sorted(pairs):
        if any(i in excluded for i in ids):
            continue
        ordered = np.asarray(ids)[np.argsort(ref_flux[list(ids)])[::-1]]
        flux = ref_flux[ordered]
        if not np.all(np.isfinite(flux)&(flux>12)):
            continue
        ratio = flux[0]/flux[1]
        label = 'similar' if ratio<1.7 else 'unequal' if 2.5<=ratio<=7 else None
        if label is None:
            continue
        sep = np.linalg.norm(np.diff(positions[ordered],axis=0))
        l,h = next((l,h) for l,h in BINS if l<=sep<h)
        pool.setdefault(f'{l}-{h}px_{label}',[]).append({
            'ids':tuple(int(i)+1 for i in ordered), 'separation_px':float(sep),
            'neighbor_to_target_flux':float(flux[1]/flux[0]),'flux':flux.tolist(),
            'xy':positions[ordered].mean(axis=0).tolist()})
    return pool


def match_pairs(positions,reference,training,record):
    pools = {n:pair_candidates(positions[n],reference[n],training if n=='original' else set())
             for n in NAMES}
    sites = {n:[] for n in NAMES}
    used = {n:set() for n in NAMES}
    for group,left in pools['original'].items():
        potential = []
        for i,a in enumerate(left):
            for j,b in enumerate(pools['comparison'].get(group,[])):
                delta = abs(a['separation_px']-b['separation_px'])
                brightness = np.abs(np.log(np.asarray(a['flux'])/b['flux']))
                if delta<=1 and np.max(brightness)<=np.log(1.5):
                    potential.append((float(delta+brightness.sum()),i,j))
        count = 0
        for _,i,j in sorted(potential):
            pair = (left[i],pools['comparison'][group][j])
            if any(set(p['ids']) & used[n] for n,p in zip(NAMES,pair,strict=True)):
                continue
            for name,p in zip(NAMES,pair,strict=True):
                sites[name].append({**p,'group':group,'match_id':len(sites[name])+1})
                used[name].update(p['ids'])
            count += 1
            if count==4:
                break
    if len(sites['original'])<6:
        raise ValueError('Too few matched blends at similar separation and brightness')
    record('match_blends','succeeded',pairs=len(sites['original']),sites=sites)
    return sites


def heldout_score(stamp):
    total, n = 0.0,0
    for normal,rhs,target,nuisance,coef,data in stamp.pop('folds'):
        flux = np.linalg.solve(normal,rhs)
        prediction = target @ flux + nuisance @ (coef[:,0]-coef[:,1:] @ flux)
        total += float(np.sum((data-prediction)**2))
        n += len(data)
    return total/n,n


def enough_core_pixels(mask, centers):
    for x,y in centers:
        ix,iy = np.round([x,y]).astype(int)
        yy,xx = np.mgrid[iy-5:iy+6,ix-5:ix+6]
        core = (xx-x)**2+(yy-y)**2<=4**2
        if np.count_nonzero(~mask[yy,xx]&core)<10:
            return False
    return True


def missing_stamp(exposure):
    return {'flux':np.full(2,np.nan),'error':np.ones(2),'pixel_chi2':np.full(2,np.inf),
            'dq':np.ones(2,dtype=np.uint32),'influence':np.zeros((2,0)),
            'profiles':np.zeros((2,0)),'normalized_electrons_per_rate':GAIN*exposure}


def field_metrics(results,positions,blocks):
    distances = cKDTree(positions).query(positions,k=2)[0][:,1]
    result = {}
    for label, mask in (('all',distances>0),('crowded',distances<=5),('blended',distances<=9),
                        ('isolated',distances>9)):
        selected = results['usable'][mask]
        eligible = results['eligible'][mask]
        result[label] = {'sources':int(mask.sum()), 'eligible':int(eligible.sum()),
                         'usable_star_visits':int(selected.sum()),'star_visits':int(selected.size),
                         'eligible_fraction':float(np.mean(eligible)),
                         'usable_fraction':float(np.mean(selected)),
                         'usable_by_block':{str(b):float(np.mean(selected[:,blocks==b])) for b in (1,2)}}
    return result


def residual_metrics(rows):
    valid = {n:{(r['visit'],r['match_id']) for r in rows
                if r['patch']==n and r['test_pixels']>0} for n in NAMES}
    common = set.intersection(*(valid[n] for n in NAMES))
    results = {}
    for name in NAMES:
        results[name] = {}
        for b in (0,1,2):
            use = [r for r in rows if r['patch']==name and (r['visit'],r['match_id']) in common
                   and (b==0 or r['block']==b)]
            results[name][str(b)] = {'median_weighted_pixel_mse':float(np.median([r['heldout_mse'] for r in use])),
                'pair_visits':len(use),'pixels':sum(r['test_pixels'] for r in use)}
    return results


def boolean(row,key):
    return row[key]=='True'


def compare_injections(simulation,sites):
    groups = {}
    tables = []
    for name in NAMES:
        by_pair = {(str(s['ids'][star]),str(s['ids'][1-star])):(s['match_id'],star)
                   for s in sites[name] for star in (0,1)}
        with (simulation/name/'cadence_injections.csv').open(newline='') as stream:
            table = {}
            for r in csv.DictReader(stream):
                pair,star = by_pair[(r['target_id'],r['other_id'])]
                key = (pair,star,r['kind'],r['amplitude'],r['phase'])
                table[key] = r
        tables.append(table)
    a,b = tables
    if a.keys()!=b.keys():
        raise ValueError('The two fields have different injection trials')
    for sample in ('all','signal_in_both','quiet_eligible_in_both'):
        groups[sample] = {}
        for key in a:
            x,y=a[key],b[key]
            if sample=='signal_in_both' and min(int(x['visits_with_signal']),int(y['visits_with_signal']))==0:
                continue
            if sample=='quiet_eligible_in_both' and not all(boolean(r,'quiet_eligible_pair') for r in (x,y)):
                continue
            group = groups[sample].setdefault(f'{key[2]}_{key[3]}',{'trials':0,'matched_sites':set(),
                    **{n:{'amplitude_recovered':0,'correct_only':0,'wrong_only':0,'missed_by_cadence':0} for n in NAMES}})
            group['trials'] += 1
            group['matched_sites'].add(key[0])
            for n,r in zip(NAMES,(x,y),strict=True):
                group[n]['amplitude_recovered'] += boolean(r,'amplitude_recovered')
                group[n]['correct_only'] += boolean(r,'correct_only')
                group[n]['wrong_only'] += boolean(r,'other_only')
                group[n]['missed_by_cadence'] += int(r['visits_with_signal'])==0
        for group in groups[sample].values():
            group['matched_sites'] = sorted(group['matched_sites'])
    return groups


def run(args,record):
    data,out,sim = args.data,args.output,args.simulation
    original = json.loads((data/'lmc-sample/manifest.json').read_text())
    holdout = json.loads((data/'lmc-holdout/manifest.json').read_text())
    validate_selection(holdout,original)
    visits = original+holdout
    ri,ref,wcs,origins,bounds = geometry(data,visits,record)
    positions,neighbors,psfs,trained = build_catalogs(data,visits,ri,ref,wcs,origins,bounds,record)
    alt = {b:photon_psf(psf) for b,psf in psfs.items()}
    frames,_ = read_patches(data/visits[ri]['path'],{n:bounds[n][ri] for n in NAMES})
    reference = {n:measurement(frames[n],bounds[n][ri],ref,wcs[ri],positions[n],neighbors[n],
                               psfs[visits[ri]['block']])[0][0]['flux_fit'] for n in NAMES}
    sites = match_pairs(positions,reference,trained,record)
    epochs,raw = {n:[] for n in NAMES},{n:[[] for _ in sites[n]] for n in NAMES}
    residual_rows = []
    for j,row in enumerate(visits):
        record('paired_visit','started',visit=row['visit'],block=row['block'])
        limits = {n:bounds[n][j] for n in NAMES}
        frames,exposure = read_patches(data/row['path'],limits)
        skipped = {}
        for name in NAMES:
            skipped[name] = 0
            model = psfs[row['block']]
            epoch,positions_j,nuisance = measurement(frames[name],limits[name],ref,wcs[j],
                                                      positions[name],neighbors[name],model)
            epochs[name].append(epoch)
            for k,site in enumerate(sites[name]):
                pair = np.array(site['ids'])-1
                catalog = np.vstack((positions_j[pair],np.delete(positions_j,pair,axis=0)))
                if enough_core_pixels(frames[name][3],positions_j[pair]):
                    try:
                        s = make_cutout(frames[name],catalog,nuisance,model,alt[row['block']],1,
                                        exposure,j,folds=True)
                        score,pixels = heldout_score(s)
                    except np.linalg.LinAlgError:
                        score,pixels,s = None,0,missing_stamp(exposure)
                else:
                    score,pixels,s = None,0,missing_stamp(exposure)
                skipped[name] += pixels==0
                raw[name][k].append(s)
                residual_rows.append({'visit':row['visit'],'block':row['block'],'patch':name,
                                      'match_id':site['match_id'],'heldout_mse':score,'test_pixels':pixels})
        record('paired_visit','succeeded',visit=row['visit'],block=row['block'],pairs=len(sites['original']),
               missing_local_stamps=skipped)
        print(f'{j+1}/45 visits compared',flush=True)
    results = {}
    for name in NAMES:
        def field_log(stage,status,**details):
            record(stage,status,patch=name,**details)
        results[name] = screen(epochs[name],visits,positions[name],field_log)
    blocks = np.array([r['block'] for r in visits])
    floors = {str(b):max(results[n]['floors'][b] for n in NAMES) for b in (1,2)}
    for name in NAMES:
        # A scale change multiplies weighted PSF columns. Flux and covariance transform
        # together, while the weighted pixel residuals and the injection transfer stay fixed.
        for pair in raw[name]:
            for s,scale in zip(pair,results[name]['scale'],strict=True):
                if not np.isfinite(scale) or scale<=0:
                    raise ValueError(f'Uncalibrated injection visit in {name}')
                s['flux'] /= scale
                s['error'] /= scale
                s['normalized_electrons_per_rate'] *= scale
            for b in (1,2):
                subset = [s for s,block in zip(pair,blocks,strict=True) if block==b]
                measured = [s['flux'] for s in subset if np.all(np.isfinite(s['flux']))]
                fallback = np.median(measured,axis=0) if measured else np.ones(2)
                for s in subset:
                    if not np.all(np.isfinite(s['flux'])):
                        s['flux'] = fallback.copy()
    times = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in visits])
    chronology = np.argsort(times)
    for name in NAMES:
        loc = sim/name
        loc.mkdir(parents=True,exist_ok=True)
        with progress_run(loc/'progress.sqlite3','patch_cadence_injections') as simulation_log:
            ordered = [[pair[i] for i in chronology] for pair in raw[name]]
            report = cadence_experiment(sites[name],ordered,times[chronology],blocks[chronology],
                                        floors,loc,simulation_log)
        record('patch_injection_complete','succeeded',patch=name,sites=len(sites[name]),trials=report['trials'])
    comparisons = compare_injections(sim,sites)
    write_json(sim/'paired_recovery.json',comparisons)
    csv_output(out/'heldout_residuals.csv',residual_rows)
    result = {'visits':len(visits),'matched_pairs':len(sites['original']),'origins':
               {n:origins[n].tolist() for n in NAMES},'field_quality':{n:field_metrics(results[n],positions[n],blocks) for n in NAMES},
               'heldout_residuals':residual_metrics(residual_rows),'injection_floors':floors,'sites':sites}
    write_json(out/'patch_comparison.json',result)
    record('write_patch_comparison','succeeded',visits=len(visits),pairs=len(sites['original']),
           quality=result['field_quality'],residuals=result['heldout_residuals'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--simulation',type=Path,default=Path('/simulation'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','lmc_45_patch_comparison') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as resource:
            run(args,record)
        record('resource_monitor','succeeded',**resource)


if __name__=='__main__':
    main()
