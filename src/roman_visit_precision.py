"""Measure per-visit noise on development stars and a fresh Roman detector patch."""

import argparse
import json
from pathlib import Path
import signal

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import REFERENCE_VISIT, existing_products, sha
import roman_dense_photometry as dense
from validate_source import csv_output

TARGET = .007
STARS = 8
METHODS = ('joint_median', 'joint_weighted', 'aperture_3p5_weighted', 'aperture_5p0_weighted')


def mad(values):
    return float(1.4826 * np.median(abs(values - np.median(values))))


def aperture_geometry(shape, center, radius):
    x,y = center
    ix,iy = np.rint(center).astype(int)
    if not (11 <= ix < shape[1]-11 and 11 <= iy < shape[0]-11):
        return None
    region = np.s_[iy-10:iy+11,ix-10:ix+11]
    yy,xx = np.mgrid[region]
    dx,dy = xx-x,yy-y
    distance = np.hypot(dx,dy)
    # Fractional aperture pixels follow subpixel pointing without resampling data.
    offsets = (np.arange(5)+.5)/5-.5
    area = (np.hypot(dx[...,None,None]+offsets[:,None],dy[...,None,None]+offsets)
            <= radius).mean(axis=(-1,-2))
    return region,xx,yy,distance,area


def aperture_weights(frame, center, radius, *, sky_exclude=None, allow_masked_wings=False):
    image, error, _, mask, _ = frame
    stamp = aperture_geometry(image.shape,center,radius)
    if stamp is None:
        return None
    x,y = center
    region,xx,yy,distance,area = stamp
    dx,dy = xx-x,yy-y
    annulus = (distance >= 7) & (distance <= 10) & ~mask[region]
    if sky_exclude is not None:
        annulus &= ~sky_exclude
    pixels = image[region]
    flagged = mask[region] & (area>0)
    if flagged.any():
        if not allow_masked_wings or (distance[flagged]<=1.75).any() or area[flagged].sum()>.10*area.sum():
            return None
        area[flagged] = 0.
    if annulus.sum()<30:
        return None
    sky = pixels[annulus]
    annulus &= abs(pixels - np.median(sky)) <= 4*max(mad(sky),1e-10)
    if annulus.sum()<25:
        return None
    design = np.stack((np.ones_like(dx),dx/10,dy/10),axis=-1)
    sigma = error[region]
    sky_operator = np.linalg.pinv(design[annulus]/sigma[annulus,None])/sigma[annulus]
    weights = area.copy()
    weights[annulus] = -(area[...,None]*design).sum(axis=(0,1)) @ sky_operator
    return region,xx,yy,area,weights,annulus


def aperture(frame, center, model, radius, *, sky_exclude=None, diagnostics=None,
             retain_signed_flux=False):
    image,error,_,_,_ = frame
    operator = aperture_weights(frame,center,radius,sky_exclude=sky_exclude)
    if operator is None:
        return np.full(3,np.nan)
    region,xx,yy,area,weights,annulus = operator
    x,y = center
    pixels,sigma = image[region],error[region]
    use = weights!=0
    flux = weights[use] @ pixels[use]
    if diagnostics is not None:
        active = area>0
        gross = float(area[active] @ pixels[active])
        diagnostics.update(gross_flux=gross, sky_subtraction=gross-float(flux),
                           aperture_area=float(area.sum()),sky_samples=int(annulus.sum()))
    truth = np.maximum(model.evaluate(xx,yy,1.,x,y),0.)
    total = truth.sum()
    if (flux <= 0 and not retain_signed_flux) or total <= 0 or not np.isfinite(flux):
        return np.full(3,np.nan)
    return np.array([flux,np.linalg.norm(weights[use]*sigma[use]),np.sum(weights*truth)/total])


def fluxes(data, rows, ref, name, coordinates, ids, neighbors, wanted, psf, truth, record):
    output = np.full((3,len(rows),len(ids),3),np.nan)
    for i,row in enumerate(rows):
        frame,wcs,bounds,_ = dense.load_patch(data/row['cutout'],name)
        centers,cat,_,matches,_ = dense.geometry(frame,bounds,ref,wcs,coordinates,ids)
        for j in wanted:
            output[0,i,j] = dense.fit_rate(frame,centers[j],cat[neighbors[j]],psf,truth,i)
            output[1,i,j] = aperture(frame,centers[j],truth,3.5)
            output[2,i,j] = aperture(frame,centers[j],truth,5.)
        record('measure_native_flux','succeeded',patch=name,visit=row['visit'],matches=int(matches),
               valid_estimates=[int(np.isfinite(arm[i,:,0]).sum()) for arm in output])
    return output


def differential(raw, calibrators, train, weighted):
    values, errors, transfer = np.moveaxis(raw,-1,0)
    ensemble = values[:,calibrators]
    on_train = ensemble[train]
    usable = np.isfinite(on_train).sum(axis=0)>=np.ceil(len(train)*.65)
    on_train = on_train[:,usable]
    if on_train.shape[1]<5:
        return np.full_like(values,np.nan), errors, transfer
    control = ensemble[:,usable]/np.nanmedian(on_train,axis=0)
    valid = np.isfinite(control).sum(axis=1)>=5
    level = np.full(len(values),np.nan)
    level[valid] = np.nanmedian(control[valid],axis=1)
    if weighted:
        residual = control[train]/level[train,None]-1
        noise = np.array([mad(row[np.isfinite(row)]) if np.isfinite(row).sum()>=5 else np.inf
                          for row in residual.T])
        reliable = noise[np.isfinite(noise)]
        floor = max(float(np.median(reliable))/2,1e-5) if len(reliable) else 1.
        weight = 1/np.maximum(noise,floor)**2
        clean = np.isfinite(control) & (abs(control-level[:,None]) <= 4*np.maximum(noise,floor))
        used = (clean & (weight>0)).sum(axis=1)>=5
        den = (clean[used]*weight).sum(axis=1)
        level[used] = (np.where(clean[used],control[used],0.) @ weight)/den
    return values/level[:,None], errors/level[:,None], transfer


def precision(series, times, indices):
    flux,error,transfer = series
    indices = indices[np.isfinite(flux[indices]) & (flux[indices]>0)]
    if len(indices)<8:
        return None
    normalized = flux[indices]/np.median(flux[indices])
    near = np.diff(times[indices])<=170
    diffs = np.diff(normalized)[near]
    if len(diffs)<7:
        return None
    core = float(np.median(transfer[indices]))
    if core<=0 or not np.isfinite(core):
        return None
    ptp = mad(diffs)/np.sqrt(2)
    robust = mad(normalized)
    rms = float(np.sqrt(np.mean((normalized-np.median(normalized))**2)))
    return {'valid':len(indices),'pairs':len(diffs),'point_to_point':ptp,'robust_scatter':robust,'rms':rms,
            'formal_noise':float(np.median(error[indices]/flux[indices])),'throughput':core,
            'worst_intrinsic_robust':max(ptp,robust)/min(core,1.),
            'intrinsic_rms':rms/min(core,1.)}


def evaluate(data,archive,output,record,freeze):
    manifest = data/'manifest.json'
    document = json.loads(manifest.read_text())
    name = 'development' if freeze is None else 'precision_fresh'
    rows = document['visits']
    if name not in document['patches'] or len(rows)!=(120 if freeze is None else 36):
        raise ValueError('Unexpected patch or visit count')
    origin = document['patches'][name]
    if freeze and origin != [2304,2304]:
        raise ValueError('The fresh patch origin does not match the preregistered field')
    for row in rows:
        if sha(data/row['cutout'])!=row['cutout_sha256']:
            raise ValueError(f"Cutout checksum mismatch for {row['visit']}")
    if freeze and [row['visit'] for row in rows]!=freeze['matched_visits']:
        raise ValueError('Fresh patch visits differ from the locked matched-cadence span')
    record('verify_precision_inputs','succeeded',patch=name,origin=origin,visits=len(rows),manifest_sha256=sha(manifest))
    from datetime import datetime
    times = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in rows])
    old = existing_products(archive)
    with datamodels.open(archive/old[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    positions,ids,neighbors,groups,n_isolated,_ = dense.reference_catalog(
        archive,ref,name,record,patch_origin=origin)
    members = groups[-1][groups[-1]<n_isolated]
    wanted = np.unique(np.r_[groups[2],members])
    psf,truth = dense.independent_psfs(data,rows,ref,name,positions,ids,groups,record)
    raw = fluxes(data,rows,ref,name,positions,ids,neighbors,wanted,psf,truth,record)
    # Alternate blocks of six epochs. Calibrator weights and target ranking
    # never see the evaluation epochs.
    train = np.flatnonzero(np.arange(len(rows))//6 % 2==0)
    test = np.flatnonzero(np.arange(len(rows))//6 % 2==1)
    sets = [differential(raw[i],groups[2],train,w) for i,w in ((0,False),(0,True),(1,True),(2,True))]
    ranking = []
    for j in members:
        score = precision(tuple(col[:,j] for col in sets[0]),times,train)
        if score and score['valid'] >= np.ceil(.7*len(train)):
            ranking.append((score['worst_intrinsic_robust'],int(j)))
    chosen = [j for _,j in sorted(ranking)[:STARS]]
    if len(chosen)<3:
        raise ValueError(f'Only {len(chosen)} comparison-quality isolated stars passed training coverage')
    record('freeze_training_star_selection','succeeded',patch=name,stars=[int(ids[j]) for j in chosen],
           train=len(train),evaluation=len(test))
    rows_out = []
    per_arm = {}
    for label, series in zip(METHODS,sets,strict=True):
        detail = {}
        for j in chosen:
            score = precision(tuple(col[:,j] for col in series),times,test)
            if score is not None:
                score['coverage_ok'] = bool(score['valid'] >= np.ceil(.7*len(test)))
                score['meets_target'] = bool(score['coverage_ok'] and score['worst_intrinsic_robust']<=TARGET
                                             and score['intrinsic_rms']<=TARGET)
                detail[j] = score
                rows_out.append({'patch':name,'method':label,'star':int(ids[j]),**score})
        per_arm[label] = detail
    common = sorted(set(chosen).intersection(*[set(j for j,x in detail.items() if x['coverage_ok'])
                                               for detail in per_arm.values()]))
    methods = {}
    for label, detail in per_arm.items():
        comparable = [detail[j]['worst_intrinsic_robust'] for j in common]
        methods[label] = {'selected_stars':len(chosen),'covered_stars':sum(x['coverage_ok'] for x in detail.values()),
                          'stars_meeting_target':sum(x['meets_target'] for x in detail.values()),
                          'common_stars':len(common),
                          'median_common_noise':float(np.median(comparable)) if comparable else None}
    if not common:
        raise ValueError('No stars have paired evaluation coverage across all methods')
    selected = freeze['selected_method'] if freeze else min(METHODS,key=lambda label:methods[label]['median_common_noise'])
    csv_output(output/'precision_per_star.csv',rows_out)
    record('evaluate_visit_precision','succeeded',patch=name,selected_method=selected,methods=methods)
    result = {'patch':name,'origin':origin,'visits':len(rows),'target':TARGET,'selected_method':selected,
              'methods':methods,'evaluation_visits':len(test),'matched_visits':[r['visit'] for r in rows[:36]]}
    write_json(output/'precision_report.json',result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--archive',type=Path,default=Path('/archive'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--frozen',type=Path)
    args = parser.parse_args()
    frozen = json.loads(args.frozen.read_text()) if args.frozen else None
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','roman_visit_precision') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            evaluate(args.data,args.archive,args.output,record,frozen)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
