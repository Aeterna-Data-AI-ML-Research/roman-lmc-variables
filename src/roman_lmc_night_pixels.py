"""Forced native-pixel scene photometry and response operators for 7751."""
from collections import defaultdict
from pathlib import Path
import json

import asdf
import numpy as np
from photutils.psf import ImagePSF

from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_science import frame_for,reference_shift,reference_wings
from roman_lmc_offline_colors import profile
from roman_dense_cutouts import sha
from roman_visit_precision import differential

TARGET = 'wfi09-development-7751'
PATCH = 'wfi09-development'


def read_packet(evidence):
    archive = evidence/'repeat-audit'
    manifest = json.loads(archived(archive/'repeat-micro-acquire_report.json').read_text())
    freeze = json.loads(archived(archive/'micro-secondary-freeze.json').read_text())
    target = next(r for r in freeze['targets'] if r['target']==TARGET)
    points = {f'{r["patch"]}-{r["source"]}':r for r in manifest['points'] if r['patch']==PATCH
              and (r['role']=='reference' or f'{r["patch"]}-{r["source"]}'==TARGET)}
    return manifest,freeze,target,points


def extract_native(frame, centers, model, injection):
    x,y = np.rint(centers[0]).astype(int)
    image,err,_,mask,_ = frame
    if not (12<=x<image.shape[1]-12 and 12<=y<image.shape[0]-12):
        return None
    yy,xx = np.mgrid[y-12:y+13,x-12:x+13]
    dx,dy = xx-centers[0,0],yy-centers[0,1]
    masked = mask[yy,xx]
    radius = np.hypot(dx,dy)
    if masked[radius<=1.75].any():
        return None
    good = ~masked&(radius<=11.)
    if good.sum()<200:
        return None
    psf = [profile(model,xx,yy,p) for p in centers]
    other = [profile(injection,xx,yy,p) for p in centers]
    den = np.asarray(err[yy,xx][good],dtype=float)
    plane = [np.ones_like(dx),dx/10,dy/10]
    design = np.stack(psf+plane,axis=-1)[good]/den[:,None]
    template = np.stack(other,axis=-1)[good]
    if np.linalg.cond(design)>1e5:
        return None
    operator = np.linalg.pinv(design)
    values = image[yy,xx][good]/den
    estimate = operator@values
    res = values-design@estimate
    chi2 = float(res@res/max(len(res)-len(estimate),1))
    k = len(psf)
    response = operator[:k]@(template/den[:,None])
    variance = np.diag(operator@operator.T)[:k]*max(1.,chi2)
    region = image[yy,xx]
    features = [float(np.median(region[good&(radius>=8)])),float(masked.mean()),chi2]
    return estimate[:k],np.sqrt(variance),response,features


def discover(wcs,arrays,keys,points,models):
    ordered = [k for k in keys if k in points]
    sequence = [keys.index(k) for k in ordered]
    scene = [points[k]['sky_deg'] for k in ordered]
    xy = np.asarray(wcs.invert(*np.concatenate(scene).T,with_bounding_box=False)).T
    xy = np.split(xy,np.cumsum([len(s) for s in scene])[:-1])
    native = {k:(frame_for(arrays,j),p-arrays['origins'][j],arrays['origins'][j])
              for k,j,p in zip(ordered,sequence,xy,strict=True)}
    shifts = [s for k,(f,p,_) in native.items() if points[k]['role']=='reference'
              and (s:=reference_shift(f,p[0])) is not None]
    if len(shifts)<3 or TARGET not in native:
        return None
    delta = np.median(shifts,axis=0)
    ref,ref_features = {},{}
    model=models[0]
    for key,(frame,positions,origin) in native.items():
        if points[key]['role']!='reference':
            continue
        cent = positions+delta
        if np.isfinite(cent).all() and (obs:=reference_wings(frame,cent,model)) is not None:
            image,_,_,mask,_ = frame
            flags = float(mask.mean())
            ref[key] = obs
            ref_features[key] = predictors(cent[0]+origin,delta,float(np.median(image[~mask])),flags)
    frame,position,origin = native[TARGET]
    if not np.isfinite(position).all():
        return None
    main=extract_native(frame,position+delta,*models)
    alternate=extract_native(frame,position+delta,*models[::-1])
    if main is None or alternate is None:
        return None
    phot,unc,response,(sky,invalid,chi2) = main
    features = predictors(position[0]+delta+origin,delta,sky,invalid)
    return ref,ref_features,phot,unc,response,features,chi2,alternate[0],alternate[1]


def injection_parity(stamp,header,row,points,models):
    i = row['keys'].index(TARGET)
    with np.load(stamp) as a, asdf.open(header,lazy_load=True) as tree:
        frame=frame_for(a,i)
        wcs=tree['roman']['meta']['wcs']
        centers=np.asarray(wcs.invert(*np.asarray(points[TARGET]['sky_deg']).T,with_bounding_box=False)).T-a['origins'][i]
    clean=extract_native(frame,centers,*models)
    if clean is None:
        return None
    x,y=np.rint(centers[0]).astype(int)
    yy,xx=np.mgrid[y-12:y+13,x-12:x+13]
    data=frame[0].astype(float,copy=True)
    amplitude=10.
    data[yy,xx] += amplitude*profile(models[1],xx,yy,centers[0])
    injected=extract_native((data,*frame[1:]),centers,*models)
    error=float(np.max(abs(injected[0]-clean[0]-amplitude*clean[2][:,0])))
    if error>1e-7:
        raise ValueError('Native-pixel injection disagrees with the cached response')
    return error


def predictors(position,delta,sky,invalid):
    return np.r_[np.sin(2*np.pi*position),np.cos(2*np.pi*position),delta,sky,invalid]


def build(evidence,data,work,output,record):
    manifest,freeze,target,points = read_packet(evidence)
    meta = json.loads(archived(evidence/f'{PATCH}_extraction.json').read_text())
    profiles=work/f'{PATCH}_pixels.npz'
    if sha(profiles)!=meta['checkpoint_sha256']:
        raise ValueError('Discovery PSF inputs differ from the archive')
    with np.load(profiles) as f:
        models=[ImagePSF(f[k],oversampling=4) for k in ('fitted','truth')]
    refs = [k for k in points if points[k]['role']=='reference']
    rows = sorted((r for r in manifest['results'] if r['status']=='verified'),key=lambda r:r['utc'])
    matrices = defaultdict(list)
    parity = None
    observations = []
    for i,row in enumerate(rows):
        stamp=data/'micro-stamps'/row['stamp']; header=data/'micro-headers'/f'{row["visit"]}.asdf'
        if sha(stamp)!=row['stamp_sha256'] or sha(header)!=row['header_sha256']:
            raise ValueError(f'{row["visit"]}: cached pixel or WCS checksum failed')
        with asdf.open(header,lazy_load=True) as tree, np.load(stamp) as image:
            keys=('data','err','dq','origins')
            measured=discover(tree['roman']['meta']['wcs'],{k:image[k] for k in keys},row['keys'],points,models)
        if measured is not None:
            if parity is None:
                parity=injection_parity(stamp,header,row,points,models)
            ref,rf,*target_fields=measured
            observations.append(row)
            matrices['ref'].append([ref.get(k,(np.nan,)*3) for k in refs])
            matrices['ref_features'].append([rf.get(k,np.full(8,np.nan)) for k in refs])
            for key,value in zip(('native','native_err','response','features','native_chi2','alternate','alternate_err'),target_fields,strict=True):
                matrices[key].append(value)
        if (i+1)%64==0 or i+1==len(rows):
            record('native_frame_checkpoint','succeeded',verified=i+1,processed=len(observations),visit=row['visit'])
    if len(observations)<100 or parity is None:
        raise ValueError(f'Too few calibrated scenes for localization: {len(observations)}')
    data=np.array([np.datetime64(r['utc'].replace('+00:00','')).astype('datetime64[us]').astype(float)/3.6e9
                   for r in observations]); data-=data[0]
    save_npz(output/'native_scene.npz',**{k:np.asarray(v) for k,v in matrices.items()},time=data,
             visits=[r['visit'] for r in observations],segments=[r['segment'] for r in observations],
             source_ids=points[TARGET]['scene'],reference_ids=refs,period_hours=target['period_hours'])
    result=dict(verified=len(rows),measured=len(observations),source_ids=points[TARGET]['scene'],references=len(refs),
                period_hours=target['period_hours'],fixed_cutoff=freeze['alpha'],injection_operator_error=parity)
    return result


def calibrate(dataset,kind='native'):
    segment=dataset['segments']; rates=dataset[kind]; error=dataset[f'{kind}_err']; refs=dataset['ref']
    original=np.full((len(rates),rates.shape[1]+refs.shape[1],3),np.nan)
    original[:,:rates.shape[1],0]=rates
    original[:,:rates.shape[1],1]=error
    original[:,rates.shape[1]:]=refs
    f,e=np.full((2,*rates.shape),np.nan)
    factor=np.full_like(rates,np.nan)
    for group in np.unique(segment):
        mask=segment==group
        a,b,_=differential(original[mask],np.arange(rates.shape[1],original.shape[1]),np.arange(mask.sum()),True)
        f[mask],e[mask]=a[:,:rates.shape[1]],b[:,:rates.shape[1]]
        factor[mask]=np.divide(f[mask],rates[mask],out=np.full_like(f[mask],np.nan),where=rates[mask]!=0)
    return f,e,factor
