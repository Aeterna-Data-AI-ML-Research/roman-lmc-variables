"""Localize unresolved variability with phase-aligned high-minus-low residual stamps."""
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from roman_dense_cutouts import sha
from roman_lmc_discovery_pixels import FRESH,PATCHES,inputs,load,save_npz
from validate_source import csv_output

STATES = ('target_supported','neighbor_supported','unresolved','insufficient_usable_stamps')
GRID = np.mgrid[-7:8,-7:8]


def groups_for(row, times, flux):
    valid=np.flatnonzero(np.isfinite(flux))
    event=row['event']
    if row['detector']=='excursion' and event['first'] is not None:
        first,last=event['first'],event['last']
        within=valid[(valid>=first)&(valid<=last)][:8]
        left=valid[(valid<first)&(times[first]-times[valid]<.6)][-4:]
        right=valid[(valid>last)&(times[valid]-times[last]<.6)][:4]
        return within,np.r_[left,right],event['sign']
    order=valid[np.argsort(flux[valid],kind='stable')]
    return order[-4:],order[:4],1


def interp(image,variance,good,center):
    """Propagate pixel ERR through the same bilinear support used for all templates."""
    y,x=GRID
    x,y=x+center[0],y+center[1]
    ix,iy=np.floor(x).astype(int),np.floor(y).astype(int)
    if ix.min()<0 or iy.min()<0 or ix.max()+1>=image.shape[1] or iy.max()+1>=image.shape[0]:
        return None
    dx,dy=x-ix,y-iy
    result=np.zeros((*x.shape,image.shape[-1]))
    err=np.zeros(x.shape)
    valid=np.ones(x.shape,dtype=bool)
    for a,b,weight in ((0,0,(1-dx)*(1-dy)),(1,0,dx*(1-dy)),(0,1,(1-dx)*dy),(1,1,dx*dy)):
        where=(iy+b,ix+a)
        keep=good[where]
        valid&=(keep|(weight<1e-10))
        result+=np.where(keep[...,None],image[where],0.)*weight[...,None]
        err+=np.where(keep,variance[where],0.)*weight**2
    return result,err,valid


def native_inputs(stamp,positions,model,factor):
    image,error,dq,origin=stamp
    if not np.isfinite(positions).all() or not np.isfinite(factor) or factor<=0:
        return None
    p=positions-origin
    yy,xx=np.indices(image.shape)
    good=(dq==0)&np.isfinite(image)&np.isfinite(error)&(error>0)
    core=np.hypot(xx-p[0,0],yy-p[0,1])<=2.
    if not core.any() or not good[core].all() or good.sum()<100:
        return None
    templates=[]
    for x,y in p:
        plane=np.maximum(model.evaluate(xx,yy,1.,x,y),0.)
        weight=plane.sum()
        if not np.isfinite(weight) or weight<=0:
            return None
        templates.append(plane/weight)
    signal=np.stack(templates,axis=-1)
    plane=np.stack((np.ones_like(xx), (xx-p[0,0])/10,(yy-p[0,1])/10),axis=-1)
    flux=image/factor
    uncertainty=error/factor
    w=1/uncertainty[good]
    # Remove the epoch-specific sky plane before solving the constant stellar scene.
    basis=np.linalg.qr(plane[good]*w[:,None],mode='reduced')[0]
    y=flux[good]*w
    psf=signal[good]*w[:,None]
    projected=psf-basis@(basis.T@psf)
    values=y-basis@(basis.T@y)
    return (flux,uncertainty,good,p[0],signal,plane,projected,values)


def aligned_residual(frame,static):
    flux,error,good,center,signal,plane,_,_=frame
    im=flux-signal@static
    w=1/error[good]
    bg=np.linalg.lstsq(plane[good]*w[:,None],im[good]*w,rcond=None)[0]
    return interp(np.dstack((im-plane@bg,signal)),error**2,good,center)


def average(frames):
    data,var,valid=map(np.asarray,zip(*frames,strict=True))
    inverse=np.divide(1.,var,out=np.zeros_like(var),where=valid&(var>0))
    total=inverse.sum(axis=0)
    den=np.maximum(total,1e-15)
    mean=np.sum(data*inverse[...,None],axis=0)/den[...,None]
    observed=np.sum(inverse*(data[...,0]-mean[...,0])**2,axis=0)/den
    effective=den**2/np.maximum(np.sum(inverse**2,axis=0),1e-15)
    uncertainty=np.maximum(1/den,observed/np.maximum(effective-1,1))
    return mean,uncertainty,(valid.sum(axis=0)>=max(1,len(frames)//2))


def fit_difference(high,low,sign):
    a,av,am=average(high)
    b,bv,bm=average(low)
    signal=(a[...,0]-b[...,0])*sign
    variance=av+bv
    y,x=GRID
    templates=(a[...,1:]+b[...,1:])/2
    core=templates[...,0]
    dy,dx=np.gradient(core)
    basis=np.dstack((templates,dx,dy,np.ones_like(x),x/7,y/7))
    valid=am&bm&(x*x+y*y<=7**2)&np.isfinite(variance)&(variance>0)
    if valid.sum()<65:
        return None
    err=np.sqrt(variance[valid])
    design=basis[valid]/err[:,None]
    values=signal[valid]/err
    if np.linalg.cond(design)>1e5:
        return None
    fit,_,_,_=np.linalg.lstsq(design,values,rcond=None)
    chi=float(np.sum((values-design@fit)**2)/(len(values)-len(fit)))
    # Adjacent output pixels share native input pixels. The inflation is a guard, not a pixel-level p-value.
    uncertainty=np.sqrt(np.diag(np.linalg.pinv(design.T@design)))*max(1.4,np.sqrt(chi))
    return fit,uncertainty,signal,variance,valid,chi


def localize(stamps,high,low,sign,pixels,source,neighbors,psf):
    frames=[]
    sources=[source,*neighbors]
    factor=pixels['factor']
    for group,visits in enumerate((high,low)):
        for epoch in sorted(visits):
            if int(epoch) in stamps:
                frame=native_inputs(stamps[int(epoch)],pixels['centers'][epoch,sources],psf,factor[epoch])
                if frame is not None:
                    frames.append((group,frame))
    counts=[sum(group==i for group,_ in frames) for i in (0,1)]
    result=dict(high_visits=counts[0],low_visits=counts[1],status=STATES[3])
    if min(counts)<3:
        return result,None
    design=np.vstack([f[-2] for _,f in frames])
    y=np.concatenate([f[-1] for _,f in frames])
    if np.linalg.cond(design)>1e5:
        return dict(result,status='unresolved',reason='degenerate_static_scene'),None
    static=np.linalg.lstsq(design,y,rcond=None)[0]
    groups=[[aligned for group,f in frames if group==index
             and (aligned:=aligned_residual(f,static)) is not None] for index in (0,1)]
    if min(map(len,groups))<3:
        return result,None
    whole=fit_difference(*groups,sign)
    halves=[fit_difference(*(g[k::2] for g in groups),sign) for k in (0,1)]
    if whole is None:
        return dict(result,status='unresolved',reason='difference_fit_degenerate'),None
    fit,err,img,var,good,chi=whole
    size=len(sources)
    fits=fit[:size]
    score=fit[:size]/err[:size]
    strongest=int(np.argmax(score))
    rival=max(np.delete(np.abs(fits),strongest),default=0.)
    split=[float(split[0][strongest]/split[1][strongest]) if split is not None else None for split in halves]
    localized=score[strongest]>=4 and rival<.75*fits[strongest] and all(s is not None and s>=1. for s in split)
    # A large first-order dipole at the target warns against mistaking misregistration for variability.
    drift=np.linalg.norm(fit[size:size+2])/max(abs(fits[0]),1e-15)
    if localized and strongest==0 and drift>.45:
        localized=False
    result.update(status=STATES[0 if strongest==0 else 1] if localized else STATES[2],
                  high_visits=len(groups[0]),low_visits=len(groups[1]),best_source=sources[strongest],
                  source_ids=sources,contrasts=fits.tolist(),uncertainties=err[:size].tolist(),
                  significance=score.tolist(),temporal_split_significance=split,
                  target_apparent_dipole_pixels=float(drift),reduced_chi2=chi)
    return result,dict(difference=img,variance=var,valid=good)


def run(work,analysis,archive,record):
    queue=archive/'candidate_vetting.json'
    original=[r for r in json.loads(queue.read_text())['candidates'] if r['disposition']=='UNRESOLVED_LOCALIZATION']
    checks={name:value for line in (archive/'SHA256SUMS').read_text().splitlines()
            for value,name in [line.split('  ',1)]}
    results=[]
    destination=analysis/'difference_stamps'
    destination.mkdir(exist_ok=True)
    for patch in (*PATCHES,FRESH):
        rows=[r for r in original if r['patch']==patch]
        if not rows:
            continue
        checkpoint=work/f'{patch}_pixels.npz'
        meta=json.loads((archive/f'{patch}_extraction.json').read_text())
        if sha(checkpoint)!=meta['checkpoint_sha256']:
            raise ValueError(f'{patch}: photometry checkpoint changed')
        with np.load(checkpoint) as file:
            v={k:file[k] for k in ('xy','sky','centers','brightness','fitted','factor','flux','time','visit')}
        psf=ImagePSF(v['fitted'],oversampling=4)
        tree=cKDTree(v['xy'])
        visit_index={name:i for i,name in enumerate(v['visit'])}
        tasks=defaultdict(list)
        sources={}
        for row in rows:
            j=row['source']
            high,low,sign=groups_for(row,v['time'],v['flux'][:,j])
            neighbors=[k for k in tree.query_ball_point(v['xy'][j],9)
                       if k!=j and v['brightness'][k]>=.015*v['brightness'][j]]
            neighbors=sorted(neighbors,key=lambda k:-v['brightness'][k])[:5]
            stamps={}
            if row.get('native_stamps'):
                path=archive/row['native_stamps']
                if sha(path)!=checks[row['native_stamps']]:
                    raise ValueError(f'{path.name}: archived stamp checksum changed')
                with np.load(path) as saved:
                    for epoch,image,err,dq,origin in zip(*(saved[k] for k in
                            ('visit','background_subtracted_rate','err','dq','native_origin')),strict=True):
                        stamps[visit_index[epoch]]=(image,err,dq,origin)
            for i in set(high)|set(low):
                if i not in stamps:
                    tasks[int(i)].append(j)
            sources[j]=(stamps,high,low,sign,neighbors)
        _,exposures,paths,name=inputs(Path('/data'),Path('/metadata'),patch)
        for i,ids in sorted(tasks.items()):
            if sha(paths[i])!=exposures[i]['cutout_sha256']:
                raise ValueError(f'{paths[i].name}: native cutout checksum changed')
            frame,_,origin=load(paths[i],exposures[i],name)
            for j in ids:
                center=v['centers'][i,j]
                if not np.isfinite(center).all():
                    continue
                x,y=np.rint(center-origin).astype(int)
                if not (10<=x<frame[0].shape[1]-10 and 10<=y<frame[0].shape[0]-10):
                    continue
                box=np.s_[y-10:y+11,x-10:x+11]
                sources[j][0][i]=(*(layer[box].copy() for layer in frame[:3]),origin+[x-10,y-10])
            record('restore_cached_native_stamps','succeeded',patch=patch,visit=str(v['visit'][i]),targets=len(ids))
        for row in rows:
            j=row['source']
            result,stamp=localize(*sources[j][:4],v,j,sources[j][4],psf)
            result.update(patch=patch,source=j,old_localization=row['localization']['status'],
                          period_hours=row['period_hours'])
            if stamp is not None:
                name=f'{patch}-{j}.npz'
                save_npz(destination/name,**stamp)
                result['stamp']=f'difference_stamps/{name}'
            results.append(result)
            record('high_minus_low_localization','succeeded',result=result)
    fields=['patch','source','period_hours','old_localization','status','best_source','high_visits','low_visits','stamp']
    csv_output(analysis/'difference_localizations.csv',[{k:r.get(k) for k in fields} for r in results],fields=fields)
    return dict(queue_sha256=sha(queue),localization_counts=dict(Counter(r['status'] for r in results)),results=results)
