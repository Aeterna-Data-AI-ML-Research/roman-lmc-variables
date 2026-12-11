"""Dense-cadence controls inside existing micro-stamps, with blocked ML evaluation."""
from collections import Counter,defaultdict
import csv
import json

import asdf
import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree
from scipy.stats import beta

from roman_dense_cutouts import sha
from expanded_sample import write_json
from roman_lmc_confirmation import archived
from roman_lmc_confirmation_stats import good_flux
from roman_lmc_discovery_pixels import SATURATION, save_npz
from roman_lmc_microstamps_science import frame_for,reference_shift,reference_wings
from roman_lmc_night_pixels import PATCH,extract_native,predictors
from roman_lmc_night_validation import (fit,grouped_sign_p,usable_segments,validate_correction,
                                       injection_response)
from roman_lmc_offline_colors import corrected_aperture
from roman_visit_precision import differential
from validate_source import csv_output


def select_controls(evidence,work,manifest):
    with archived(evidence/'all_source_scores.csv').open() as stream:
        screened={(r['patch'],int(r['source'])) for r in csv.DictReader(stream) if r['alert']=='False' and r['status']=='searched'}
    points={f'{r["patch"]}-{r["source"]}':r for r in manifest['points']}
    controls=[]; models={}; catalogs={}
    for patch in sorted({r['patch'] for r in points.values()}):
        path=work/f'{patch}_pixels.npz'
        meta=json.loads(archived(evidence/f'{patch}_extraction.json').read_text())
        if sha(path)!=meta['checkpoint_sha256']:
            raise ValueError('Control catalog inputs differ from the archived discovery checkpoint')
        with np.load(path) as a:
            catalogs[patch]={k:a[k] for k in ('xy','sky','eligible','ratio','brightness')}
            models[patch]=[ImagePSF(a[k],oversampling=4) for k in ('fitted','truth')]
    brightness=catalogs[PATCH]['brightness'][7751]
    for patch,cat in catalogs.items():
        anchors=[k for k,r in points.items() if r['patch']==patch]
        cx=np.array([points[k]['source'] for k in anchors])
        tree=cKDTree(cat['xy'])
        delta=cat['xy'][:,None,:]-cat['xy'][cx][None,:,:]
        cost=np.where(np.max(abs(delta),axis=2)<=12.,np.linalg.norm(delta,axis=2),np.inf)
        allocated=np.argmin(cost,axis=1)
        p=np.arange(len(cost))
        finite=np.isfinite(cost[p,allocated])
        protected=np.linalg.norm(delta,axis=2).min(axis=1)>=7
        pass_mask=cat['eligible'] & protected & finite & (cat['brightness']>0)
        chosen=[]
        for index,key in enumerate(anchors):
            candidates=[j for j in np.flatnonzero(pass_mask&(allocated==index)) if (patch,j) in screened]
            candidates.sort(key=lambda j:abs(np.log(cat['brightness'][j]/brightness))+cat['ratio'][j])
            count=0
            for j in candidates:
                if chosen and np.min(np.linalg.norm(cat['xy'][chosen]-cat['xy'][j],axis=1))<=6:
                    continue
                ids=tree.query_ball_point(cat['xy'][j],9.)
                near=sorted((k for k in ids if k!=j and cat['brightness'][k]>=.015*cat['brightness'][j]),
                            key=lambda k:-cat['brightness'][k])[:5]
                controls.append(dict(patch=patch,source=int(j),anchor=key,sky=cat['sky'][:,[j,*near]].T.tolist(),
                                     brightness_ratio=float(cat['brightness'][j]/brightness),crowding=float(cat['ratio'][j])))
                chosen.append(j)
                count+=1
                if count==4:
                    break
    return controls,points,models


def measure(row,archive,controls,points,models,*,saturated=None,aperture_components=None):
    stamp=archive/'micro-stamps'/row['stamp']; header=archive/'micro-headers'/f'{row["visit"]}.asdf'
    if sha(stamp)!=row['stamp_sha256'] or sha(header)!=row['header_sha256']:
        raise ValueError(f'{row["visit"]}: held-out seal failed')
    keys=row['keys']; valid=[i for i,c in enumerate(controls) if c['anchor'] in keys]
    if not valid:
        return {},{}
    with np.load(stamp) as a, asdf.open(header,lazy_load=True) as h:
        arrays={k:a[k] for k in ('data','err','dq','origins')}
        wcs=h['roman']['meta']['wcs']
        sky=[points[key]['sky_deg'] for key in keys]+[controls[j]['sky'] for j in valid]
        coordinates=np.asarray(wcs.invert(*np.concatenate(sky).T,with_bounding_box=False)).T
    coords=np.split(coordinates,np.cumsum([len(n) for n in sky])[:-1]); coordinates=dict(zip(keys,coords[:len(keys)],strict=True))
    control_xy=dict(zip(valid,coords[len(keys):],strict=True))
    frames={key:frame_for(arrays,j) for j,key in enumerate(keys)}
    origins=dict(zip(keys,arrays['origins'],strict=True))
    shifts=defaultdict(dict)
    refs={}
    for key in keys:
        item=points[key]
        if item['role']!='reference': continue
        local=coordinates[key]-origins[key]
        shift=reference_shift(frames[key],local[0])
        if shift is not None:
            shifts[item['patch']][key]=shift
    offsets={p:np.median(list(x.values()),axis=0) for p,x in shifts.items() if len(x)>=3}
    for key,item in (() if aperture_components is not None else points.items()):
        p=item['patch']
        if item['role']=='reference' and p in offsets and key in frames:
            xy=coordinates[key]-origins[key]+offsets[p]
            if (observation:=reference_wings(frames[key],xy,models[p][0])) is not None:
                refs[key]=observation
    phot={}
    for i in valid:
        c=controls[i]; p=c['patch']; key=c['anchor']
        frame=frames[key]
        xy=control_xy[i]-origins[key]
        if not np.isfinite(xy).all():
            continue
        offset=offsets.get(p)
        if saturated is not None:
            # Exclude this footprint from the registration of its own test star.
            others=[s for ref,s in shifts[p].items() if ref!=key]
            offset=np.median(others,axis=0) if len(others)>=3 else None
            center=xy[0] if offset is None else xy[0]+offset
            x,y=np.rint(center).astype(int)
            if 4<=x<frame[2].shape[1]-4 and 4<=y<frame[2].shape[0]-4:
                yy,xx=np.mgrid[y-4:y+5,x-4:x+5]
                core=np.hypot(xx-center[0],yy-center[1])<=3
                if np.any(frame[2][yy[core],xx[core]] & SATURATION):
                    saturated[i]+=1
                    continue
        if offset is None:
            continue
        xy=xy+offset
        if aperture_components is not None:
            try:
                a,b=[corrected_aperture(frame,xy,model,refit_center=False) for model in models[p]]
            except (ValueError,np.linalg.LinAlgError,IndexError):
                continue
            aperture_components[i]=(a['rate'],a['formal'],a['core_inflation'],b['rate']-a['rate'])
            continue
        native=extract_native(frame,xy,*models[p])
        if native is None and saturated is None:
            continue
        if native is None:
            f=e=[np.nan]
            sky=mask=np.nan
        else:
            f,e,_,(sky,mask,_)=native
        try:
            a,b=[corrected_aperture(frame,xy,model,refit_center=False) for model in models[p]]
            aperture=(a['rate'],float(np.hypot(a['formal']*a['core_inflation'],b['rate']-a['rate'])),a['throughput'])
        except (ValueError,np.linalg.LinAlgError,IndexError):
            aperture=(np.nan,)*3
        phot[i]=((f[0],e[0],1.),aperture,predictors(xy[0]+origins[key],offset,sky,mask))
    return phot,refs


def compose(evidence,work,output,record):
    manifest=json.loads(archived(evidence/'repeat-audit'/'repeat-micro-acquire_report.json').read_text())
    controls,points,models=select_controls(evidence,work,manifest)
    if not controls:
        raise ValueError('No disjoint dense controls resolve in the available stamp windows')
    rows=sorted((r for r in manifest['results'] if r['status']=='verified'),key=lambda r:r['utc'])
    ref_ids=[k for k,r in points.items() if r['role']=='reference']
    ref_key={k:i for i,k in enumerate(ref_ids)}
    ref=np.full((len(rows),len(ref_ids),3),np.nan)
    controls_raw=np.full((2,len(rows),len(controls),3),np.nan)
    features=np.full((len(rows),len(controls),8),np.nan)
    for j,row in enumerate(rows):
        phot,ref_data=measure(row,work/'repeat-audit',controls,points,models)
        for i,(joint,aperture,diagnostics) in phot.items():
            controls_raw[0,j,i]=joint
            controls_raw[1,j,i]=aperture
            features[j,i]=diagnostics
        for key,observation in ref_data.items():
            ref[j,ref_key[key]]=observation
        if (j+1)%64==0 or j+1==len(rows):
            record('dense_control_checkpoint','succeeded',verified=j+1,controls=len(controls))
    time=np.array([np.datetime64(r['utc'].replace('+00:00','')).astype('datetime64[us]').astype(float)/3.6e9 for r in rows]); time-=time[0]
    segments=np.array([r['segment'] for r in rows]); visits=np.array([r['visit'] for r in rows])
    series=np.full((2,2,len(rows),len(controls)),np.nan)
    for p in models:
        use=[j for j,c in enumerate(controls) if c['patch']==p]
        if not use: continue
        refs=[idx for idx,k in enumerate(ref_ids) if points[k]['patch']==p]
        for group in np.unique(segments):
            take=segments==group
            for k,raw in enumerate(controls_raw):
                x=np.column_stack((raw[take][:,use],ref[take][:,refs]))
                flux,err,_=differential(x,np.arange(len(use),x.shape[1]),np.arange(take.sum()),True)
                series[k,0][np.ix_(take,use)]=flux[:,:len(use)]
                series[k,1][np.ix_(take,use)]=err[:,:len(use)]
    write_json(output/'dense_control_catalog.json',controls)
    save_npz(output/'dense_control_series.npz',time=time,segments=segments,features=features,
             visits=visits,series=series)
    return controls,dict(controls=len(controls),source_frames=len(rows),counts=dict(Counter(c['patch'] for c in controls)))


def evaluate(output,controls,target_data,trials):
    saved = output/'dense_control_series.npz'
    sha(saved,retries=5)
    with np.load(saved) as item:
        data={k:item[k] for k in item.files}
    blocks=data['segments']; phase=data['time']/float(target_data['period_hours'])
    samples=[]; curves=np.full(data['series'].shape[2:],np.nan)
    for i,c in enumerate(controls):
        for method,(f,e) in zip(('native','aperture'),data['series']):
            indices=usable_segments(blocks,good_flux(f[:,i],e[:,i]))
            if len(indices)<100:
                continue
            amp,aux=fit(phase[indices],f[indices,i],e[indices,i],blocks[indices]); values,_,basis,_=aux
            empirical=grouped_sign_p(values,basis,blocks[indices])
            samples.append(dict(patch=c['patch'],source=c['source'],stamp=c['anchor'],method=method,
                                visits=len(indices),analytic_p=amp['p'],segment_sign_p=empirical,
                                median_error=float(np.median(e[indices,i]/np.abs(f[indices,i])))))
            if method=='native':
                for group in np.unique(blocks):
                    choose=(blocks==group)&good_flux(f[:,i],e[:,i]); y=f[choose,i]
                    if len(y)>=8 and np.median(y)>0:
                        curves[choose,i]=y/np.median(y)-1
    if samples:
        csv_output(output/'dense_control_period_tests.csv',samples)
    rollup={}
    for method in ('native','aperture'):
        rows=[r for r in samples if r['method']==method]
        count=len(rows); alerts=sum(r['segment_sign_p']<.0125 for r in rows)
        groups=len({r['stamp'] for r in rows})
        rollup[method]=dict(stars=count,stamp_groups=groups,nominal_alerts=sum(r['analytic_p']<.0125 for r in rows),
                            sign_alerts=alerts,nominal_independence_upper_95=None if not count else
                            1. if alerts==count else float(beta.ppf(.95,alerts+1,count-alerts)))
    aligned = {v:i for i,v in enumerate(data['visits'])}
    target_rows=np.array([aligned[v] for v in target_data['visits']])
    representation=np.full((len(blocks),8),np.nan)
    representation[target_rows]=target_data['features']
    group_names={key:g for g,key in enumerate(sorted({r['anchor'] for r in controls}))}
    ids=[f'{r["patch"]}-{r["source"]}' for r in controls]
    groups=np.array([group_names[r['anchor']] for r in controls])
    ml,correction=validate_correction(data['features'],representation,curves,blocks,ids,groups,
                                     'Dense stable-star controls. A control stamp and a whole time segment are both held out.')
    model_result=injection_response(target_data,{d:c[target_rows] for d,c in correction.items()},ml,trials,output/'dense_ml')
    return dict(methods=rollup,validation=ml,injection=model_result,
                limitation='Controls share exposures and some share a stamp. Binomial bounds assume independence and are descriptive.')


def run(evidence,work,output,target_data,trials,record):
    controls,selection=compose(evidence,work,output,record)
    (output/'dense_ml').mkdir(exist_ok=True)
    result=evaluate(output,controls,target_data,trials)
    return dict(selection=selection,**result)
