"""Check an individual Roman source on existing visits and verified Dataset Q footprints."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import signal

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree
from scipy.stats import f as fisher_f

from expanded_sample import stop,write_json
from kepler_overlap_cutouts import YAML_END,apertures,nominal_margins,patch_margin,read_header
from progress import progress_run
from real_photometry import resource_log,sources
from roman_dense_cutouts import existing_products,sha
from roman_lmc_discovery_archive import BANDS,MARGIN,acquire,catalog_products
from roman_lmc_discovery_sed import run as measure
from roman_dense_photometry import median_epsf,psf_samples
from roman_lmc_discovery_search import native_scene
from roman_visit_precision import aperture,differential
from validate_source import csv_output
from roman_pilot import DownloadError


def target_plan(output,top,patch,source,record):
    candidates=json.loads((output/'candidate_vetting.json').read_text())['candidates']
    target=next((r for r in candidates if r['patch']==patch and r['source']==source),None)
    if target is None:
        raise ValueError('Target is not in the verified candidate queue')
    checkpoint=output/f'{patch}_pixels.npz'
    if sha(checkpoint)!=json.loads((output/f'{patch}_extraction.json').read_text())['checkpoint_sha256']:
        raise ValueError('Candidate checkpoint checksum mismatch')
    with np.load(checkpoint,allow_pickle=False) as file:
        xy,sky,brightness=[file[k] for k in ('xy','sky','brightness')]
        discovery_visits=set(file['visit'].tolist())
    nearby=[i for i in cKDTree(xy).query_ball_point(xy[source],12)
            if i!=source and brightness[i]>=.02*brightness[source]]
    if not nearby:
        raise ValueError('No catalog neighbor is available for this targeted blend fit')
    neighbor=max(nearby,key=lambda i: brightness[i])
    scene=sky[:,[source,neighbor]].T
    known=json.loads((output/'q_1272_coverage.json').read_text())
    bands={}
    for band in BANDS:
        checked=[]
        for product in known['bands'][band]['verified']:
            if product['product'] not in target['dataset_q']['bands'][band]:
                continue
            path=output/'q-headers'/product['product']
            if sha(path)!=product['header_sha256']:
                raise ValueError('Dataset Q WCS header checksum changed')
            with asdf.open(path,lazy_load=True) as item:
                margin=float(np.min(patch_margin(item['roman']['meta']['wcs'],scene.T)))
            if np.isfinite(margin) and margin>=MARGIN:
                checked.append(dict(product,margin_px=margin))
        bands[band]=dict(status='verified_overlap' if checked else 'available_headers_lack_training_margin',
                         verified=sorted(checked,key=lambda row:-row['margin_px']))
    write_json(top/'q_1272_coverage.json',dict(patch=patch,source=source,neighbor=int(neighbor),
                position_deg=scene.tolist(),bands=bands))
    history=existing_products(Path('/data'))
    rows=[]
    for visit,row in sorted(history.items()):
        if visit in discovery_visits:
            continue
        path=Path('/data')/row['path']
        with path.open('rb') as handle:
            header=handle.read(524288)
        end=YAML_END.search(header)
        if end is None:
            continue
        with asdf.open(io.BytesIO(header[:end.end()]),lazy_load=True) as item:
            margin=float(np.min(patch_margin(item['roman']['meta']['wcs'],scene.T)))
        if np.isfinite(margin) and margin>=16:
            rows.append(dict(visit=visit,block=row['block'],utc=row['utc'],margin_px=margin,
                             product=path.name,archived_product_sha256=row['sha256']))
    report=dict(source=source,patch=patch,period_hours=target['period_hours'],
                search_upper_period_hours=target['phased_baseline_hours']/2,
                position_deg=scene.tolist(),neighbor=int(neighbor),outside_discovery_clock_exposures=rows,
                q_bands_with_241_pixel_margin=[b for b,v in bands.items() if v['verified']])
    write_json(top/'independent_coverage.json',report)
    record('discovery_target_independent_coverage','succeeded',result=report)


def independent_frame(model, row, scene):
    wcs = model.meta.wcs
    x,y = np.rint(wcs.invert(*scene[:,0])).astype(int)
    half = min(150,int(row['margin_px'])-2)
    region = np.s_[y-half:y+half+1,x-half:x+half+1]
    im,e,dq = (np.array(getattr(model,name)[region]) for name in ('data','err','dq'))
    bad = (dq!=0)|~np.isfinite(im)|~np.isfinite(e)|(e<=0)
    _,sky,scatter = sigma_clipped_stats(im,mask=bad)
    return row,(np.where(bad,0.,im-sky),e,dq,bad,float(scatter)),wcs,np.array([x-half,y-half])


def independent_period(top,record):
    plan = json.loads((top/'independent_coverage.json').read_text())
    scene = np.array(plan['position_deg']).T
    history = existing_products(Path('/data'))
    frames = []
    for row in sorted(plan['outside_discovery_clock_exposures'],key=lambda r:r['utc']):
        if row['block']!=2:
            continue
        payload = (Path('/data')/history[row['visit']]['path']).read_bytes()
        if hashlib.sha256(payload).hexdigest()!=row['archived_product_sha256']:
            raise ValueError('Historical archive product checksum mismatch')
        with datamodels.open(io.BytesIO(payload)) as model:
            frames.append(independent_frame(model,row,scene))
        del payload
        record('discovery_target_independent_pixels','succeeded',visit=row['visit'],
               native_patch_side=frames[-1][1][0].shape[0])
    fit_independent_frames(top,record,plan,frames)


def fit_independent_frames(top,record,plan,frames):
    from datetime import datetime
    from kepler_native_transits import registered_centers

    scene=np.array(plan['position_deg']).T
    target_count=scene.shape[1]
    frames.sort(key=lambda frame:frame[0]['utc'])
    if len(frames)<10:
        raise ValueError('Too few independent visits for a fixed-period test')
    _,reference,wcs,origin=max(frames,key=lambda e:e[1][0].size)
    cat,xy=sources(reference[0],reference[3],reference[4])
    catalog=np.array(wcs(*(xy+origin).T))
    target_xy=np.array(wcs.invert(*scene)).T-origin
    ratios=np.maximum(np.asarray(cat['flux']),0.)
    near=cKDTree(xy).query_ball_point(xy,9)
    blends=np.array([ratios[ids].sum() for ids in near])/np.maximum(ratios,1e-8)-1
    distances=cKDTree(target_xy).query(xy)[0]
    extra=np.flatnonzero((distances>1.6)&(np.linalg.norm(xy-target_xy[0],axis=1)<10.))
    extra=extra[np.argsort(-ratios[extra])][:3]
    refs=np.flatnonzero((distances>15)&(blends<.15))
    refs=refs[np.argsort(-ratios[refs])][:50]
    sky=np.column_stack((scene,catalog[:,extra],catalog[:,refs]))
    nscene=scene.shape[1]+len(extra)
    centers=[]
    for _,frame,wcs,origin in frames:
        force,track,_=registered_centers(frame,wcs,{'bounds':origin},sky)
        centers.append((force,track))
    psf_candidates=[[],[]]
    psf_stars=[set(),set()]
    for i in np.linspace(0,len(frames)-1,7,dtype=int):
        frame=frames[i][1]
        for j,xy in enumerate(centers[i][1][nscene:],start=nscene):
            if np.isfinite(xy).all() and (sample:=psf_samples(frame,xy)) is not None:
                role=j%2
                psf_candidates[role].append(sample)
                psf_stars[role].add(j)
    model=median_epsf(psf_candidates[0],psf_stars[0],record,f"candidate_{plan['source']}_independent_epochs")
    raw=np.full((len(frames),target_count+len(refs),3),np.nan)
    residual=np.full(len(frames),np.nan)
    for i,(_,frame,_,_) in enumerate(frames):
        force=centers[i][0]
        fitted=native_scene(frame,force[:nscene],model,plan['source'])
        if fitted:
            raw[i,:target_count,0]=fitted['rates'][:target_count]
            raw[i,:target_count,1]=fitted['errors'][:target_count]
            residual[i]=fitted['reduced_chi2']
        for j,p in enumerate(force[nscene:],start=target_count):
            if np.isfinite(p).all():
                raw[i,j]=aperture(frame,p,model,3.,retain_signed_flux=True)
    f,e,_=differential(raw,np.arange(target_count,raw.shape[1]),np.arange(len(frames)),True)
    time=np.array([datetime.fromisoformat(row['utc']).timestamp()/3600 for row,*_ in frames])
    elapsed=time-time[0]
    period=plan['period_hours']
    phase=2*np.pi*elapsed/period
    design=np.column_stack((np.ones(len(elapsed)),np.sin(phase),np.cos(phase)))
    results=[]
    for col in range(target_count):
        good=np.isfinite(f[:,col])&np.isfinite(e[:,col])&(e[:,col]>0)
        if good.sum()<8:
            results.append(dict(status='insufficient_usable_fluxes',visits=int(good.sum())))
            continue
        values,err=f[good,col],e[good,col]
        matrix=design[good]/err[:,None]
        beta=np.linalg.lstsq(matrix,values/err,rcond=None)[0]
        base=np.average(values,weights=1/err**2)
        constant=np.sum(((values-base)/err)**2)
        fitted=np.sum((values/err-matrix@beta)**2)
        dof=len(values)-3
        test=max(0.,(constant-fitted)/2/(fitted/dof))
        covariance=np.linalg.pinv(matrix.T@matrix)*max(1.,fitted/dof)
        norm=np.linalg.norm(beta[1:])
        error=np.sqrt(beta[1:]@covariance[1:,1:]@beta[1:])/max(1e-10,norm)
        results.append(dict(status='fixed_period_fit',visits=len(values),baseline_hours=float(np.ptp(time[good])),
                            sampled_phase_bins=len(set(np.floor((elapsed[good]/period%1)*8))),
                            fractional_amplitude=float(norm/abs(beta[0])),amplitude_error=float(error/abs(beta[0])),
                            p_value=float(fisher_f.sf(test,2,dof)),reduced_chi2=float(fitted/dof)))
    report=dict(patch=plan['patch'],source=plan['source'],neighbor=plan['neighbor'],tested_period_hours=period,
                target=results[0],neighbor_fit=results[1] if target_count==2 else None,comparison_stars=len(refs),
                median_native_scene_chi2=float(np.nanmedian(residual)) if np.isfinite(residual).any() else None)
    write_json(top/'independent_fixed_period.json',report)
    csv_output(top/'independent_lightcurve.csv',[
        dict(visit=row['visit'],utc=row['utc'],target_flux=f[i,0],target_error=e[i,0],
             neighbor_flux=f[i,1] if target_count==2 else None,
             neighbor_error=e[i,1] if target_count==2 else None,scene_chi2=residual[i]) for i,(row,*_) in enumerate(frames)])
    record('discovery_target_independent_period','succeeded',**report)
    return report


def fill_missing_bands(top,record):
    file=top/'q_1272_coverage.json'
    coverage=json.loads(file.read_text())
    positions=np.array(coverage['position_deg'])
    origin=positions[0]
    scale=3600*np.array([np.cos(np.deg2rad(origin[1])),1.])
    detector_models=apertures(Path('/siaf.xml'))
    labels=list(detector_models)
    headers=top/'q-headers'
    headers.mkdir(exist_ok=True)
    with Path('/metadata/visits_Q.csv').open(encoding='utf-8-sig') as stream:
        visits=[row for row in csv.DictReader(stream) if row['car_execution']=='CAR-138'
                and row['exposure_type']=='WFI_IMAGE']
    for band,info in coverage['bands'].items():
        if info['verified']:
            continue
        planned=[]
        for row in visits:
            if band+'×' not in row['filters']:
                continue
            margins=nominal_margins(row,detector_models,(positions-origin)*scale,
                                    sky_origin=origin,sky_scale=scale).min(axis=1)
            best=int(margins.argmax())
            if margins[best]>14:
                planned.append((float(margins[best]),labels[best],row['visit_id']))
        failures=[]
        for nominal,detector,visit in sorted(planned,reverse=True)[:5]:
            try:
                product,uri=catalog_products({visit},band,detector)[visit]
                wcs=read_header(product,headers)
                margin=float(np.min(patch_margin(wcs,positions.T)))
                if np.isfinite(margin) and margin>=MARGIN:
                    info['verified'].append(dict(visit=visit,detector=detector,filter=band,product=product,
                        uri=uri,margin_px=margin,nominal_margin_arcsec=nominal,header_sha256=sha(headers/product,retries=5)))
                    info['status']='verified_overlap'
                    break
            except (KeyError,DownloadError,OSError,ValueError) as exc:
                failures.append(dict(visit=visit,detector=detector,error=type(exc).__name__,
                                     http_status=getattr(exc,'status',None)))
        info['additional_footprint_probes']=min(len(planned),5)
        info['probe_failures']=failures
        record('discovery_target_missing_band_coverage','succeeded',filter=band,result=info)
    write_json(file,coverage)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('target-plan','target-acquire','target-photometry','target-independent','target-missing'))
    parser.add_argument('patch',choices=('wfi09-fresh','wfi09-development','wfi09-holdout','wfi01-cadence'))
    parser.add_argument('source',type=int)
    args=parser.parse_args()
    output=Path('/output')
    top=output/'target_followups'/f'{args.patch}-{args.source}'
    top.mkdir(parents=True,exist_ok=True)
    signal.signal(signal.SIGTERM,stop)
    with progress_run(output/'progress.sqlite3','lmc_'+args.stage) as record:
        with resource_log(top/f'{args.stage}_resources.csv',working_set_guard=True) as metrics:
            if args.stage=='target-plan':
                target_plan(output,top,args.patch,args.source,record)
            elif args.stage=='target-acquire':
                acquire(top,record)
            elif args.stage=='target-independent':
                independent_period(top,record)
            elif args.stage=='target-missing':
                fill_missing_bands(top,record)
            else:
                measure(top,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
