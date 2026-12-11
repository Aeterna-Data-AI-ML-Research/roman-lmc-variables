"""Retrieve exact WCS-checked lead cutouts and measure independent Roman epochs."""
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
from pathlib import Path
import shutil
import time

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
import requests
from scipy.spatial import cKDTree

from expanded_sample import write_json
from real_photometry import sources
from roman_dense_cutouts import durable_asdf,sha
from roman_dense_photometry import median_epsf,psf_samples
from roman_lmc_confirmation import archived
from roman_lmc_discovery_archive import BANDS
from roman_lmc_discovery_sed import measure_band,smooth_local_psf
from roman_lmc_followup_pixels import local_fit
from roman_lmc_microstamps import RemoteObject, header_tree, transport_failure
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_offline_colors import core_floor, corrected_aperture
from roman_lmc_studentized_holdout import model_arrays
from roman_pilot import DownloadError,cloud_download
from validate_source import csv_output

WORK,OUT,FOLLOWUP=map(Path,('/night','/reported','/followup'))
STAMPS=WORK/'micro-stamps'


def candidate_products(footprint):
    stars={str(r['source']):r for r in footprint['targets']}
    visits={}
    for key,rows in footprint['nominal_m'].items():
        for row in rows:
            product=f'r{row["visit"]}_0001_{row["detector"].lower()}_f146_cal.asdf'
            if product not in visits:
                visits[product]=dict(row,product=product,filter='F146',targets=[])
            visits[product]['targets'].append(key)
    q=defaultdict(dict)
    for key,rows in footprint['nominal_q'].items():
        for row in rows:
            product=f'r{row["visit"]}_0001_{row["detector"].lower()}_{row["filter"].lower()}_cal.asdf'
            if product not in q[row['filter']]:
                q[row['filter']][product]=dict(row,product=product,targets=[],margins=[])
            q[row['filter']][product]['targets'].append(key)
            q[row['filter']][product]['margins'].append(row['margin_arcsec'])
    return stars,sorted(visits.values(),key=lambda r:r['utc']),q


def receipt(row,stars,flavor):
    half=120 if flavor=='q' else 64 if row['detector']=='WFI08' else 16
    base=STAMPS/flavor/row['product'].removesuffix('.asdf')
    base.mkdir(parents=True,exist_ok=True)
    mark=base/'receipt.json'
    if mark.is_file():
        result=json.loads(mark.read_text())
        if all(sha(STAMPS/r['path'],retries=5)==r['sha256'] for r in result['results']):
            return result
        raise ValueError('Acquisition checkpoint checksum mismatch')
    for delay in (0,1,5,10):
        if delay:
            time.sleep(delay)
        try:
            url,cloud=cloud_download(row['product'])
            with requests.Session() as session:
                obj=RemoteObject(session,url)
                prefix,wcs,meta=header_tree(obj.read(0,131072))
                if meta!=(row['visit'],row['detector'],row['filter']):
                    raise ValueError('Unexpected native science product identity')
                target=np.array([stars[k]['sky_deg'][0] for k in row['targets']])
                coords=np.asarray(wcs.invert(*target.T,with_bounding_box=False)).T
                inside=np.all(np.isfinite(coords) & (coords>=half+2) & (coords<4088-half-2),axis=1)
                chosen=[k for k,v in zip(row['targets'],inside,strict=True) if v]
                if not chosen:
                    return dict(row,status='no_exact_coverage',results=[],network_bytes=obj.transferred)
                origins=np.rint(coords[inside]).astype(int)-half
                bounds=[(*p,*(p+2*half+1)) for p in origins]
                data=read_stamps(prefix,obj.read,obj.size,bounds,read_ahead=1024**2)
            with asdf.open(io.BytesIO(prefix),lazy_load=True) as header:
                metadata=header['roman']['meta']
                phot=metadata['photometry']
                calibration=dict(conversion_megajanskys=float(phot['conversion_megajanskys']),
                                 pixelarea_steradians=float(phot['pixel_area']),
                                 conversion_uncertainty=float(phot['conversion_megajanskys_uncertainty']))
                utc=row.get('utc')
                if utc is None:
                    instant=metadata['exposure']['start_time']
                    utc=instant.to_datetime().isoformat() if hasattr(instant,'to_datetime') else str(instant)
            results=[]
            for i,key in enumerate(chosen):
                path=base/f'{key}.asdf'
                provenance=dict(source=int(key),visit=row['visit'],filter=row['filter'],product=row['product'],
                                detector=row['detector'],block=row.get('block'),utc=utc,bounds=origins[i].tolist(),
                                scene_positions_deg=stars[key]['sky_deg'],**calibration)
                checksum=durable_asdf(path,dict(wcs=wcs,provenance=provenance,**{k:v[i] for k,v in data.items()}))
                results.append(dict(provenance,path=path.relative_to(STAMPS).as_posix(),sha256=checksum))
            result=dict(row,status='verified',results=results,network_bytes=obj.transferred,etag=obj.etag,cloud=cloud)
            write_json(mark,result)
            return result
        except (OSError,ValueError,KeyError,DownloadError,requests.RequestException) as exc:
            error=transport_failure(exc)
    return dict(row,status='unavailable',results=[],error=error,network_bytes=0)


def acquire(record):
    if shutil.disk_usage(WORK).free<3*1024**3:
        raise ValueError('Insufficient free staging capacity for lead cutouts')
    footprint=json.loads(archived(OUT/'lead_footprints.json').read_text())
    stars,m,q=candidate_products(footprint)
    q_results=[]
    for band in BANDS:
        pending=set(stars)
        rank=list(q[band].values())
        for _ in range(min(18,len(rank))):
            if not pending or not rank:
                break
            best=max(rank,key=lambda r:(len(pending.intersection(r['targets'])),min(r['margins'])))
            rank.remove(best)
            if not pending.intersection(best['targets']):
                break
            result=receipt(best,stars,'q')
            q_results.append(result)
            pending-={str(r['source']) for r in result['results']}
        record('dataset_q_cutouts','succeeded',filter=band,verified=len(stars)-len(pending))
    write_json(WORK/'lead_q_products.json',q_results)
    m_results=[]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for start in range(0,len(m),24):
            if shutil.disk_usage(WORK).free<2*1024**3:
                raise ValueError('Lead acquisition stopped at the staging safety margin')
            batch=list(pool.map(lambda row:receipt(row,stars,'m'),m[start:start+24]))
            m_results.extend(batch)
            record('dataset_m_lead_cutouts','succeeded',attempted=len(m_results),
                   verified=sum(r['status']=='verified' for r in m_results))
    missing=[j for j,r in enumerate(m_results) if r['status']=='unavailable']
    with ThreadPoolExecutor(max_workers=4) as pool:
        for j,r in zip(missing,pool.map(lambda i:receipt(m[i],stars,'m'),missing),strict=True):
            m_results[j]=r
    write_json(WORK/'lead_m_products.json',m_results)
    return dict(m=dict(Counter(r['status'] for r in m_results)),q=dict(Counter(r['status'] for r in q_results)),
                range_bytes=sum(r['network_bytes'] for r in [*m_results,*q_results]))


def native(row):
    path=STAMPS/row['path']
    if sha(path)!=row['sha256']:
        raise ValueError('Stamp checksum changed')
    with asdf.open(path,lazy_load=True) as item:
        arrays={k:[np.asarray(item[k])] for k in ('data','err','dq')}
        wcs=item['wcs']
        xy=np.asarray(wcs.invert(*np.asarray(row['scene_positions_deg']).T,with_bounding_box=False)).T-row['bounds']
    return frame_for(arrays,0),xy


def good_q_core(row):
    frame,xy=native(row)
    x,y=np.rint(xy[0]).astype(int)
    yy,xx=np.mgrid[y-4:y+5,x-4:x+5]
    core=np.hypot(xx-xy[0,0],yy-xy[0,1])<=1.75
    return not frame[3][yy,xx][core].any()


def q_dither(record):
    footprint=json.loads(archived(OUT/'lead_footprints.json').read_text())
    original=json.loads(archived(OUT/'lead_q_products.json').read_text())
    stars,_,choices=candidate_products(footprint)
    retries=[]
    for band in BANDS:
        used={r['product'] for r in original if r['filter']==band}
        measured=[r for v in original if v['filter']==band for r in v['results']]
        pending=set(stars)-{str(r['source']) for r in measured if good_q_core(r)}
        initially=len(pending)
        rank=[r for r in choices[band].values() if r['product'] not in used]
        for _ in range(min(4,len(rank))):
            if not pending:
                break
            best=max(rank,key=lambda r:(len(pending.intersection(r['targets'])),min(r['margins'])))
            rank.remove(best)
            if not pending.intersection(best['targets']):
                break
            result=receipt(best,stars,'q')
            retries.append(result)
            pending-={str(r['source']) for r in result['results'] if good_q_core(r)}
        record('q_native_dither_recheck','succeeded',filter=band,first_pass_core_failures=initially,
               unresolved_core_flags=len(pending))
    write_json(WORK/'lead_q_retries.json',retries)
    return dict(products=len(retries),verified=sum(r['status']=='verified' for r in retries))


def early_model(rows,record):
    probes=defaultdict(list)
    for row in rows:
        probes[row['source']].append(row)
    observations=defaultdict(list)
    reference_positions=defaultdict(list)
    for source,visits in probes.items():
        for ix in np.unique(np.linspace(0,len(visits)-1,4,dtype=int)):
            frame,centers=native(visits[ix])
            _,sky,scatter=sigma_clipped_stats(frame[0],mask=frame[3])
            try:
                catalog,xy=sources(frame[0]-sky,frame[3],scatter)
            except ValueError:
                continue
            flux=np.asarray(catalog['flux'])
            for j in np.argsort(-flux)[:40]:
                if np.min(np.linalg.norm(centers-xy[j],axis=1))<12.:
                    continue
                p=psf_samples(frame,xy[j])
                if p is not None:
                    observations[source].append(p)
                    locations=reference_positions[source]
                    offset=xy[j]-centers[0]
                    if not locations or np.min(np.linalg.norm(locations-offset,axis=1))>=1.5:
                        locations.append(offset)
    ids={(source,j) for source,locations in reference_positions.items() for j in range(len(locations))}
    pooled=median_epsf([p for pool in observations.values() for p in pool],ids,record,'lead_WFI08_early')
    models={}
    for source in probes:
        try:
            models[source]=median_epsf(observations[source],{j for s,j in ids if s==source},
                                       record,f'lead_WFI08_{source}')
        except ValueError:
            models[source]=pooled
    return models


def q_color(r,record):
    try:
        return measure_band(STAMPS/r['path'],dict(r,cutout_sha256=r['sha256']),record,aperture_mode=True)
    except (ValueError,IndexError,np.linalg.LinAlgError,RuntimeError) as initial:
        # Known neighbors can have masked cores even when the target aperture is intact.
        # In that case anchor the scene to the calibrated WCS and fit neighbors on valid pixels.
        frame,centers=native(r)
        _,sky,scatter=sigma_clipped_stats(frame[0],mask=frame[3])
        catalog,xy=sources(frame[0]-sky,frame[3],scatter)
        tree=cKDTree(xy)
        flux=np.maximum(np.asarray(catalog['flux']),0.)
        neighbor_ratio=np.array([flux[ids].sum() for ids in tree.query_ball_point(xy,8.)])/np.maximum(flux,1e-10)-1
        eligible=np.flatnonzero((neighbor_ratio<.25)&(np.linalg.norm(xy-centers[0],axis=1)>16.))
        samples=[]
        ids=[]
        for ix in eligible[np.argsort(-flux[eligible])][:180]:
            sample=psf_samples(frame,xy[ix])
            if sample is not None:
                samples.append(sample)
                ids.append(int(ix))
        if len(ids)<10:
            raise initial
        if len(ids)>=50:
            a,b=[median_epsf(samples[i::2],set(ids[i::2]),record,r['filter']+'_wcs_fallback') for i in (0,1)]
        else:
            a,b=[smooth_local_psf(frame,xy[ids[i::2]]) for i in (0,1)]
        distance=np.linalg.norm(xy-centers[0],axis=1)
        nearby=np.flatnonzero((distance<9.) & (cKDTree(centers).query(xy)[0]>1.3))
        more=nearby[np.argsort(-flux[nearby])][:5]
        positions=np.vstack((centers,xy[more]))
        fitted=local_fit(frame,positions,a)
        if fitted is not None:
            positions=positions+fitted[0]
        primary=corrected_aperture(frame,positions,a,refit_center=False)
        alternative=corrected_aperture(frame,positions,b,refit_center=False)
        try:
            floor,n=core_floor(frame,xy,a,ids[1::2])
        except ValueError:
            floor,n=core_floor(frame,xy,b,ids[::2])
        factor=r['conversion_megajanskys']*r['pixelarea_steradians']*1e12
        rate=primary['rate']
        value=rate*factor
        unc=float(np.linalg.norm([primary['formal']*primary['core_inflation']*factor,
                                  max(abs(rate-alternative['rate']),
                                      floor*(abs(rate)+abs(primary['contamination'])))*factor,
                                  rate*r['conversion_uncertainty']*r['pixelarea_steradians']*1e12]))
        detected=value>3*unc
        return dict(filter=r['filter'],product=r['product'],utc=r['utc'],method='wcs_anchored_neighbor_aperture',
                    status='measured' if detected else 'nondetection',flux_microjy=float(value),error_microjy=unc,
                    ab_mag=float(23.9-2.5*np.log10(value)) if detected else None,
                    upper_3sigma_microjy=None if detected else float(max(0.,value)+3*unc),core_calibrators=n)


def fit(record):
    products=json.loads(archived(OUT/'lead_m_products.json').read_text())
    colors=json.loads(archived(OUT/'lead_q_products.json').read_text())
    if (OUT/'lead_q_retries.json').is_file():
        colors.extend(json.loads(archived(OUT/'lead_q_retries.json').read_text()))
    stars={r['source']:r for r in json.loads(archived(OUT/'lead_footprints.json').read_text())['targets']}
    rows=[s for r in products for s in r['results']]
    early=[r for r in rows if r['detector']=='WFI08']
    if early:
        try:
            model08=early_model(early,record)
        except ValueError as exc:
            model08={}
            record('wfi08_psf_qualification','succeeded',status='unusable',reason=str(exc))
    else:
        model08={}
    models=model_arrays()
    curves=[]
    for r in rows:
        s=stars[r['source']]
        model=model08.get(r['source']) if r['detector']=='WFI08' else models[s['patch']]
        if model is None:
            continue
        frame,xy=native(r)
        try:
            raw=corrected_aperture(frame,xy,model,refit_center=False)
            if raw['rate']<=0:
                continue
        except (ValueError,np.linalg.LinAlgError,IndexError):
            continue
        phase=xy[0]-np.floor(xy[0])
        curves.append(dict(source=r['source'],visit=r['visit'],utc=r['utc'],block=r['block'],detector=r['detector'],
                           flux=raw['rate'],error=raw['formal'],phase_x=float(phase[0]),phase_y=float(phase[1])))
    if curves:
        csv_output(WORK/'lead_independent_lightcurves.csv',curves)
    q_results=[]
    options=defaultdict(list)
    for result in colors:
        for r in result['results']:
            options[r['source'],r['filter']].append(r)
    for (source,band),entries in options.items():
        last=None
        limit=None
        for r in sorted(entries,key=lambda entry:not good_q_core(entry)):
            try:
                row=q_color(r,record)
            except (ValueError,IndexError,np.linalg.LinAlgError,RuntimeError) as exc:
                last=dict(filter=band,status='fit_requires_review',reason=str(exc),product=r['product'])
                continue
            last=row
            if row['status']=='measured':
                break
            if row['status']=='nondetection':
                limit=row
        q_results.append(dict(source=source,**(limit if limit is not None and last['status']!='measured' else last)))
    write_json(WORK/'lead_q_apertures.json',q_results)
    from roman_lmc_phase_lead_stats import assess
    result=assess(stars,curves,record)
    return dict(m_curves=len(curves),q_bands=dict(Counter(r['status'] for r in q_results)),periods=result)


def run(stage,record):
    report={'lead-data':acquire,'q-dither':q_dither,'lead-fit':fit}[stage](record)
    write_json(WORK/f'{stage}_report.json',report)
