"""Acquire a bounded, genuinely new WFI09 cohort for the frozen native-pixel test."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import numpy as np
from photutils.psf import ImagePSF
import requests

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import SATURATION, save_npz
from roman_lmc_followup_scoring import load_flux
from roman_lmc_microstamps import RemoteObject,transport_failure
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_offline_refinement import archive_results
from roman_lmc_phase_native import aperture_operator
from roman_lmc_phase_test import cohort,code,metrics
from roman_lmc_studentized_holdout import AUDIT,HEADERS,model_arrays,project,static_catalog
from roman_pilot import DownloadError,cloud_download
from validate_source import csv_output

WORK, OUT, ORIGINAL=map(Path,('/night','/reported','/original'))
PIXELS=WORK/'micro-stamps'/'fresh'
TARGET_COUNT=24


def read_input():
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    corrected=json.loads(archived(OUT/'phase_freeze.json').read_text())
    if corrected['code']!=code():
        raise ValueError('Correction changed after tuning')
    return original,corrected


def fresh_plan(record):
    original,corrected=read_input()
    prior=json.loads(archived(AUDIT/'repeat-micro-acquire_report.json').read_text())
    refs=[r for r in prior['points'] if r['role']=='reference']
    exclude=[r['sky_deg'][0] for r in [*prior['points'],*original['stars']]]
    candidates,_=static_catalog(model_arrays(),exclude,refs,record)
    sky=np.asarray([s['sky_deg'][0] for s in candidates])
    if len(candidates)<TARGET_COUNT:
        raise ValueError(f'Only {len(candidates)} fresh stars satisfy the static selection')
    centers=np.stack([project(HEADERS/f'{v["visit"]}.asdf',v,sky) for v in original['visits']])
    keep=np.all(np.isfinite(centers)&(centers>=18)&(centers<4070),axis=(0,2))
    order=sorted(np.flatnonzero(keep),key=lambda j:candidates[j]['xy'][1])
    if len(order)<TARGET_COUNT:
        raise ValueError(f'Only {len(order)} candidates have complete coverage')
    start=min(range(len(order)-TARGET_COUNT+1),
              key=lambda k:candidates[order[k+TARGET_COUNT-1]]['xy'][1]-candidates[order[k]]['xy'][1])
    subset=order[start:start+TARGET_COUNT]
    selected=[candidates[i] for i in subset]
    # These IDs are local labels from the same fixed discovery detector catalog.
    if {r['source'] for r in selected}&{r['source'] for r in original['stars']}:
        raise ValueError('Candidate intersects a previously measured cohort')
    save_npz(WORK/'phase_fresh_geometry.npz',centers=centers[:,subset])
    result=dict(phase_freeze_sha256=sha(OUT/'phase_freeze.json'),geometry_sha256=sha(WORK/'phase_fresh_geometry.npz',retries=5),
                cohort=selected,complete=len(order),statically_eligible=len(candidates),
                y_span=[selected[0]['xy'][1],selected[-1]['xy'][1]],target_count=TARGET_COUNT)
    write_json(WORK/'phase_fresh_plan.json',result)
    return {k:v for k,v in result.items() if k!='cohort'}


def locked():
    original,corrected=read_input()
    plan=json.loads(archived(OUT/'phase_fresh_plan.json').read_text())
    if plan['phase_freeze_sha256']!=sha(OUT/'phase_freeze.json'):
        raise ValueError('Independent cohort plan refers to another correction')
    geo=archived(OUT/'phase_fresh_geometry.npz')
    if plan['geometry_sha256']!=sha(geo):
        raise ValueError('Independent WCS geometry changed')
    return original,corrected,plan,load_flux(geo)['centers']


def acquire(record):
    original,_,plan,centers=locked()
    PIXELS.mkdir(parents=True,exist_ok=True)
    rows=original['visits']

    def read(j):
        r=rows[j]
        path=PIXELS/f'{r["visit"]}.npz'
        mark=path.with_suffix('.json')
        if mark.exists():
            memo=json.loads(mark.read_text())
            if sha(path,retries=5)==memo['sha256']:
                return memo
            raise ValueError('Fresh cutout changed')
        prefix=(HEADERS/f'{r["visit"]}.asdf').read_bytes()
        if sha(HEADERS/f'{r["visit"]}.asdf')!=r['header_sha256']:
            raise ValueError('Header changed')
        origin=np.rint(centers[j]).astype(int)-16
        bounds=[(*p,*(p+33)) for p in origin]
        for delay in (0,2,5,12):
            if delay:
                time.sleep(delay)
            try:
                url,cloud=cloud_download(r['product'])
                if cloud!=r['cloud']:
                    raise ValueError('Cloud object mismatch')
                with requests.Session() as session:
                    remote=RemoteObject(session,url)
                    remote.etag,remote.size=r['etag'],r['size']
                    pixels=read_stamps(prefix,remote.read,remote.size,bounds,read_ahead=1024**2)
                save_npz(path,**pixels,origins=origin)
                memo=dict(visit=r['visit'],status='verified',sha256=sha(path,retries=5),
                          network_bytes=remote.transferred)
                write_json(mark,memo)
                return memo
            except (OSError,ValueError,DownloadError,requests.RequestException) as exc:
                error=transport_failure(exc)
        return dict(visit=r['visit'],status='unavailable',error=error,network_bytes=0)

    receipts=[]
    with ThreadPoolExecutor(max_workers=6) as pool:
        for i in range(0,len(rows),24):
            receipts.extend(pool.map(read,range(i,min(i+24,len(rows)))))
            record('fresh_cutout_checkpoint','succeeded',attempted=len(receipts),
                   verified=sum(r['status']=='verified' for r in receipts))
        failed=[i for i,r in enumerate(receipts) if r['status']!='verified']
        for i,row in zip(failed,pool.map(read,failed),strict=True):
            receipts[i]=row
    write_json(WORK/'phase_fresh_acquisition.json',receipts)
    return dict(verified=sum(r['status']=='verified' for r in receipts),planned=len(receipts),
                network_bytes=sum(r['network_bytes'] for r in receipts),stars=len(plan['cohort']))


def test(record):
    original,corrected,plan,_=locked()
    receipts=json.loads(archived(OUT/'phase_fresh_acquisition.json').read_text())
    stars=plan['cohort']
    loc=[s['sky_deg'] for s in stars]
    split=np.cumsum([len(x) for x in loc])[:-1]
    sky=np.concatenate(loc)
    models=model_arrays()
    alternate={}
    for patch,model in models.items():
        with np.load(Path('/previous')/f'{patch}_pixels.npz') as pack:
            alternate[patch]=ImagePSF(pack['truth'],oversampling=4)
    geometry=load_flux(archived(ORIGINAL/'holdout_geometry.npz'))
    t,b=geometry['time'],geometry['segments']
    rates=np.full((1,len(t),2,len(stars)),np.nan)
    phases=np.full((len(t),len(stars),6),np.nan)
    response=np.full((len(t),len(stars)),np.nan)
    saturation=np.zeros(len(stars),dtype=int)
    parity=[]
    for j,(r,memo) in enumerate(zip(original['visits'],receipts,strict=True)):
        if memo['status']!='verified':
            continue
        path=PIXELS/f'{r["visit"]}.npz'
        if r['visit']!=memo['visit'] or sha(path)!=memo['sha256']:
            raise ValueError('Independent sample checksum mismatch')
        coords=np.split(project(HEADERS/f'{r["visit"]}.asdf',r,sky),split)
        with np.load(path) as pack:
            arrays={k:pack[k] for k in ('data','err','dq','origins')}
        for i,s in enumerate(stars):
            location=coords[i]-arrays['origins'][i]
            frame=frame_for(arrays,i)
            x,y=np.rint(location[0]).astype(int)
            yy,xx=np.mgrid[y-4:y+5,x-4:x+5]
            core=np.hypot(xx-location[0,0],yy-location[0,1])<=3
            if np.any(frame[2][yy[core],xx[core]] & SATURATION):
                saturation[i]+=1
                continue
            patch=s['patch']
            result=aperture_operator(frame,location,models[patch],alternate[patch])
            if result is None:
                continue
            flux,transfer,weights,image,pixel_signal=result
            photo=corrected_aperture(frame,location,models[patch],refit_center=False)
            rates[0,j,:,i]=flux,photo['formal']
            response[j,i]=transfer
            if flux>0 and j%47==0 and i%5==0:
                dip=.01*flux
                explicit=weights@(image-dip*pixel_signal)
                parity.append(abs((flux-explicit)/dip-transfer))
            phases[j,i,4:6]=location[0]-np.rint(location[0])
        if (j+1)%64==0:
            record('fresh_native_photometry','succeeded',visits=j+1)
    data=dict(arms=np.array(['wcs']),source=np.array([r['source'] for r in stars]),time=t,segments=b,
              rates=rates,features=phases,saturation=saturation)
    cbv=archived(OUT/'phase_cbv.npz')
    if sha(cbv)!=corrected['cbv_sha256']:
        raise ValueError('Common modes changed after fitting')
    methods=('original',corrected['chosen'])
    result=cohort(data,methods,{0:load_flux(cbv)['cbv']},np.zeros(len(stars),dtype=int),
                  corrected['thresholds'],record,responses=response)
    if result:
        csv_output(WORK/'phase_fresh_native_trials.csv',result)
    if not parity or max(parity)>1e-7:
        raise ValueError('Explicit fresh native-pixel injection failed parity')
    return dict(metrics=metrics(result,methods),planned_stars=len(stars),
                median_native_response=float(np.nanmedian(response)),explicit_checks=len(parity),
                max_parity_error=float(max(parity)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('fresh-plan','fresh-data','fresh-test'))
    stage=parser.parse_args().stage
    with progress_run(WORK/'progress.sqlite3',f'roman_phase_{stage}') as record:
        with resource_log(WORK/f'{stage}_resources.csv',working_set_guard=True) as resource:
            record(stage,'started')
            result={'fresh-plan':fresh_plan,'fresh-data':acquire,'fresh-test':test}[stage](record)
            write_json(WORK/f'{stage}_report.json',result)
            record(stage,'succeeded')
        record('resources','succeeded',**resource)
    archive_results(WORK,OUT)


if __name__=='__main__':
    main()
