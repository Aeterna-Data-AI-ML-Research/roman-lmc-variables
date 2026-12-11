"""Inject alternate PSFs into sealed native stamps through fixed aperture operators."""
import json
from pathlib import Path

import numpy as np
from photutils.psf import ImagePSF

from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_scoring import load_flux
from roman_lmc_microstamps_science import frame_for
from roman_lmc_offline_colors import profile
from roman_lmc_studentized_holdout import HEADERS, model_arrays, project
from roman_visit_precision import aperture_weights
from validate_source import csv_output

WORK=Path('/night')
OUT=Path('/reported')
ORIGINAL=Path('/original')
FOLLOWUP=Path('/followup')


def aperture_operator(frame, centers, fit, truth):
    operator=aperture_weights(frame,centers[0],3.,allow_masked_wings=True)
    if operator is None:
        return None
    region,xx,yy,_,weights,_=operator
    good=~frame[3][region]
    image,err=frame[0][region][good],frame[1][region][good]
    sky=(np.ones_like(xx),(xx-centers[0,0])/10.,(yy-centers[0,1])/10.)
    psfs=[profile(fit,xx,yy,p) for p in centers]
    basis=np.stack((*psfs,*sky),axis=-1)[good]
    design=basis/err[:,None]
    if np.linalg.matrix_rank(design)!=design.shape[1]:
        return None
    throughput=float(np.sum(weights*psfs[0]))
    if throughput<.3:
        return None
    weights=weights[good]
    nuisance=basis[:,1:len(centers)]
    weights=(weights-(weights@nuisance)@(np.linalg.pinv(design)/err)[1:len(centers)])/throughput
    injection=profile(truth,xx,yy,centers[0])[good]
    return float(weights@image),float(weights@injection),weights,image,injection


def response_grid(data,record):
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    acq=json.loads(archived(ORIGINAL/'holdout_acquisition.json').read_text())
    index={s['source']:i for i,s in enumerate(original['stars'])}
    indices=[index[int(s)] for s in data['source']]
    stars=[original['stars'][k] for k in indices]
    loc=[s['sky_deg'] for s in stars]
    split=np.cumsum([len(x) for x in loc])[:-1]
    sky=np.concatenate(loc)
    fits=model_arrays()
    truth={}
    for patch in fits:
        file=Path('/previous')/f'{patch}_pixels.npz'
        with np.load(file) as pack:
            truth[patch]=ImagePSF(pack['truth'],oversampling=4)
    rate=data['rates'][data['arms'].tolist().index('wcs'),:,0]
    response=np.full_like(rate,np.nan)
    parity=[]
    for j,(r,receipt) in enumerate(zip(original['visits'],acq['results'],strict=True)):
        file=Path('/native')/f'{r["visit"]}.npz'
        if r['visit']!=receipt['visit'] or sha(file)!=receipt['sha256']:
            raise ValueError('Native stamp checksum mismatch')
        centers=np.split(project(HEADERS/f'{r["visit"]}.asdf',r,sky),split)
        with np.load(file) as pack:
            arrays={k:pack[k][indices] for k in ('data','err','dq','origins')}
        for i,star in enumerate(stars):
            if not np.isfinite(rate[j,i]):
                continue
            patch=star['patch']
            native=centers[i]-arrays['origins'][i]
            measurement=aperture_operator(frame_for(arrays,i),native,fits[patch],truth[patch])
            if measurement is None:
                continue
            flux,transfer,weights,image,psf=measurement
            if not np.isclose(flux,rate[j,i],rtol=1e-7,atol=1e-7):
                raise ValueError(f'{star["source"]}: archived WCS flux did not reproduce')
            response[j,i]=transfer
            if j%47==0 and i%7==0:
                dip=.01*flux
                explicit=weights@(image-dip*psf)
                parity.append(abs((flux-explicit)/dip-transfer))
        if (j+1)%64==0 or j+1==len(rate):
            record('native_pixel_response_checkpoint','succeeded',visits=j+1,valid=int(np.isfinite(response).sum()))
    if not parity or max(parity)>1e-7:
        raise ValueError('Native-pixel explicit injection check failed')
    return response,dict(parity_examples=len(parity),max_parity_error=float(max(parity)),
                         median_response=float(np.nanmedian(response)),
                         response_p10_p90=np.nanquantile(response,[.1,.9]).tolist())


def validate(record):
    from roman_lmc_phase_test import code,cohort,metrics
    lock=json.loads(archived(OUT/'phase_freeze.json').read_text())
    if lock['code']!=code():
        raise ValueError('Frozen correction changed')
    cbv_path=archived(OUT/'phase_cbv.npz')
    if sha(cbv_path)!=lock['cbv_sha256']:
        raise ValueError('Frozen common vectors changed')
    cbvs={0:load_flux(cbv_path)['cbv']}
    data=load_flux(archived(FOLLOWUP/'holdout_flux.npz'))
    if set(data['source'])!=set(lock['validation']):
        raise ValueError('The validation list differs from the frozen reserve cohort')
    response,info=response_grid(data,record)
    save_npz(WORK/'phase_native_response.npz',source=data['source'],response=response)
    arms=('original',lock['chosen'])
    rows=cohort(data,arms,cbvs,np.zeros(len(data['source']),dtype=int),lock['thresholds'],record,responses=response)
    csv_output(WORK/'phase_native_trials.csv',rows)
    counts=metrics(rows,arms)
    return dict(cohort='76 phase-method holdout stars already used in the earlier WCS validation',
                fresh_native_injection_trials=True,chosen=lock['chosen'],metrics=counts,
                passes_80_percent_gate=counts[lock['chosen']].get('covered_recovery',0.)>=.8,
                **info)
