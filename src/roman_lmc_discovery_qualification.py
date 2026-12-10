"""Run the 60-minute precision and native 1% depth check on Dataset M WFI01."""
import json
from pathlib import Path
import signal

import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from expanded_sample import stop, write_json
from kepler_native_transits import registered_centers
from progress import progress_run
from real_photometry import resource_log
from roman_bright_photometry import BIN_NAMES, METHODS, fit_pair, summarize
from roman_dense_cutouts import sha
from roman_dense_photometry import fit_rate
from roman_depth_precision import cut_stamp
from roman_lmc_discovery_pixels import RADIUS, inputs, load
from roman_lmc_discovery_search import blocks
from roman_visit_precision import aperture, differential
from validate_source import csv_output


def qualify(output,record):
    patch='wfi01-cadence'
    report=json.loads((output/f'{patch}_extraction.json').read_text())
    checkpoint=output/f'{patch}_pixels.npz'
    if sha(checkpoint)!=report['checkpoint_sha256']:
        raise ValueError('Independent WFI01 photometry checkpoint checksum mismatch')
    keys=('time','widths','train','flux','raw_flux','throughput','error','sky','xy','fitted','truth',
          'role','ratio','eligible','brightness','reserved','bins','visit')
    with np.load(checkpoint,allow_pickle=False) as packed:
        values={k:packed[k] for k in keys}
    time=values['time']
    span=max(blocks(time,5/60),key=len)
    train=np.intersect1d(values['train'],span)
    evaluation=span[span>max(train)]
    t=time[span]/24
    widths=values['widths'][span]/24
    centers=np.linspace(time[evaluation[0]]+1.5,time[evaluation[-1]]-1.5,6)/24
    if centers[-1]<=centers[0]:
        raise ValueError('WFI01 sequence lacks six independent scheduled window placements after qualification')
    duration=1/24
    truth=ImagePSF(values['truth'],oversampling=4)
    fitted=ImagePSF(values['fitted'],oversampling=4)
    qualified=values['eligible'] & ~values['reserved']
    samples=[]
    for crowd in ('isolated','blended'):
        ratio=values['ratio']
        mask=(ratio<=.05) if crowd=='isolated' else ((ratio>=.25)&(ratio<=1.5))
        for b in range(3):
            for name,group in (('response_calibration',values['role']==0),('evaluation',values['role']!=0)):
                possible=np.flatnonzero(qualified & mask & group & (values['bins']==b))
                best=possible[np.argsort(-values['brightness'][possible])][:12 if b<2 else 24]
                samples.extend((int(j),crowd,BIN_NAMES[b],name) for j in best)
    references=np.flatnonzero(values['eligible'] & values['reserved'] & (values['ratio']<=.15))
    references=references[np.argsort(-values['brightness'][references])][:30]
    stars=[j for j,*_ in samples]
    measured=np.r_[stars,references].astype(int)
    neighbors=cKDTree(values['xy']).query_ball_point(values['xy'][measured],12)
    neighbors=[sorted((int(k) for k in ids if k!=j and values['brightness'][k]>=.02*values['brightness'][j]),
                      key=lambda k:-values['brightness'][k])[:5] for j,ids in zip(measured,neighbors,strict=True)]
    all_ids=np.unique(np.r_[measured,*[np.array(n,dtype=int) for n in neighbors]])
    index={int(key):i for i,key in enumerate(all_ids)}
    raw=np.full((len(span),len(measured),3),np.nan)
    delta=np.full((2,len(span),len(stars)),np.nan)
    manifest,rows,paths,field=inputs(Path('/data'),Path('/metadata'),patch)
    if sha(manifest)!=report['manifest_sha256'] or list(values['visit'])!=[row['visit'] for row in rows]:
        raise ValueError('WFI01 manifest changed after discovery photometry')
    for k,i in enumerate(span):
        if sha(paths[i])!=rows[i]['cutout_sha256']:
            raise ValueError('WFI01 qualification input checksum mismatch')
        frame,wcs,origin=load(paths[i],rows[i],field)
        position,_,_=registered_centers(frame,wcs,{'bounds':origin},values['sky'][:,all_ids])
        for m,j in enumerate(measured):
            center=position[index[j]]
            others=position[[index[n] for n in neighbors[m]]]
            if not np.isfinite(center).all() or not np.isfinite(others).all():
                continue
            raw[k,m]=fit_rate(frame,center,others,fitted,truth,k)
            if m>=len(stars) or i<=max(train) or not np.isfinite(raw[k,m,0]):
                continue
            if not np.isfinite(values['raw_flux'][i,j]):
                continue
            stamp,local=cut_stamp(frame,center)
            if stamp[0].shape!=(23,23):
                continue
            yy,xx=np.indices((23,23))
            offset=.06 if k%2 else -.06
            profile=np.maximum(truth.evaluate(xx,yy,1.,local[0]+offset,local[1]-offset),0.)
            scaled=np.where(stamp[3],0.,profile/prof_total) if (prof_total:=profile.sum())>0 else np.zeros_like(profile)
            injected=(stamp[0]-.01*raw[k,m,0]*scaled,*stamp[1:])
            nearby=others-center+local
            f1=aperture(stamp,local,fitted,RADIUS,retain_signed_flux=True)[0]
            f2=aperture(injected,local,fitted,RADIUS,retain_signed_flux=True)[0]
            g1=fit_rate(stamp,local,nearby,fitted,truth,k)[0]
            g2=fit_rate(injected,local,nearby,fitted,truth,k)[0]
            delta[:,k,m]=f2-f1,g2-g1
        if k%30==0:
            record('wfi01_matched_reextraction','succeeded',visits=k+1,sources=len(stars))
    psf_flux,psf_err,_=differential(raw,np.arange(len(stars),len(measured)),np.flatnonzero(np.isin(span,train)),True)
    trials=[]
    for m,(j,crowd,bright,role) in enumerate(samples):
        f=np.vstack((values['flux'][span,j],psf_flux[:,m]))
        e=np.vstack((values['error'][span,j],psf_err[:,m]))
        uncalibrated=np.vstack((values['raw_flux'][span,j],raw[:,m,0]))
        eval_mask=np.isin(span,evaluation)
        for center in centers:
            fraction=np.clip(((widths+duration)/2-abs(t-center))/widths,0.,1.)
            change=delta[:,:,m]*fraction[None,:]
            valid=np.all(np.isfinite(f)&(f>0)&np.isfinite(e)&(e>0)&
                         (np.isfinite(change)|(fraction==0)[None,:]),axis=0)&eval_mask
            fit=fit_pair(t,widths,center,duration,f,e,valid,change,uncalibrated)
            for k,method in enumerate(METHODS):
                info=dict(star=j,method=method,crowding=crowd,brightness=bright,role=role,center_hours=float(center*24),
                          paired=fit is not None,control=None,injected=None,formal=None,response=None,valid_visits=0)
                if fit is not None:
                    info.update(fit[k])
                trials.append(info)
    config_path=Path('/qualification.json')
    config=json.loads(config_path.read_text())
    bins,absolute,per_star=summarize(trials,config,absolute_bright_only=False)
    write_json(output/'wfi01_photometry_qualification.json',dict(
        checkpoint_sha256=report['checkpoint_sha256'],criteria_sha256=sha(config_path),
        inherited_brightness_bins=report['locked_brightness_boundaries'],samples=len(stars),visits=len(span),
        evaluation_visits=len(evaluation),reference_stars=len(references),window_centers_hours=(centers*24).tolist(),
        bins=bins,absolute=absolute,matched_trials=sum(row['paired'] for row in trials)//2))
    csv_output(output/'wfi01_photometry_qualification_stars.csv',per_star,
               fields=('star','method','crowding','brightness','pairs','formal_pp','empirical_pp','ratio','recovered_depth_pp'))
    csv_output(output/'wfi01_photometry_qualification_trials.csv',trials)
    record('report_wfi01_photometry_qualification','succeeded',samples=len(stars),visits=len(span),absolute=absolute)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,stop)
    output=Path('/output')
    with progress_run(output/'progress.sqlite3','lmc_wfi01_qualification') as record:
        with resource_log(output/'wfi01_qualification_resources.csv',working_set_guard=True) as metrics:
            qualify(output,record)
        record('resource_monitor','succeeded',**metrics)
