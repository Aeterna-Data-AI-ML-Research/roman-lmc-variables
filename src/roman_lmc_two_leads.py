"""Re-extract target and neighbor photometry from the sealed Roman stamps."""
import argparse
import json
from pathlib import Path
import signal

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
from photutils.psf import ImagePSF

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import sha
from roman_dense_photometry import median_epsf, psf_samples
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_followup_pixels import local_fit
from roman_lmc_microstamps_science import frame_for
from roman_lmc_offline_refinement import archive_results
from roman_lmc_studentized_holdout import HEADERS, model_arrays, project

WORK, OUT, LEADS, ORIGINAL = map(Path, ('/night', '/reported', '/lead-archive', '/original'))
TARGETS = (212287, 184508)


def open_stamp(row):
    path = Path('/lead-pixels')/row['path']
    if sha(path)!=row['sha256']:
        raise ValueError('Follow-up stamp checksum changed')
    return asdf.open(path,lazy_load=True)


def stamp(row, sky):
    with open_stamp(row) as item:
        arrays={k:[np.asarray(item[k])] for k in ('data','err','dq')}
        xy=np.asarray(item['wcs'].invert(*sky.T,with_bounding_box=False)).T-row['bounds']
    return frame_for(arrays,0),xy


def sky_separation(a,b):
    return float(np.linalg.norm((np.asarray(a)-b)*[np.cos(np.radians(b[1])),1.])*3600.)


def scene(stars,catalog,source):
    coords=stars[source]['sky_deg']
    components=[dict(label='target' if j==0 else f'Roman-neighbor-{j}',sky=p,
                     separation_arcsec=sky_separation(p,coords[0])) for j,p in enumerate(coords)]
    for row in catalog[f'vizier_{source}']['result']['vista_vmc']:
        r=row['fields']
        point=[float(r['_RAJ2000']),float(r['_DEJ2000'])]
        if min(sky_separation(point,p['sky']) for p in components)<.25:
            continue
        components.append(dict(label=f'VMC-{r["SrcID"]}',sky=point,
                               separation_arcsec=sky_separation(point,coords[0])))
    return components


def early_models(rows,sky,record):
    """Train two spatially disjoint PSFs from stars away from the target and its neighbors."""
    observations=[[],[]]
    positions=[[],[]]
    for j in np.unique(np.linspace(0,len(rows)-1,6,dtype=int)):
        frame,xy=stamp(rows[j],sky)
        _,level,scatter=sigma_clipped_stats(frame[0],mask=frame[3])
        try:
            cat,points=sources(frame[0]-level,frame[3],scatter)
        except ValueError:
            continue
        for k in np.argsort(-np.asarray(cat['flux']))[:75]:
            if np.linalg.norm(points[k]-xy[0])<16.:
                continue
            sample=psf_samples(frame,points[k])
            if sample is None:
                continue
            offset=points[k]-xy[0]
            if positions[0] and min(np.linalg.norm(offset-p) for p in positions[0])<1.5:
                group=0
            elif positions[1] and min(np.linalg.norm(offset-p) for p in positions[1])<1.5:
                group=1
            else:
                group=int(len(positions[1])<len(positions[0]))
                positions[group].append(offset)
            observations[group].append(sample)
    return [median_epsf(o,set(range(len(p))),record,f'WFI08_disjoint_{j}')
            for j,(o,p) in enumerate(zip(observations,positions,strict=True))]


def normalized_psf(model,xx,yy,center):
    ax,ay=np.rint(center).astype(int)
    y,x=np.mgrid[ay-10:ay+11,ax-10:ax+11]
    total=np.maximum(model.evaluate(x,y,1.,*center),0.).sum()
    return np.maximum(model.evaluate(xx,yy,1.,*center),0.)/max(total,1e-12)


def pixel_scene(frame,centers,main,alternate,*,minimum_psf_power=None,wing_annulus=None):
    x,y=np.rint(centers[0]).astype(int)
    half=min(15,x,y,frame[0].shape[0]-1-y,frame[0].shape[1]-1-x)
    if half<12 or (wing_annulus is not None and half<wing_annulus[1]):
        return None
    yy,xx=np.mgrid[y-half:y+half+1,x-half:x+half+1]
    dx,dy=xx-centers[0,0],yy-centers[0,1]
    radius=np.hypot(dx,dy)
    available=~frame[3][yy,xx]
    if wing_annulus is None:
        fit_region=np.ones_like(available)
        has_masked_support=not available[radius<=1.75].all()
    else:
        inner,outer=wing_annulus
        fit_region=(radius>inner)&(radius<=outer)
        has_masked_support=not available[fit_region].all()
    valid=available&fit_region
    if valid.sum()<300 or (has_masked_support and minimum_psf_power is None):
        return None
    target=normalized_psf(main,xx,yy,centers[0])
    if has_masked_support and np.sum(target[valid]**2)<minimum_psf_power*np.sum(target[fit_region]**2):
        return None
    panels=[target[valid],*(normalized_psf(main,xx,yy,p)[valid] for p in centers[1:])]
    alt=[normalized_psf(alternate,xx,yy,p)[valid] for p in centers]
    support=np.array([v.sum() for v in panels])
    included=np.flatnonzero(support>.12)
    if not len(included) or included[0]!=0:
        return None
    err=np.asarray(frame[1][yy,xx][valid],dtype=float)
    design=np.stack([*(panels[i] for i in included),np.ones(valid.sum()),dx[valid]/10,dy[valid]/10],axis=1)/err[:,None]
    if np.linalg.cond(design)>3000:
        return None
    operator=np.linalg.pinv(design)
    pixel=frame[0][yy,xx][valid]/err
    fit=operator@pixel
    residual=pixel-design@fit
    reduced=float(residual@residual/max(1,len(pixel)-len(fit)))
    variance=(operator**2).sum(axis=1)*max(1.,reduced)
    rates=np.full((2,len(centers)),np.nan)
    rates[:,included]=fit[:-3],np.sqrt(variance[:-3])
    transfer=operator[0]@(np.stack(alt,axis=1)/err[:,None])
    return rates,transfer,support,reduced


def extract(record):
    original=json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    acquisition=json.loads(archived(ORIGINAL/'holdout_acquisition.json').read_text())
    prior=json.loads(archived(LEADS/'lead_footprints.json').read_text())
    extra=json.loads(archived(LEADS/'lead_m_products.json').read_text())
    catalog=json.loads(archived(LEADS/'lead_catalogs.json').read_text())
    stars={r['source']:r for r in prior['targets']}
    original_indices={r['source']:j for j,r in enumerate(original['stars'])}
    model=model_arrays()
    other={}
    for key in model:
        with np.load(Path('/previous')/f'{key}_pixels.npz') as data:
            other[key]=ImagePSF(data['truth'],oversampling=4)
    for source in TARGETS:
        layout=scene(stars,catalog,source)
        sky=np.asarray([r['sky'] for r in layout])
        uncached=[s for r in extra for s in r['results'] if s['source']==source]
        early=[r for r in uncached if r['detector']=='WFI08']
        early_fit=early_models(early,sky,record) if early else []
        rates=[]; events=[]; transfers=[]; supports=[]; offsets=[]

        def capture(frame,xy,row,fit,alt):
            event=dict(visit=row['visit'],utc=row['utc'],detector=row['detector'],origin=row['origin'])
            trials=[pixel_scene(frame,xy,fit,alt)]
            fit_center=local_fit(frame,xy[:len(stars[source]['sky_deg'])],fit)
            shift=fit_center[0] if fit_center is not None else np.full(2,np.nan)
            trials.append(pixel_scene(frame,xy+shift,fit,alt) if np.isfinite(shift).all() else None)
            for j,q in enumerate(trials):
                if q is None:
                    trials[j]=(np.full((2,len(sky)),np.nan),np.full(len(sky),np.nan),
                               np.full(len(sky),np.nan),np.nan)
            rates.append([q[0] for q in trials])
            transfers.append([q[1] for q in trials])
            supports.append([q[2] for q in trials])
            offsets.append(shift)
            events.append(event)

        i=original_indices[source]
        patch=stars[source]['patch']
        for j,(row,memo) in enumerate(zip(original['visits'],acquisition['results'],strict=True)):
            path=Path('/native')/f'{row["visit"]}.npz'
            if row['visit']!=memo['visit'] or sha(path)!=memo['sha256']:
                raise ValueError('Original stamp checksum changed')
            with np.load(path) as data:
                arrays={k:data[k][i:i+1] for k in ('data','err','dq')}
                origin=data['origins'][i]
            xy=project(HEADERS/f'{row["visit"]}.asdf',row,sky)-origin
            capture(frame_for(arrays,0),xy,dict(row,origin='original',detector='WFI09'),model[patch],other[patch])
            if (j+1)%128==0:
                record('original_native_scene','succeeded',source=source,visits=j+1)
        for row in uncached:
            fit,alt=early_fit if row['detector']=='WFI08' else (model[patch],other[patch])
            frame,xy=stamp(row,sky)
            capture(frame,xy,dict(row,origin='independent'),fit,alt)
        if len({r['visit'] for r in events})!=len(events):
            raise ValueError('Photometry included duplicate visits')
        order=np.argsort([x['utc'] for x in events])
        save_npz(WORK/f'{source}_scenes.npz',rates=np.asarray(rates)[order],transfer=np.asarray(transfers)[order],
                 support=np.asarray(supports)[order],offset=np.asarray(offsets)[order])
        write_json(WORK/f'{source}_scene_index.json',dict(components=layout,events=[events[k] for k in order]))
        record('lead_scene_completed','succeeded',source=source,visits=len(events),
               finite=[int(x) for x in np.isfinite(np.asarray(rates)[:,:,0,0]).sum(axis=0)])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('extract','analyze','diagnostics','audit-freeze','audit-evaluate',
                                         'wfi08-transfer','wfi08-wing','wfi08-calibrate'))
    stage=parser.parse_args().stage
    signal.signal(signal.SIGTERM,stop)
    with progress_run(WORK/'progress.sqlite3',f'roman_two_leads_{stage}') as record:
        with resource_log(WORK/f'{stage}_resources.csv',working_set_guard=True) as metrics:
            record(stage,'started')
            if stage=='extract':
                extract(record)
            elif stage=='analyze':
                from roman_lmc_two_lead_periods import analyze
                analyze(record)
            elif stage=='diagnostics':
                from roman_lmc_two_lead_periods import diagnose_modes
                diagnose_modes(record)
            elif stage=='audit-freeze':
                from roman_lmc_two_lead_audit import freeze
                freeze(record)
            elif stage=='audit-evaluate':
                from roman_lmc_two_lead_audit import evaluate
                evaluate(record)
            elif stage=='wfi08-calibrate':
                from roman_lmc_wfi08_calibration import run
                run(record)
            else:
                from roman_lmc_wfi08_transfer import run
                run(record,fixed_wings=stage=='wfi08-wing')
            record(stage,'succeeded')
        record('resource_monitor','succeeded',**metrics)
    archive_results(WORK,OUT)


if __name__=='__main__':
    main()
