"""Compare native PSF and aperture extraction for 1% LMC transit injections."""

import argparse
import json
import signal
import warnings
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.nddata import NDData
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from photutils.psf import EPSFBuilder, extract_stars
from roman_datamodels import datamodels
from scipy.spatial import cKDTree
from scipy.stats import norm

from expanded_photometry import REFERENCE_VISIT, to_epoch
from expanded_sample import stop, write_json
from m13_transit_injection import (INJECT_PHASES, PERIODS, SEARCH_PERIODS, SEARCH_PHASES,
                                   detect, profile_templates, search_bank, transit_templates, viable)
from patch_comparison import scene_positions
from progress import progress_run
from real_photometry import resource_log, sources
from validate_source import csv_output

WINDOW = 1024
ORIGINS = ((1088, 512), (224, 224), (224, 2304), (2304, 224), (2304, 2304))
METHODS = ('psf', 'aperture', 'psf_corrected', 'aperture_corrected')
DEPTH = .01
MIN_VISITS = 8
HALF = 9


def pool(frames, centers, group, visits, record, label):
    images, tables = [], []
    for j in np.linspace(0, len(frames)-1, 5, dtype=int):
        xy = centers[j][group]
        image, _, _, mask, _ = frames[j]
        keep = []
        for x, y in np.rint(xy).astype(int):
            keep.append(not mask[y-5:y+6, x-5:x+6].any())
        if sum(keep) >= 5:
            images.append(NDData(image, mask=mask))
            tables.append(Table({'x': xy[keep, 0], 'y': xy[keep, 1]}))
    samples = extract_stars(images, tables, size=17)
    if len(samples) < 25:
        raise ValueError(f'Insufficient independent ePSF stamps for {label}')
    with warnings.catch_warnings(record=True) as notices:
        model, _ = EPSFBuilder(oversampling=4, maxiters=7, progress_bar=False)(samples)
    record('train_readiness_psf', 'succeeded', group=label, stamps=len(samples), assigned_stars=len(group),
           warnings=list(set(str(w.message) for w in notices)))
    return model


def common_bounds(origin, ref, wcs, visits, side=WINDOW):
    corners=np.array([[0,0],[0,side-1],[side-1,0],[side-1,side-1]])+origin
    bounds=[]
    for transform,row in zip(wcs,visits,strict=True):
        coords=to_epoch(ref,transform,corners)
        if not np.all(np.isfinite(coords)):
            return None
        lower=np.floor(coords.min(axis=0)).astype(int)-18
        upper=np.ceil(coords.max(axis=0)).astype(int)+19
        if np.any(lower<0) or np.any(upper>row['shape'][::-1]) or np.any(upper-lower>1200):
            return None
        bounds.append((*lower.tolist(),*upper.tolist()))
    return bounds


def native_frame(model, bound):
    left,bottom,right,top=bound
    region=np.s_[bottom:top,left:right]
    image=np.array(model.data[region],dtype=float)
    error=np.array(model.err[region],dtype=float)
    dq=np.array(model.dq[region])
    mask=(dq!=0)|(~np.isfinite(image))|(~np.isfinite(error))|(error<=0)
    _,background,scatter=sigma_clipped_stats(image,mask=mask)
    return (np.where(mask,0,image-background),error,dq,mask,float(scatter)),float(background)


def catalog_selection(frame, bound, ref, wcs, origin, side=WINDOW):
    catalog, xy = sources(frame[0],frame[3],frame[4])
    reference_xy=to_epoch(wcs,ref,xy+bound[:2])
    in_patch=np.all((reference_xy>=origin+22)&(reference_xy<origin+side-22),axis=1)
    brightness=np.asarray(catalog['flux'])
    neighbors=cKDTree(xy).query_ball_point(xy,12.)
    ratios=np.full(len(xy),np.inf)
    for i in np.flatnonzero(in_patch & np.isfinite(brightness) & (brightness>0)):
        x,y=np.rint(xy[i]).astype(int)
        if not frame[3][y-4:y+5,x-4:x+5].any():
            near=[j for j in neighbors[i] if j!=i]
            ratios[i]=np.maximum(np.nan_to_num(brightness[near]),0).sum()/brightness[i]
    for neighbor_flux_limit in (.05,.10,.15,.20):
        chosen=np.flatnonzero(ratios<=neighbor_flux_limit)
        if len(chosen)>=60:
            break
    chosen=chosen[np.argsort(brightness[chosen])[::-1]][:150]
    return reference_xy[chosen],chosen,ratios[chosen],neighbor_flux_limit


def prepare(data, record, patch=None):
    discovery = json.loads((data/'lmc-sample/manifest.json').read_text())
    holdout = json.loads((data/'lmc-holdout/manifest.json').read_text())
    visits = sorted([r for r in discovery+holdout if r['block']==2], key=lambda r: r['utc'])
    if len(visits)!=24 or len({r['visit'] for r in visits})!=24:
        raise ValueError('Expected precisely the verified 24 later-block visits')
    reference = next(r for r in discovery if r['visit']==REFERENCE_VISIT)
    with datamodels.open(data/reference['path']) as model:
        ref = model.meta.wcs
    wcs=[]
    for row in visits:
        with datamodels.open(data/row['path']) as model:
            wcs.append(model.meta.wcs)
    mid=len(visits)//2
    candidates=[]
    with datamodels.open(data/visits[mid]['path']) as model:
        windows = [(origin, WINDOW) for origin in ORIGINS] if patch is None else [patch]
        for origin, side in windows:
            bounds=common_bounds(np.array(origin),ref,wcs,visits,side)
            if bounds is None:
                continue
            frame,_=native_frame(model,bounds[mid])
            positions,ids,ratios,limit=catalog_selection(frame,bounds[mid],ref,wcs[mid],np.array(origin),side)
            record('screen_transit_patch','succeeded', origin=list(origin), side_px=side,
                   eligible_stars=len(ids), max_neighbor_flux_ratio=limit)
            if len(ids):
                candidates.append((len(ids),-limit,-float(np.median(ratios)),origin,side,bounds,positions,ids,ratios))
    if not candidates:
        raise ValueError('No common transit patch with eligible stars')
    count,limit,_,origin,side,bounds,positions,chosen,ratios=max(candidates,key=lambda row: row[:3])
    if count<50:
        raise ValueError(f'Need 50 clean high-contrast stars, best common patch has {count}')
    record('select_high_contrast_stars','succeeded',stars=count,radius_px=12,origin=list(origin),
           side_px=side,max_neighbor_flux_ratio=-limit,median_neighbor_flux_ratio=float(np.median(ratios)))
    frames,exposures,backgrounds=[],[],[]
    for row,bound in zip(visits,bounds,strict=True):
        with datamodels.open(data/row['path']) as model:
            frame,background=native_frame(model,bound)
            exposure=float(model.meta.exposure.effective_exposure_time)
        frames.append(frame)
        exposures.append(exposure)
        backgrounds.append(background)
        record('read_transit_visit','succeeded',visit=row['visit'],bounds=list(bound))
    centers, telemetry = [],[]
    for j,frame in enumerate(frames):
        cat, detected, predicted, shift, count, residual=scene_positions(frame,bounds[j],ref,wcs[j],positions)
        distances,matches=cKDTree(detected).query(predicted)
        # Use a per-source recorded centroid when it agrees with the WCS prediction.
        close=distances<0.7
        xy_j=np.where(close[:,None],detected[matches],predicted)
        centers.append(xy_j)
        sky_frame=backgrounds[j]
        telemetry.append([shift[0],shift[1],sky_frame])
        record('register_transit_visit','succeeded',visit=visits[j]['visit'],matches=count,
               residual_px=residual,centroids_used=int(close.sum()),background=sky_frame)
    groups=[np.arange(i,len(positions),5) for i in range(5)]
    fit=pool(frames, centers, groups[0], visits, record, 'fit')
    truth=pool(frames, centers, groups[1], visits, record, 'independent_injection')
    record('hold_out_transit_targets','succeeded', calibration=len(groups[2]), noise_controls=len(groups[3]),
           targets=len(groups[4]), fit=len(groups[0]), injection=len(groups[1]))
    return visits,np.array(exposures),frames,np.array(centers),np.array(telemetry),groups,fit,truth,chosen,bounds,(origin,side)



def operators(frame, xy, fit, truth, index, correction=None, *, centroid_ablation=False):
    image,error,_,mask,_=frame
    x,y=xy
    ix,iy=np.rint(xy).astype(int)
    dy,dx=np.mgrid[iy-HALF:iy+HALF+1,ix-HALF:ix+HALF+1]
    radius=np.hypot(dx-x,dy-y)
    good=~mask[dy,dx]
    core=radius<=4.5
    annulus=(radius>=6)&(radius<=8.5)&good
    psf_use=(radius<=7.5)&good
    if not np.all(good[core]) or annulus.sum()<35 or psf_use.sum()<85:
        return None
    fit_profile=fit.evaluate(dx,dy,1.,x,y)
    sky=np.stack((np.ones(radius.shape), (dx-x)/HALF,(dy-y)/HALF), axis=-1)
    design=np.column_stack((fit_profile[psf_use],sky[psf_use]))
    sigma=np.where(good,error[dy,dx],0.)
    weighted=design/sigma[psf_use,None]
    operator=np.linalg.pinv(weighted,rcond=1e-10)[0]/sigma[psf_use]
    psf_weights=np.zeros(radius.shape)
    psf_weights[psf_use]=operator
    aperture=core.astype(float)-annulus*float(core.sum())/annulus.sum()
    signed=1 if index%2 else -1
    injected=np.maximum(truth.evaluate(dx,dy,1.,x+.06*signed,y-.06*signed),0.)
    injected/=injected.sum()
    weights=np.array([psf_weights,aperture])
    flux=weights.reshape((2,-1))@image[dy,dx].ravel()
    uncertainty=np.sqrt((weights**2).reshape((2,-1))@sigma.ravel()**2)
    if not np.all(np.isfinite(flux)) or np.any(flux<=0) or not np.all(np.isfinite(uncertainty)):
        return None
    linear_weights=weights.reshape((2,-1))
    adjustment=np.zeros(2)
    if correction is not None:
        delta=correction[dy,dx]
        used=np.any(weights!=0,axis=0)
        if not np.all(np.isfinite(delta[used])):
            return None
        adjustment=linear_weights @ np.where(used,delta,0.).ravel()
        if not np.all(flux+adjustment>0):
            return None
    gradient=None
    if centroid_ablation:
        epsilon=.05
        x_gradient=(fit.evaluate(dx,dy,1.,x+epsilon,y)-fit.evaluate(dx,dy,1.,x-epsilon,y))/(2*epsilon)
        y_gradient=(fit.evaluate(dx,dy,1.,x,y+epsilon)-fit.evaluate(dx,dy,1.,x,y-epsilon))/(2*epsilon)
        extended=np.column_stack((design,x_gradient[psf_use],y_gradient[psf_use]))
        weighted_gradient=extended/sigma[psf_use,None]
        gradient_operator=np.linalg.pinv(weighted_gradient,rcond=1e-10)[0]/sigma[psf_use]
        rate=float(gradient_operator @ image[dy,dx][psf_use])
        uncertainty_gradient=float(np.linalg.norm(gradient_operator*sigma[psf_use]))
        throughput=float(gradient_operator @ injected[psf_use])
        if not np.isfinite(rate) or rate<=0 or not np.isfinite(uncertainty_gradient):
            return None
        gradient=(rate,uncertainty_gradient,throughput)
    return flux,uncertainty,linear_weights @ injected.ravel(),adjustment,gradient


def extract(data, frames, centers, fit, truth, visits, bounds, record, *, ramp_ablation, centroid_ablation):
    shape=(*centers.shape[:2],2)
    flux,error,response,adjustments=(np.full(shape,np.nan) for _ in range(4))
    alternate=tuple(np.full(shape,np.nan) for _ in range(3)) if centroid_ablation else None
    for j,frame in enumerate(frames):
        correction=None
        if ramp_ablation:
            left,bottom,right,top=bounds[j]
            with datamodels.open(data/visits[j]['path']) as model:
                if getattr(model,'dumo',None) is None:
                    raise ValueError(f'Missing DUMO in {visits[j]["visit"]}')
                correction=np.asarray(model.dumo[bottom:top,left:right],dtype=float)
        for i,xy in enumerate(centers[j]):
            out=operators(frame,xy,fit,truth,j,correction,centroid_ablation=centroid_ablation)
            if out is not None:
                flux[j,i],error[j,i],response[j,i],adjustments[j,i],gradient=out
                if alternate is not None:
                    for alternate_array,baseline_array,value in zip(alternate,(flux,error,response),gradient,strict=True):
                        alternate_array[j,i]=[value,baseline_array[j,i,1]]
        record('extract_native_flux','succeeded',visit=visits[j]['visit'],clean=int(np.isfinite(flux[j,:,0]).sum()))
    return flux,error,response,adjustments,alternate


def fit_correction(values, noise, telemetry):
    good=np.isfinite(values)&np.isfinite(noise)&(noise>0)
    norm_flux=np.nanmedian(values[good]) if good.any() else np.nan
    if good.sum()<MIN_VISITS:
        return values.copy(),np.eye(len(values))
    design=telemetry[good]
    weights=1/noise[good]**2
    operator=np.eye(len(values))
    # Predict each epoch from other epochs. A ridge penalty and centering
    # stabilize the regression, and the constant flux is left untouched.
    for j in np.flatnonzero(good):
        train=good.copy(); train[j]=False
        x=telemetry[train]
        w=1/noise[train]**2
        center=np.average(x,axis=0,weights=w)
        z=x-center
        ridge=np.eye(z.shape[1])*np.median(w)*4
        gain=(telemetry[j]-center) @ np.linalg.solve(z.T@(w[:,None]*z)+ridge,z.T*w)
        operator[j,train]-=gain-gain.sum()*w/w.sum()
    return operator@np.where(good,values,norm_flux),operator


def calibrate(raw, errors, calibration, telemetry, clock, record):
    flux=raw.copy()
    error=errors.copy()
    scales=[]
    for m in range(2):
        calibration_flux=raw[:,calibration,m]
        calibration_flux=calibration_flux[:, np.isfinite(calibration_flux).any(axis=0)]
        control=calibration_flux/np.nanmedian(calibration_flux,axis=0)
        scale=np.nanmedian(control,axis=1)
        if np.any(np.isfinite(control).sum(axis=1)<5) or not np.all(np.isfinite(scale)&(scale>0)):
            raise ValueError('Insufficient independent controls for epoch calibration')
        scales.append(scale)
        flux[:,:,m]/=scale[:,None]
        error[:,:,m]/=scale[:,None]
    center=np.median(telemetry,axis=0)
    standard=np.maximum(np.std(telemetry,axis=0),1e-8)
    regressors=(telemetry-center)/standard
    corrected=flux.copy()
    op=np.empty((2,flux.shape[1],len(clock),len(clock)))
    for m in range(2):
        for i in range(flux.shape[1]):
            values,operator=fit_correction(flux[:,i,m],error[:,i,m],regressors)
            corrected[:,i,m]=np.where(np.isfinite(flux[:,i,m]),values,np.nan)
            op[m,i]=operator
    record('calibrate_lmc_controls','succeeded', ensemble_size=len(calibration), method='independent ensemble median',
           detrending='leave-one-epoch-out regression on global pointing and background')
    return np.concatenate((flux,corrected),axis=-1), error, np.array(scales),op


def noise_summary(flux, hours, stars):
    nightly, all_bins={1:[],2:[]},[]
    at_visit=[]
    for i in stars:
        good=np.isfinite(flux[:,i])
        if good.sum()<MIN_VISITS:
            continue
        ratios=flux[good,i]/np.median(flux[good,i])-1
        at_visit.append(float(1.4826*np.median(np.abs(ratios-np.median(ratios)))))
        for interval in nightly:
            bins=np.floor(hours[good]/interval).astype(int)
            for b in np.unique(bins):
                if (bins==b).sum()>=2:
                    nightly[interval].append(float(np.mean(ratios[bins==b])))
    return dict(sources=len(at_visit),
                median_mad=(float(np.median(at_visit)) if at_visit else None),
                binned_rms={str(k):float(np.sqrt(np.mean(np.square(v)))) if v else None for k,v in nightly.items()},
                bins={str(k):len(v) for k,v in nightly.items()})


def evaluate(flux,error,response,scales,operator,hours,widths,groups,ids,record, *, injection_rates=None):
    injected_params, templates=transit_templates(hours,widths,PERIODS,INJECT_PHASES)
    search_params, bank_templates=transit_templates(hours,widths,SEARCH_PERIODS,SEARCH_PHASES)
    noise,rows,controls=[],[],[]
    for m,method in enumerate(METHODS):
        col=m%2
        calibration_stats=noise_summary(flux[:,:,m],hours,groups[3])
        target_stats=noise_summary(flux[:,:,m],hours,groups[4])
        if calibration_stats['median_mad'] is None:
            raise ValueError(f'No usable noise controls for {method}')
        floor=max(0.0005,calibration_stats['median_mad'])
        noise.append({'method':method,'noise_floor':floor,'calibration_repeatability':calibration_stats,
                      'test_star_repeatability':target_stats})
        for i in groups[4]:
            good=np.isfinite(flux[:,i,m]) & np.isfinite(error[:,i,col]) & (error[:,i,col]>0)
            bank=None
            if injection_rates is None:
                fit_reference=np.nanmedian(flux[:,i,0]) if np.isfinite(flux[:,i,0]).any() else np.nan
            else:
                fit_reference=injection_rates.get(int(i),np.nan)
            if good.sum()>=MIN_VISITS and np.isfinite(fit_reference):
                ref=np.median(flux[good,i,m])
                value=flux[good,i,m]/ref
                uncertainty=np.hypot(error[good,i,col]/ref,floor)
                bank=search_bank(bank_templates,search_params,good,uncertainty)
            null,_=detect(bank,np.empty(0) if bank is None else value)
            controls.append({'method':method,'star':int(ids[i]),'usable':int(good.sum()),
                             'searched':bank is not None,'alert':null['flag']})
            response_scale=fit_reference*np.nan_to_num(response[:,i,col])/scales[col]
            for (period,duration,phase),template in zip(injected_params,templates,strict=True):
                enough=bool(bank is not None and viable(template[good]))
                recovered=correct_period=known=False
                gain=None
                if enough:
                    delta=-DEPTH*response_scale*template
                    if m>=2:
                        delta=operator[col,i]@delta
                    simulated=value+delta[good]/ref
                    result,shape=detect(bank,simulated)
                    overlap=np.count_nonzero((shape>=.5)&(template[good]>=.5))/np.count_nonzero(
                        (shape>=.5)|(template[good]>=.5))
                    recovered=bool(result['flag'] and not null['flag'] and overlap>=.8)
                    correct_period=bool(recovered and abs(result['period_hr']/period-1)<=.1)
                    coeff,_=profile_templates(template[good],uncertainty)
                    score=float(coeff@simulated)
                    original=float(coeff@value)
                    known=bool(score>=norm.isf(.01)>original)
                    gain=score-original
                rows.append({'method':method,'star':int(ids[i]),'period_hr':float(period),
                             'duration_hr':float(duration),'phase':float(phase),'evaluable':enough,
                             'blind_recovered':recovered,'correct_period':correct_period,
                             'fixed_timing_recovered':known,'snr_gain':gain,
                             'blind_threshold_snr':bank[-1] if enough else None})
        record('compare_transit_method','succeeded',**noise[-1])
    return rows,controls,noise


def summarize(rows, controls, noise, record):
    metrics={}
    for method in METHODS:
        trials=[r for r in rows if r['method']==method]
        null=[r for r in controls if r['method']==method and r['searched']]
        gains=[r['snr_gain'] for r in trials if r['snr_gain'] is not None]
        metrics[method]={'trials':len(trials),'evaluable':sum(r['evaluable'] for r in trials),
                         'blind_recovered':sum(r['blind_recovered'] for r in trials),
                         'correct_period':sum(r['correct_period'] for r in trials),
                         'fixed_timing_recovered':sum(r['fixed_timing_recovered'] for r in trials),
                         'searched_controls':len(null),'false_alerts':sum(r['alert'] for r in null),
                         'median_snr_gain':float(np.median(gains)) if gains else None}
        record('write_lmc_method_result','succeeded',method=method,**metrics[method])
    return {'noise':noise,'methods':metrics}


def run(data,out,record, *, ramp_ablation=False, centroid_ablation=False, patch=None):
    visits,widths,frames,centers,telemetry,groups,fit,truth,ids,bounds,(origin,side)=prepare(data,record,patch)
    raw,errors,response,adjustments,alternate=extract(
        data,frames,centers,fit,truth,visits,bounds,record,
        ramp_ablation=ramp_ablation,centroid_ablation=centroid_ablation)
    clock=np.array([datetime.fromisoformat(r['utc']).timestamp() for r in visits])
    hours=(clock-clock[0])/3600+widths/7200
    report={'visits':[r['visit'] for r in visits],'span_hours':float((clock[-1]-clock[0])/3600),
            'patch':{'origin':list(origin),'side_px':side,'eligible_stars':len(ids)},
            'median_gap_minutes':float(np.median(np.diff(clock))/60)}
    arms={'baseline':(raw,errors,response,'')}
    if ramp_ablation:
        arms['data_plus_dumo']=(raw+adjustments,errors,response,'_dumo')
    if centroid_ablation:
        arms['psf_gradients']=(*alternate,'_psf_gradients')
    injection_rates=None
    for arm,(flux_input,uncertainties,transfer,suffix) in arms.items():
        def arm_log(stage,status,**details):
            record(stage,status,ramp_arm=arm,**details)

        flux,error,scales,op=calibrate(flux_input,uncertainties,groups[2],telemetry,clock,arm_log)
        if centroid_ablation and arm=='baseline':
            injection_rates={int(i):float(np.nanmedian(flux[:,i,0])) for i in groups[4]
                             if np.isfinite(flux[:,i,0]).any()}
        trials,controls,noise=evaluate(flux,error,transfer,scales,op,hours,widths/3600,groups,ids,
                                       arm_log,injection_rates=injection_rates)
        csv_output(out/f'transit_trials{suffix}.csv',trials)
        csv_output(out/f'transit_controls{suffix}.csv',controls)
        metrics=summarize(trials,controls,noise,arm_log)
        if arm=='baseline':
            report.update(metrics)
        else:
            report[arm]=metrics
    write_json(out/'lmc_readiness.json',report)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--patch',type=int,nargs=3,metavar=('X','Y','SIDE'),
                        help='Evaluate one preselected reference-detector window')
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--ramp-ablation',action='store_true',
                       help='Compare science data with data plus DUMO using the same DQ masks')
    modes.add_argument('--centroid-ablation',action='store_true',
                       help='Test fitting small centroid shifts as PSF derivative nuisance terms')
    args=parser.parse_args()
    patch=None
    if args.patch is not None:
        x,y,side=args.patch
        if min(x,y)<0 or not 64<=side<=WINDOW:
            parser.error('--patch needs a nonnegative origin and a side from 64 to 1024 pixels')
        patch=((x,y),side)
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','lmc_transit_readiness') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            run(args.data,args.output,record,ramp_ablation=args.ramp_ablation,
                centroid_ablation=args.centroid_ablation,patch=patch)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
