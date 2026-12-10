"""Audit the bright Roman visit and test pointing and background corrections."""

import argparse
import json
from pathlib import Path
import signal

import numpy as np
from roman_datamodels import datamodels
from roman_datamodels.dqflags import pixel
from scipy.ndimage import binary_dilation
from scipy.spatial import cKDTree

from expanded_sample import stop,write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import REFERENCE_VISIT,existing_products
import roman_dense_photometry as dense
from roman_precision_followup import (CUT, DIAGNOSTIC_STAR, PATCH, SUSPECT_VISIT,
                                     detrend, read_rows, summarize)
from roman_visit_precision import aperture,aperture_geometry,differential,mad
from validate_source import csv_output

METHODS = ('forced_4p25','pointing_corrected','neighbor_masked_sky','dq_margin_sky',
           'guarded_sky','guarded_sky_and_pointing')


def mask_bits(array):
    bits = int(np.bitwise_or.reduce(array,initial=0))
    return bits,'|'.join(flag.name for flag in pixel if bits & int(flag.value))


def target_footprint(frame,center,radius):
    geometry = aperture_geometry(frame[0].shape,center,radius)
    if geometry is None:
        return {}
    region,_,_,distance,area = geometry
    dq = frame[2][region]
    counts = {}
    for name,mask in (('aperture',area>0),('sky_ring',(distance>=7)&(distance<=10)),
                      ('within_11',distance<=11)):
        value,flags = mask_bits(dq[mask])
        counts.update({f'{name}_flagged':int(np.count_nonzero(dq[mask])),
                       f'{name}_bits':value,f'{name}_flags':flags})
    return counts


def sky_exclusions(frame,center,neighbors):
    stamp = aperture_geometry(frame[0].shape,center,4.25)
    if stamp is None:
        return None,None
    region,xx,yy,_,_ = stamp
    flag_margin = binary_dilation(frame[2][region]!=0)
    source_mask = np.zeros_like(flag_margin)
    if len(neighbors):
        x,y = neighbors.T
        source_mask = np.any((xx[...,None]-x)**2+(yy[...,None]-y)**2 <= 2.5**2,axis=-1)
    return source_mask,flag_margin


def measurements(rows,data,archive,stars,record):
    lookup = existing_products(archive)
    with datamodels.open(archive/lookup[REFERENCE_VISIT]['path']) as model:
        ref = model.meta.wcs
    positions,ids,_,groups,_,_ = dense.reference_catalog(archive,ref,PATCH,record,patch_origin=(2304,2304))
    j, = np.flatnonzero(ids==DIAGNOSTIC_STAR)
    wanted = np.unique(np.r_[groups[2],np.flatnonzero(np.isin(ids,stars)),j])
    _,truth = dense.independent_psfs(data,rows[:CUT],ref,PATCH,positions,ids,groups,record)
    neighbors = cKDTree(positions).query_ball_point(positions[ids[wanted]],16.)
    mapped = {k:np.array([i for i in v if i!=ids[k]],dtype=int) for k,v in zip(wanted,neighbors,strict=True)}
    nominal = np.full((len(rows),len(ids),3),np.nan)
    guarded = np.full_like(nominal,np.nan)
    neighbor_masked = np.full_like(nominal,np.nan)
    dq_margin = np.full_like(nominal,np.nan)
    tracked = np.full_like(nominal,np.nan)
    covariates = np.full((len(rows),len(ids),5),np.nan)
    audit = []
    for i,row in enumerate(rows):
        frame,wcs,bounds,sky = dense.load_patch(data/row['cutout'],PATCH)
        centers,cat,shift,matches,residual = dense.geometry(frame,bounds,ref,wcs,positions,ids)
        fixed = cat[ids]
        off = centers - fixed
        phase = 2*np.pi*fixed
        covariates[i] = np.column_stack((np.sin(phase),np.cos(phase),np.linalg.norm(off,axis=1)))
        original,alternative = {},{}
        for k in wanted:
            nominal[i,k] = aperture(frame,fixed[k],truth,4.25,diagnostics=original if k==j else None)
            source_mask,flag_margin = sky_exclusions(frame,fixed[k],cat[mapped[k]])
            if source_mask is None:
                continue
            neighbor_masked[i,k] = aperture(frame,fixed[k],truth,4.25,sky_exclude=source_mask)
            dq_margin[i,k] = aperture(frame,fixed[k],truth,4.25,sky_exclude=flag_margin)
            guarded[i,k] = aperture(frame,fixed[k],truth,4.25,sky_exclude=source_mask|flag_margin,
                                    diagnostics=alternative if k==j else None)
            tracked[i,k] = aperture(frame,centers[k],truth,3.5)
        point = fixed[j]+bounds[:2]
        entry = {'visit':row['visit'],'utc':row['utc'],'patch_sky':sky,'target_x':float(point[0]),
                 'target_y':float(point[1]),'phase_x':float(point[0]%1),'phase_y':float(point[1]%1),
                 'registration_dx':float(shift[0]),'registration_dy':float(shift[1]),
                 'registration_residual_px':float(residual),'registration_matches':int(matches),
                 'tracked_minus_fixed_x':float(off[j,0]),'tracked_minus_fixed_y':float(off[j,1])}
        for label,parts in (('nominal',original),('guarded',alternative)):
            for key in ('gross_flux','sky_subtraction','aperture_area','sky_samples'):
                entry[f'{label}_{key}'] = parts.get(key)
            entry[f'{label}_local_sky'] = (sky+parts['sky_subtraction']/parts['aperture_area']
                                          if parts else None)
        for name,center,radius in (('fixed',fixed[j],4.25),('tracked',centers[j],3.5)):
            entry.update({f'{name}_{key}':value for key,value in target_footprint(frame,center,radius).items()})
        audit.append(entry)
        record('measure_pointing_sky_and_dq','succeeded',visit=row['visit'],matches=int(matches))
    return nominal,neighbor_masked,dq_margin,guarded,tracked,covariates,audit,ids,groups,j


def describe(audit, series, raw, tracked, refs, index, record, output):
    # Normalize to the same original held-out blocks used to report the bright visit.
    first_test = np.flatnonzero(np.arange(CUT)//6 % 2==1)
    for label,(flux,_,_) in series.items():
        target = flux[:,index]
        norm = np.nanmedian(target[first_test])
        reference = flux[:,refs]
        normalized = reference/np.nanmedian(reference[first_test],axis=0)
        for i,row in enumerate(audit):
            row[f'{label}_residual'] = float(target[i]/norm-1) if np.isfinite(target[i]) else None
            controls = normalized[i,np.isfinite(normalized[i])]
            row[f'{label}_reference_scatter'] = mad(controls) if len(controls)>1 else None
    target = series[METHODS[0]][0][:,index]
    for i,row in enumerate(audit):
        original = raw[i,index,0]
        track = tracked[i,index,0]
        row['raw_fixed_flux'] = float(original) if np.isfinite(original) else None
        row['raw_tracked_flux'] = float(track) if np.isfinite(track) else None
        row['ensemble_throughput'] = float(original/target[i]) if np.isfinite(original/target[i]) else None
    # Always emit the same CSV columns even if a footprint is absent in one epoch.
    columns = list(dict.fromkeys(key for row in audit for key in row))
    csv_output(output/'2795_visit_audit.csv',[{key:row.get(key) for key in columns} for row in audit])
    suspect, = [r for r in audit if r['visit']==SUSPECT_VISIT]
    comparison = {}
    keys = ['patch_sky','nominal_local_sky','guarded_local_sky','registration_residual_px',
            'tracked_minus_fixed_x','tracked_minus_fixed_y','fixed_sky_ring_flagged',
            'nominal_sky_subtraction','raw_fixed_flux','ensemble_throughput']
    for key in keys:
        value = suspect.get(key)
        population = np.array([row[key] for row in audit if row.get(key) is not None])
        if value is None or len(population)==0:
            continue
        normal = float(np.median(population))
        comparison[key] = {'visit_value':value,'median':normal,'mad':mad(population),
                           'n_at_least_as_far_from_median':int(np.count_nonzero(abs(population-normal)>=abs(value-normal))),
                           'n':len(population)}
    record('diagnose_bright_visit','succeeded',visit=SUSPECT_VISIT,measured=suspect,comparison=comparison)
    return suspect,comparison


def run(data,archive,manifest,frozen_path,output,record):
    frozen = json.loads(frozen_path.read_text())
    rows,times = read_rows(data,manifest,2*CUT,record)
    if [row['visit'] for row in rows[:CUT]]!=frozen['development_visits']:
        raise ValueError('Training visits differ from the frozen precision benchmark')
    raw,neighbors,flags,guarded,tracked,covariates,audit,ids,groups,star = measurements(
        rows,data,archive,frozen['stars'],record)
    train = np.flatnonzero(np.arange(CUT)//6 % 2==0)
    test = np.flatnonzero(np.arange(CUT)//6 % 2==1)
    new = np.arange(CUT,len(rows))
    chosen = np.flatnonzero(np.isin(ids,frozen['stars']))
    if len(chosen)!=len(frozen['stars']):
        raise ValueError('Frozen stars differ from the current catalog')
    base = differential(raw,groups[2],train,True)
    masked_sources = differential(neighbors,groups[2],train,True)
    masked_flags = differential(flags,groups[2],train,True)
    sky = differential(guarded,groups[2],train,True)
    methods = dict(zip(METHODS,(base,detrend(base,covariates,train),masked_sources,masked_flags,
                               sky,detrend(sky,covariates,train)),strict=True))
    methods['tracked_3p5'] = differential(tracked,groups[2],train,True)
    suspect,comparison = describe(audit,methods,raw,tracked,groups[2],star,record,output)
    results = {}
    for label,epochs in (('original_evaluation',test), ('appended_visits',new), ('combined_evaluation',np.r_[test,new])):
        per_star,summary = summarize(methods,ids,chosen,times,epochs)
        csv_output(output/f'{label}_precision.csv',per_star)
        results[label] = summary
        record('test_pointing_and_sky_corrections','succeeded',segment=label,methods=summary)
    write_json(output/'roman_bright_visit_audit.json',{
        'target_star':DIAGNOSTIC_STAR,'visit':SUSPECT_VISIT,'visits':len(rows),
        'same_sequence_followup':True,'no_visits_manually_removed':True,
        'bright_visit':suspect,'telemetry_comparison':comparison,'results':results,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--archive',type=Path,default=Path('/archive'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--manifest',type=Path,default=Path('/data/manifest.json'))
    parser.add_argument('--frozen',type=Path,required=True)
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','roman_precision_visit_audit') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            run(args.data,args.archive,args.manifest,args.frozen,args.output,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
