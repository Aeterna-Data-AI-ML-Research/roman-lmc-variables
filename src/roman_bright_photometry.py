"""Compare native aperture and joint ePSF depth precision on bright Roman stars."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sqlite3

import numpy as np
from roman_datamodels.dqflags import pixel
from scipy.spatial import cKDTree

from expanded_sample import write_json
from kepler_native_transits import registered_centers
from progress import progress_run
from real_photometry import resource_log, sources
import roman_dense_photometry as dense
from roman_dense_cutouts import sha
from roman_depth_precision import cut_stamp
from roman_repeated_transits import DEPTH, fit_events, overlap
from roman_visit_precision import aperture, differential
from validate_source import csv_output

QUALIFICATION = 30
PATCHES = ('development', 'holdout')
COHORT_SIZE = 120
METHODS = ('weighted_aperture_3px', 'weighted_joint_epsf')
SATURATED = int(pixel.SATURATED)
BIN_NAMES = ('lower', 'middle', 'bright')
CROWD = ('isolated', 'blended')


def clean_core(frame, xy):
    if not np.isfinite(xy).all():
        return False
    x, y = np.rint(xy).astype(int)
    if not (10 <= x < frame[0].shape[1]-10 and 10 <= y < frame[0].shape[0]-10):
        return False
    yy, xx = np.mgrid[y-5:y+6,x-5:x+6]
    core = np.hypot(xx-xy[0],yy-xy[1]) <= 4.5
    dq = frame[2][yy[core],xx[core]]
    return not (dq & SATURATED).any() and not frame[3][yy[core],xx[core]].any()


def discover(data, rows, patch, record):
    frame, wcs, bounds, _ = dense.load_patch(data/rows[0]['cutout'],patch)
    catalog, xy = sources(frame[0],frame[3],frame[4])
    flux = np.maximum(np.nan_to_num(np.asarray(catalog['flux']),posinf=0.),0.)
    nearby = cKDTree(xy).query_ball_point(xy,12.)
    neighbor_flux = np.array([flux[idx].sum() for idx in nearby])-flux
    ratio = np.divide(neighbor_flux,flux,out=np.full(len(xy),np.inf),where=flux>0)
    inside = np.all((xy>=20)&(xy<np.array(frame[0].shape[::-1])-20),axis=1)
    selected = np.flatnonzero(inside & ((ratio<=.05)|((ratio>=.25)&(ratio<=1.5))))
    selected = selected[np.argsort(-flux[selected],kind='stable')]
    isolated = selected[ratio[selected]<=.05]
    blended = selected[ratio[selected]>=.25]
    # Look distinctly deeper here than the final population so flagged bright
    # cores can be removed before enforcing the per-class sample limit.
    isolated, blended = isolated[:COHORT_SIZE*3], blended[:COHORT_SIZE*2]
    sky = np.asarray(wcs(*(xy+np.asarray(bounds[:2])).T))
    ids = np.r_[isolated,blended]
    visits = np.unique(np.linspace(0,QUALIFICATION-1,7,dtype=int))
    clean = np.zeros((len(visits),len(xy)),bool)
    saturated = np.zeros(len(xy),bool)
    stamps = {}
    for k,i in enumerate(visits):
        frame, wcs, bounds, _ = dense.load_patch(data/rows[i]['cutout'],patch)
        predicted,tracked,_ = registered_centers(frame,wcs,{'bounds':bounds[:2]},sky[:,ids])
        for j,force,track in zip(ids,predicted,tracked,strict=True):
            if not np.isfinite(force).all():
                continue
            x,y = np.rint(force).astype(int)
            core = frame[2][max(0,y-4):y+5,max(0,x-4):x+5]
            saturated[j] |= bool((core & SATURATED).any())
            clean[k,j] = clean_core(frame,force)
            if clean[k,j] and ratio[j]<=.05:
                sample = dense.psf_samples(frame,track)
                if sample is not None:
                    stamps.setdefault(int(j),[]).append(sample)
    good = (clean.sum(axis=0)>=5)&~saturated
    isolated, blended = isolated[good[isolated]],blended[good[blended]]
    eligible_psf = np.array([j for j in isolated if int(j) in stamps],dtype=int)
    training,inject,ensemble = [eligible_psf[k::7][:36] for k in range(3)]
    excluded = np.r_[training,inject,ensemble]
    if len(ensemble)<5:
        raise ValueError('Too few comparison stars in '+patch)
    targets = np.r_[isolated[~np.isin(isolated,excluded)][:COHORT_SIZE],blended[:COHORT_SIZE]]
    fit,truth = (dense.median_epsf([s for j in group for s in stamps[int(j)]],set(group),record,
                                 patch+'_'+name)
                 for name,group in [('fit',training),('inject',inject)])
    neighbors = {int(j): np.array(sorted((int(k) for k in nearby[j] if
                 k!=j and flux[k]>=.02*flux[j]),key=lambda k:-flux[k])[:5],dtype=int)
                 for j in np.r_[targets,ensemble]}
    screen = dict(detections=len(xy), screened=len(ids), flagged_saturated=int(saturated[ids].sum()),
                  qualified_clean_isolated=len(isolated),qualified_clean_blended=len(blended),
                  ensemble=len(ensemble), psf_training=len(training), injection_training=len(inject),
                  targets=len(targets))
    record('lock_qualification_catalog','succeeded',patch=patch,**screen)
    return dict(patch=patch,sky=sky,flux=flux,ratio=ratio,targets=targets,ensemble=ensemble,fit=fit,
                truth=truth,neighbors=neighbors,screen=screen)


def extraction(frame, center, neighbors, fit, truth, epoch):
    return np.array([aperture(frame,center,fit,3.),dense.fit_rate(frame,center,neighbors,fit,truth,epoch)])


def measure(data, rows, t, widths, windows, scene, catalog, record):
    patch = scene['patch']
    wanted = np.r_[scene['ensemble'],scene['targets']]
    ensemble_index = np.arange(len(scene['ensemble']))
    positions = np.unique(np.r_[wanted,*scene['neighbors'].values()])
    sky = scene['sky'][:,positions]
    index = {id_:i for i,id_ in enumerate(positions)}
    neighbors = {j:np.array([index[k] for k in ids],dtype=int) for j,ids in scene['neighbors'].items()}
    fit,truth = scene['fit'],scene['truth']
    raw = np.full((2,len(rows),len(wanted),3),np.nan)
    df = np.full((2,len(windows),len(rows),len(wanted)),np.nan)
    duration = 60/1440
    fractions = np.array([overlap(t,2.,c,duration,widths) for c in windows])
    for i,row in enumerate(rows):
        frame,wcs,bounds,_ = dense.load_patch(data/row['cutout'],patch)
        force,_,_ = registered_centers(frame,wcs,{'bounds':bounds[:2]},sky)
        for k,j in enumerate(wanted):
            center = force[index[j]]
            if not clean_core(frame,center):
                continue
            near = force[neighbors[j]]
            if not np.isfinite(near).all():
                continue
            raw[:,i,k] = extraction(frame,center,near,fit,truth,i)
            affected = np.flatnonzero(fractions[:,i]>0)
            total_rate = raw[1,i,k,0]
            if i<QUALIFICATION or k<len(ensemble_index) or not len(affected) or not(total_rate>0):
                continue
            stamp,local = cut_stamp(frame,center)
            yy,xx = np.indices(stamp[0].shape)
            d = .06 if i%2 else -.06
            template = np.maximum(truth.evaluate(xx,yy,1.,local[0]+d,local[1]-d),0.)
            if template.sum()<=0:
                continue
            unit_signal = np.where(stamp[3],0.,template/template.sum())*DEPTH*total_rate
            for w in affected:
                dimmed = (stamp[0]-unit_signal*fractions[w,i],*stamp[1:])
                df[:,w,i,k] = extraction(dimmed,local,near-center+local,fit,truth,i)[:,0]-raw[:,i,k,0]
        if (i+1)%12==0:
            record('extract_paired_native_fluxes','succeeded',patch=patch,visits=i+1)
    # The two methods use separate measured ensemble fluxes on the same stars.
    series = np.array([differential(r,ensemble_index,np.arange(QUALIFICATION),True) for r in raw])
    output = []
    for k,j in enumerate(wanted):
        if j not in catalog:
            continue
        for w,center in enumerate(windows):
            f,e,_ = series[:,:,:,k].transpose(1,0,2)
            valid = (f>0)&(e>0)&np.isfinite(e)&(np.isfinite(df[:,w,:,k])|(fractions[w]==0))
            valid[:,:QUALIFICATION] = False
            trial = fit_pair(t,widths,center,duration,f,e,valid.all(axis=0),df[:,w,:,k],raw[:,:,k,0])
            for m,method in enumerate(METHODS):
                output.append(dict(**catalog[j],method=method,window=w,center_minutes=float(center*1440),
                                   paired=trial is not None,**(trial[m] if trial else {})))
    return output


def fit_pair(t,widths,center,duration,flux,error,keep,difference,raw):
    # Fit event depths with a separate linear baseline and the measured
    # integration time for each exposure.
    distance = t-center
    keep &= abs(distance)<=1.5*duration
    fraction = np.clip(((widths+duration)/2-abs(distance))/widths,0.,1.)
    before = (distance<0)&(fraction==0)&keep
    after = (distance>0)&(fraction==0)&keep
    if min(before.sum(),after.sum())<2 or fraction[keep].sum()<.65*duration/np.median(np.diff(t)):
        return None
    fit = np.column_stack((np.ones(keep.sum()),distance[keep]/duration,-fraction[keep]))
    results = []
    for f,e,df,r in zip(flux,error,difference,raw,strict=True):
        scale = np.median(f[before|after])
        y,sigma = f[keep]/scale,e[keep]/scale
        operator = np.linalg.pinv(fit/sigma[:,None])[2]/sigma
        control = operator@y
        changed = operator@(y+np.nan_to_num(df[keep])*y/r[keep])
        results.append(dict(control=float(control),injected=float(changed),formal=float(np.linalg.norm(operator*sigma)),
                            response=float((changed-control)/DEPTH),valid_visits=int(keep.sum())))
    return results


def summarize(rows, config, *, absolute_bright_only=True):
    eligible = [r for r in rows if r['paired']]
    response = {}
    results = []
    per_star = []
    for method in METHODS:
        for crowd in CROWD:
            training = [r for r in eligible if r['role']=='response_calibration' and r['method']==method and r['crowding']==crowd]
            for brightness in BIN_NAMES:
                local = [r for r in training if r['brightness']==brightness]
                # Use the same crowd class when a stratum lacks four separate stars.
                use = local if len({r['star'] for r in local})>=4 else training
                gain = float(np.median([r['response'] for r in use])) if use else float('nan')
                if np.isfinite(gain) and gain>0:
                    response[method,crowd,brightness] = float(gain)
                evaluation = [r for r in rows if r['role']=='evaluation' and r['method']==method
                              and r['crowding']==crowd and r['brightness']==brightness]
                linked = defaultdict(list)
                for r in evaluation:
                    if r['paired'] and np.isfinite(gain) and gain>0:
                        linked[r['star']].append(r)
                summary = []
                for star,events in linked.items():
                    if len(events)<2:
                        continue
                    formal = float(np.median([r['formal'] for r in events]))/gain*100
                    rms = float(np.sqrt(np.mean([r['control']**2 for r in events])))/gain*100
                    depth = float(np.median([r['injected']-r['control'] for r in events]))/gain*100
                    summary.append(dict(star=star,method=method,crowding=crowd,brightness=brightness,
                                        pairs=len(events),formal_pp=formal,empirical_pp=rms,ratio=rms/formal,
                                        recovered_depth_pp=depth))
                per_star.extend(summary)
                stat = lambda key: float(np.median([r[key] for r in summary])) if summary else None
                ratio = stat('ratio')
                results.append(dict(method=method,crowding=crowd,brightness=brightness,
                                    scheduled_stars=len({r['star'] for r in evaluation}),scored_stars=len(summary),
                                    scheduled_trials=len(evaluation),paired_trials=sum(r['paired'] for r in evaluation),
                                    training_stars=len({r['star'] for r in use}),median_response=response.get((method,crowd,brightness)),
                                    response_pooled_over_brightness=use is training,
                                    formal_pp=stat('formal_pp'),empirical_pp=stat('empirical_pp'),
                                    empirical_formal_ratio=ratio,recovered_depth_pp=stat('recovered_depth_pp'),
                                    relative_gate='unevaluated' if ratio is None else
                                    ('pass' if ratio<=config['median_empirical_to_formal_limit'] else 'fail')))
    absolute = []
    for method in METHODS:
        qualified = [r for r in per_star if r['method']==method and r['crowding']=='isolated'
                     and (not absolute_bright_only or r['brightness']=='bright') and r['formal_pp']<=config['bright_isolated_unsaturated_formal_error_limit_pp']]
        scatter = float(np.median([r['empirical_pp'] for r in qualified])) if qualified else None
        limit = config['bright_isolated_unsaturated_empirical_scatter_limit_pp']
        absolute.append(dict(method=method,eligible=len(qualified),stars_meeting_target=sum(r['empirical_pp']<=limit for r in qualified),
                             median_empirical_pp=scatter,gate='unevaluated' if scatter is None else
                             ('pass' if scatter<=limit else 'fail'),stars=qualified))
    return results,absolute,per_star


def run(data,output,record):
    config_path = Path('/criteria.json')
    config = json.loads(config_path.read_text())
    manifest = data/'manifest.json'
    rows = json.loads(manifest.read_text())['visits']
    if len(rows)!=120 or len({r['visit'] for r in rows})!=120:
        raise ValueError('Expected 120 unique WFI09 exposures')
    for i,row in enumerate(rows):
        if row['detector']!='WFI09' or row['filter']!='F146' or sha(data/row['cutout'])!=row['cutout_sha256']:
            raise ValueError(f"Visit did not verify {row['visit']}")
        if (i+1)%24==0:
            record('verify_dense_inputs','succeeded',products=i+1)
    from datetime import datetime
    widths = np.array([r['exposure_seconds'] for r in rows])/86400
    t = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in rows])/86400
    t += widths/2
    t -= t[0]
    windows = np.linspace(t[QUALIFICATION]+55/1440,t[-1]-55/1440,6)
    scenes = [discover(data,rows,patch,record) for patch in PATCHES]
    flux = np.concatenate([s['flux'][s['targets']] for s in scenes])
    cuts = np.quantile(flux,[1/3,2/3])
    rng = np.random.default_rng(142033)
    cohorts = []
    for s in scenes:
        cohort = {}
        for crowd in CROWD:
            for brightness in BIN_NAMES:
                ids = [j for j in s['targets'] if (s['ratio'][j]<=.05)==(crowd=='isolated')
                       and BIN_NAMES[np.searchsorted(cuts,s['flux'][j],side='right')]==brightness]
                for i,j in enumerate(rng.permutation(ids)):
                    cohort[j] = dict(star=f"{s['patch']}-{j}",patch=s['patch'],brightness=brightness,
                                     reference_flux=float(s['flux'][j]),crowding=crowd,neighbor_fraction=float(s['ratio'][j]),
                                     role='response_calibration' if i%2==0 else 'evaluation')
        cohorts.append(cohort)
    csv_output(output/'locked_brightness_cohort.csv',[r for c in cohorts for r in c.values()])
    record('freeze_brightness_bins_and_cohorts','succeeded',brightness_cuts=cuts.tolist(),stars=len(flux),
           qualification_visits=QUALIFICATION,manifest_sha256=sha(manifest),criteria_sha256=sha(config_path))
    trials = [r for scene,cohort in zip(scenes,cohorts,strict=True)
              for r in measure(data,rows,t,widths,windows,scene,cohort,record)]
    # Keep a stable table schema for all eligible and ineligible trials.
    fields = dict(control=None,injected=None,formal=None,response=None,valid_visits=None)
    csv_output(output/'bright_photometry_trials.csv',[fields | row for row in trials])
    relative,absolute,per_star = summarize(trials,config)
    if per_star:
        csv_output(output/'bright_photometry_per_star.csv',per_star)
    report = dict(qualification_visits=QUALIFICATION,evaluation_visits=len(rows)-QUALIFICATION,
                  cutout_manifest_sha256=sha(manifest),criteria_sha256=sha(config_path),
                  window_center_minutes=(windows*1440).tolist(),brightness_flux_cuts=cuts.tolist(),
                  patches={s['patch']:s['screen'] for s in scenes},relative=relative,absolute=absolute,
                  injection_amplitude=DEPTH)
    write_json(output/'bright_photometry_report.json',report)
    record('score_photometry_freeze_criteria','succeeded',**report)

def saved_trials(output,cuts=None):
    trials = []
    with (output/'bright_photometry_trials.csv').open(newline='') as source:
        for raw in csv.DictReader(source):
            row = dict(raw,paired=raw['paired']=='True')
            if cuts:
                boundaries = cuts[raw['crowding']]
                row['brightness'] = BIN_NAMES[np.searchsorted(boundaries,float(raw['reference_flux']),side='right')]
            if row['paired']:
                for column in ('response','injected','control','formal'):
                    row[column] = float(raw[column])
            trials.append(row)
    return trials


def from_trials(data,output,record):
    config_path = Path('/criteria.json')
    config = json.loads(config_path.read_text())
    with sqlite3.connect(f'file:{output}/progress.sqlite3?mode=ro',uri=True) as db:
        row = db.execute("SELECT run_id, details FROM events WHERE stage='freeze_brightness_bins_and_cohorts' "
                         "ORDER BY id DESC LIMIT 1").fetchone()
        if row is None:
            raise ValueError('Qualification lock is missing')
        run_id,details = row
        locked = json.loads(details)
        patches = {entry.pop('patch'):entry for entry in [
            json.loads(r[0]) for r in db.execute(
                "SELECT details FROM events WHERE run_id=? AND stage='lock_qualification_catalog'",(run_id,))]}
        done = {entry['patch']:entry['visits'] for entry in [
            json.loads(r[0]) for r in db.execute(
                "SELECT details FROM events WHERE run_id=? AND stage='extract_paired_native_fluxes'",(run_id,))]}
    if (locked['criteria_sha256']!=sha(config_path) or locked['manifest_sha256']!=sha(data/'manifest.json')
            or len(done)!=2 or any(n!=120 for n in done.values())):
        raise ValueError('Trial inputs or recorded extraction stages are incomplete')
    trials = saved_trials(output)
    with (output/'locked_brightness_cohort.csv').open(newline='') as source:
        cohort = {row['star']:row for row in csv.DictReader(source)}
    if len(cohort)!=locked['stars'] or len(trials)!=len(cohort)*6*2:
        raise ValueError('One or more trial rows were lost')
    for row in trials:
        for field in ('role','brightness','crowding','reference_flux','neighbor_fraction','patch'):
            if row[field]!=cohort[row['star']][field]:
                raise ValueError('Trial metadata differs from the qualification lock')
    for method in METHODS:
        if len({(r['star'],r['window']) for r in trials if r['method']==method})!=len(cohort)*6:
            raise ValueError('Missing or duplicate trial key')
    relative,absolute,per_star = summarize(trials,config)
    if per_star:
        csv_output(output/'bright_photometry_per_star.csv',per_star)
    report = dict(qualification_visits=QUALIFICATION,evaluation_visits=120-QUALIFICATION,
                  cutout_manifest_sha256=locked['manifest_sha256'],criteria_sha256=locked['criteria_sha256'],
                  window_center_minutes=sorted({float(r['center_minutes']) for r in trials}),
                  brightness_flux_cuts=locked['brightness_cuts'],patches=patches,
                  relative=relative,absolute=absolute,injection_amplitude=DEPTH,
                  recovered_from_trial_sha256=sha(output/'bright_photometry_trials.csv'))
    write_json(output/'bright_photometry_report.json',report)
    record('score_saved_photometry_trials','succeeded',**report)


def within_crowding(output,record):
    config = json.loads(Path('/criteria.json').read_text())
    plan_path = output/'strata_plan.json'
    plan = json.loads(plan_path.read_text())
    if sha(output/'locked_brightness_cohort.csv')!=plan['qualification_catalog_sha256']:
        raise ValueError('Qualification catalog differs from the locked strata plan')
    primary = json.loads((output/'bright_photometry_report.json').read_text())
    if primary['criteria_sha256']!=sha(Path('/criteria.json')):
        raise ValueError('Precision criteria changed after the primary analysis')
    trials = saved_trials(output,plan['within_crowding_flux_terciles'])
    relative,absolute,per_star = summarize(trials,config,absolute_bright_only=False)
    extra = dict(strata_plan_sha256=sha(plan_path),relative=relative,absolute=absolute)
    write_json(output/'bright_photometry_within_crowding.json',extra)
    if per_star:
        csv_output(output/'bright_photometry_within_crowding_per_star.csv',per_star)
    record('score_within_crowding_brightness_strata','succeeded',**extra)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument('--within-crowding',action='store_true')
    stages.add_argument('--from-trials',action='store_true')
    args = parser.parse_args()
    output = Path('/output')
    job = ('roman_bright_within_crowding' if args.within_crowding else 'roman_bright_score_saved_trials'
           if args.from_trials else 'roman_bright_star_qualification')
    with progress_run(output/'progress.sqlite3',job) as record:
        metrics_path = 'strata_resources.csv' if args.within_crowding else ('scoring_resources.csv' if args.from_trials else 'resources.csv')
        with resource_log(output/metrics_path,working_set_guard=True) as metrics:
            if args.within_crowding:
                within_crowding(output,record)
            elif args.from_trials:
                from_trials(Path('/data'),output,record)
            else:
                run(Path('/data'),output,record)
        record('resource_monitor','succeeded',**metrics)
