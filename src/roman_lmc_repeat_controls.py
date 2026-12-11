"""Apply the frozen LMC confirmation gate to matched, unmodified archive controls."""
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta

from roman_lmc_confirmation import (archived, calibrated_curves, dataset_clock, discovery_localization,
                                    independent_difference, read_independent, read_patch, select_leads)
from roman_lmc_confirmation_stats import excess_test, good_flux
from roman_lmc_discovery_pixels import save_npz
from validate_source import csv_output


MATCHES_PER_REPEAT = 30


def read_repeats(archive):
    report = json.loads(archived(archive/'confirmation'/'independent_report.json').read_text())
    return [r for r in report['results'] if r['status']=='phase_free_repeat'], report['per_metric_alpha']


def match_controls(work, archive, destination, record):
    repeats,alpha = read_repeats(archive)
    leads = select_leads(archive)
    refined = archive/'offline-refinement'
    with archived(archive/'all_source_scores.csv').open() as stream:
        screened = {(r['patch'],int(r['source'])) for r in csv.DictReader(stream)
                    if r['control']=='True' and r['alert']=='False'}
    with archived(refined/'pointing_all_scores.csv').open() as stream:
        screened -= {(r['patch'],int(r['source'])) for r in csv.DictReader(stream) if r['alert']=='True'}
    contexts = {}
    for patch in sorted({r['patch'] for r in repeats}):
        orig = read_patch(work,archive,patch,[r for r in leads if r['patch']==patch])
        v = orig['v']
        xy = v['xy']
        protected = np.array(sorted({r['source'] for r in orig['leads']} | set(orig['calibrators'])))
        far = cKDTree(xy[protected]).query(xy)[0]>9
        pool = np.array([j for j in np.flatnonzero(far&v['eligible']&(v['brightness']>0)) if (patch,j) in screened])
        if not len(pool):
            raise ValueError(f'No screened controls in {patch}')
        features = np.column_stack((np.log(np.maximum(v['brightness'],1e-15)),np.log1p(np.maximum(v['ratio'],0))))
        selected = []
        used = np.zeros(len(xy),dtype=bool)
        tree = cKDTree(xy)
        # Make one matched assignment per candidate per round so every candidate has a comparable quota.
        sources = sorted(r['source'] for r in repeats if r['patch']==patch)
        for _ in range(MATCHES_PER_REPEAT):
            for j in sources:
                choices = pool[~used[pool]]
                if not len(choices):
                    raise ValueError(f'Insufficient spatially disjoint controls in {patch}')
                distance = np.linalg.norm(features[choices]-features[j],axis=1)
                k = int(choices[np.argmin(distance)])
                used[tree.query_ball_point(xy[k],9.)] = True
                selected.append(dict(patch=patch,source=k,matched_source=j,detector='variability',event={'first':None},
                                     brightness_ratio=float(v['brightness'][k]/v['brightness'][j]),
                                     log_crowding_difference=float(features[k,1]-features[j,1])))
        contexts[patch] = read_patch(work,archive,patch,selected,fixed_calibrators=orig['calibrators'])
        record('matched_control_selection','succeeded',patch=patch,controls=len(selected),replicate_quota=MATCHES_PER_REPEAT)
    rows = [r for c in contexts.values() for r in c['leads']]
    fields = ['patch','source','matched_source','ra_deg','dec_deg','brightness_ratio','log_crowding_difference']
    csv_output(destination/'matched_controls.csv',[{k:r[k] for k in fields} for r in rows],fields=fields)
    return contexts,alpha


def audit_patch(context, clock, alpha, destination, data, metadata, record):
    visits,epochs,_,blocks,flux,error,factor,index = calibrated_curves(context,clock,record)
    rows, survivors = [], []
    for target in context['leads']:
        j = target['source']
        col = index[j]
        values,noise = flux[:,col],error[:,col]
        usable = good_flux(values,noise)
        cols = [index[k] for k in target['controls']]
        test = excess_test(values,noise,blocks,flux[:,cols].T,error[:,cols].T)
        row = dict(patch=context['patch'],source=j,matched_source=target['matched_source'],phase_free=test,
                   independent_stamp=None,discovery_stamp=None,usable_visits=int(usable.sum()),
                   median_fractional_error=float(np.median(noise[usable])) if usable.any() else None,
                   status='insufficient' if 'p_value' not in test else 'below_excess_threshold')
        if usable.sum()>=10 and test.get('p_value',1.)<alpha:
            delta,stamp,_ = independent_difference(context,j,epochs,blocks,values,usable,factor[:,col])
            row.update(independent_stamp=delta,status='excess_only')
            if stamp is not None:
                save_npz(destination/f'{context["patch"]}-{j}_independent.npz',**stamp)
            if delta['status']=='target_supported':
                survivors.append(target)
                row['status']='independent_stamp_pass'
        rows.append(row)
    discovery = discovery_localization(dict(context,leads=survivors),data,metadata,destination,record) if survivors else {}
    for row in rows:
        if row['source'] in discovery:
            row['discovery_stamp'] = discovery[row['source']]
            if row['discovery_stamp']['status']=='target_supported':
                row['status']='full_gate_pass'
        record('control_gate_result','succeeded',result=row)
    return rows


def run(work, analysis, archive, record):
    context,alpha = match_controls(work,archive,analysis,record)
    data,metadata = Path('/data'),Path('/metadata')
    clock = dataset_clock(metadata)
    read_independent(context,data,clock,record)
    destination = analysis/'control_stamps'
    destination.mkdir(exist_ok=True)
    rows = [r for c in context.values() for r in audit_patch(c,clock,alpha,destination,data,metadata,record)]
    fields = ['patch','source','matched_source','usable_visits','median_fractional_error','excess_p_value','status']
    csv_output(analysis/'control_gate.csv',[{k:r.get(k,r['phase_free'].get('p_value')) for k in fields} for r in rows],fields=fields)
    eligible = [r for r in rows if r['status']!='insufficient']
    k,n = sum(r['status']=='full_gate_pass' for r in eligible),len(eligible)
    upper = None if not n else 1. if k==n else float(beta.ppf(.95,k+1,n-k))
    return dict(selected=len(rows),tested=n,passes=k,per_metric_alpha=alpha,binomial_upper_95=upper,
                counts=dict(Counter(r['status'] for r in rows)),results=rows)
