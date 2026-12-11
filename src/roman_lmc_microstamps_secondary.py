"""Lock exploratory priority periods before testing separately held-out Roman segments."""
import json
from datetime import datetime, timezone

import numpy as np
from scipy.stats import f as fisher_f

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_confirmation_stats import good_flux


def freeze_secondary(analysis,record):
    evidence = analysis/'repeat-micro-fit_report.json'
    frozen = analysis/'micro-secondary-freeze.json'
    if frozen.is_file():
        return dict(sha256=sha(frozen),already_frozen=True)
    result = json.loads(evidence.read_text())
    priority = json.loads((analysis/'micro-priority-manifest.json').read_text())
    if result['processed']!=priority['verified']:
        raise ValueError('The secondary freeze requires the priority-only photometry report')
    targets = [{'target':r['target'],'period_hours':r['period_hours'],'priority_lobe_p':r['lobe_corrected_p']}
               for r in result['exploratory'] if r.get('lobe_corrected_p',1.)<.01]
    if not targets:
        raise ValueError('No exploratory source met the secondary target selection rule')
    lock = dict(created_utc=datetime.now(timezone.utc).isoformat(),primary_freeze_sha256=result['freeze_sha256'],
                priority_result_sha256=sha(evidence),targets=targets,
                ordered_segment_min_index=2,minimum_per_segment=8,minimum_total=35,minimum_segments=3,
                alpha=.05/len(targets),deletion_p_maximum=.05,
                model='Exact priority frequency, one shared coherent phase, segment-specific relative flux mean',
                morphology='Exploratory segment-held-out box versus sine comparison, at the fixed frequency')
    write_json(analysis/'micro-secondary-priority-evidence.json',result)
    write_json(frozen,lock)
    digest = sha(frozen,retries=5)
    record('microstamp_secondary_period_freeze','succeeded',freeze_sha256=digest,result=lock)
    return dict(sha256=digest,targets=targets,alpha=lock['alpha'])


def centered(x,blocks,weights):
    result = x.copy()
    for group in np.unique(blocks):
        yes = blocks==group
        result[yes] -= np.average(x[yes],axis=0,weights=weights[yes])
    return result


def harmonic(phase,y,err,blocks):
    w = err**-2
    base = centered(y,blocks,w)/err
    templates = np.column_stack((np.sin(2*np.pi*phase),np.cos(2*np.pi*phase)))
    design = centered(templates,blocks,w)/err[:,None]
    coefficient = np.linalg.lstsq(design,base,rcond=None)[0]
    null = base@base
    residual = base-design@coefficient
    chi2 = residual@residual
    dof = len(y)-len(np.unique(blocks))-2
    test = max(0.,(null-chi2)*dof/(2*max(chi2,1e-15)))
    return float(fisher_f.sf(test,2,dof)),float(np.linalg.norm(coefficient)),float(chi2)


def morphology(phase,y,err,blocks):
    w = err**-2
    signal = centered(y,blocks,w)/err
    trig = np.column_stack((np.sin(2*np.pi*phase),np.cos(2*np.pi*phase)))
    sine = centered(trig,blocks,w)/err[:,None]
    shapes = np.array([abs((phase-c+.5)%1-.5)<d/2 for d in (.05,.10,.15,.20,.30)
                       for c in np.arange(0,1,1/40)],dtype=float).T
    box = centered(shapes,blocks,w)/err[:,None]
    differences = []
    for group in np.unique(blocks):
        train = blocks!=group
        model = np.linalg.lstsq(sine[train],signal[train],rcond=None)[0]
        square = np.sum(box[train]**2,axis=0)
        amplitude = np.minimum(0.,(signal[train]@box[train])/np.maximum(square,1e-15))
        improvement = amplitude**2*square
        best = int(np.argmax(improvement))
        sine_residuals = np.sum((signal[~train]-sine[~train]@model)**2)
        box_residuals = np.sum((signal[~train]-box[~train,best]*amplitude[best])**2)
        differences.append(dict(segment=int(group),box_minus_sine_chi2=float(box_residuals-sine_residuals)))
    return differences


def compare_secondary(lock, target, time, flux, err, segments, *, compare_shapes=True):
    use = good_flux(flux,err)&(segments>=lock['ordered_segment_min_index'])
    ids = segments[use]
    valid_segments = [i for i in np.unique(ids) if np.count_nonzero(ids==i)>=lock['minimum_per_segment']]
    use &= np.isin(segments,valid_segments)
    rows = int(use.sum())
    result = dict(target=target['target'],period_hours=target['period_hours'],status='insufficient_holdout_coverage',
                  visits=rows,segments=[int(i) for i in valid_segments])
    if rows<lock['minimum_total'] or len(valid_segments)<lock['minimum_segments']:
        return result
    phase,y,e,b = (time[use]/target['period_hours'])%1,flux[use],err[use],segments[use]
    p,amplitude,chi2 = harmonic(phase,y,e,b)
    deleted = {}
    for segment in valid_segments:
        keep = b!=segment
        deleted[str(segment)] = harmonic(phase[keep],y[keep],e[keep],b[keep])[0]
    check = p<lock['alpha'] and max(deleted.values())<lock['deletion_p_maximum']
    shapes = morphology(phase,y,e,b) if check and compare_shapes else []
    return dict(result,status='coherent_repeat' if check else 'no_coherent_repeat',fixed_frequency_p=p,
                fractional_semiamplitude=amplitude,leave_segment_out_p=deleted,
                phase_bins=len(np.unique(np.floor(phase*8))),reduced_chi2=chi2/(rows-len(valid_segments)-2),
                morphology=shapes)
