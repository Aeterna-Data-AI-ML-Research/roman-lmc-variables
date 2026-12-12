"""Apply a frozen development recipe with disjoint local reference pixels."""

import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from roman_dense_cutouts import sha
from roman_lmc_17det_analyze import load_pack
from roman_lmc_17det_core import core_quality
from roman_lmc_17det_qualification import sky_vectors
from roman_lmc_detector_replay import curve_scatter, fit_throughput, measure_aperture, phase_basis
from roman_lmc_microstamps_science import frame_for
from roman_lmc_phase_native import aperture_operator

FILES = (
    'roman_lmc_detector_holdout.py', 'roman_lmc_detector_replay.py', 'roman_lmc_detector_alert_vetting.py',
    'roman_lmc_transit_vetting.py', 'roman_lmc_17det.py', 'roman_lmc_17det_analyze.py',
    'roman_lmc_17det_core.py', 'roman_lmc_17det_qualification.py', 'roman_lmc_17det_acquire.py',
    'roman_lmc_phase_native.py', 'roman_lmc_night_transits.py', 'roman_lmc_night_errors.py',
    'roman_lmc_followup_scoring.py', 'roman_lmc_offline_colors.py', 'roman_visit_precision.py',
)
HOLDOUT_DETECTORS = ('WFI04', 'WFI05')


def fingerprint():
    return {name:sha(Path(__file__).with_name(name)) for name in FILES}


def verify_holdout_freeze(path, detector, visits):
    freeze = json.loads(Path(path).read_text())
    if (tuple(freeze['detectors'])!=HOLDOUT_DETECTORS or detector not in HOLDOUT_DETECTORS
            or freeze['visits']!=visits or freeze['source_sha256']!=fingerprint()):
        raise ValueError('Holdout detector, clock or source differs from the pre-acquisition freeze')
    return freeze


def verify_field_disjoint(detector,record):
    candidate = Path('/night/staging')/detector/'cohort_freeze.json'
    new = json.loads(candidate.read_text())['targets']
    if not new:
        record('holdout_sky_disjointness','succeeded',detector=detector,targets=0)
        return
    groups = [Path('/reported/detectors')/name/'cohort_freeze.json' for name in ('WFI01','WFI02','WFI03')]
    if detector == 'WFI05':
        groups.append(Path('/heldout/detectors/WFI04/cohort_freeze.json'))
    previous = [r['sky_deg'][0] for path in groups for r in json.loads(path.read_text())['targets']]
    distances,_ = cKDTree(sky_vectors(np.array(previous))).query(
        sky_vectors(np.array([r['sky_deg'][0] for r in new])))
    nearest = float(np.degrees(2*np.arcsin(np.clip(distances.min()/2,0,1)))*3600)
    if nearest<=6.:
        raise ValueError(f'{detector} shares a target with a development or earlier holdout detector')
    record('holdout_sky_disjointness','succeeded',detector=detector,targets=len(new),minimum_separation_arcsec=nearest)


def reference_grid(stage,packs,targets,training,models):
    stars = [*targets,*training]
    shape = (len(packs),len(stars))
    trajectory = np.empty((*shape,2))
    ratios,response = (np.full(shape,np.nan) for _ in range(2))
    offsets = np.r_[0,np.cumsum([len(row['sky_deg']) for row in stars])]
    for j,receipt in enumerate(packs):
        with load_pack(stage,receipt) as data:
            origins,centers = data['origins'],data['projected_scene']
            images = {name:data[name] for name in ('data','err','dq')}
        trajectory[j] = centers[offsets[:-1]]
        for i in range(len(targets),len(stars)):
            xy = centers[offsets[i]:offsets[i+1]]-origins[i]
            frame = frame_for(images,i)
            if not core_quality(frame,xy[0])[0]:
                continue
            measured = aperture_operator(frame,xy,*models)
            if measured is None:
                continue
            archived,transfer = measured[:2]
            raw,_ = measure_aperture(frame,xy[0],3.)
            if raw>0 and archived>0 and transfer>0:
                ratios[j,i] = np.log(raw/archived)
                response[j,i] = transfer
    return trajectory,ratios,response


def predictors(trajectory,response,order,with_response):
    design = phase_basis(trajectory,order)
    if with_response:
        log_response = np.zeros_like(response)
        valid = np.isfinite(response)
        if np.any(response[valid]<=0):
            raise ValueError('Cannot calibrate a nonpositive native response')
        log_response[valid] = np.log(response[valid])
        design = np.concatenate((design,log_response[...,None]),axis=-1)
    return design


def calibrated_multipliers(stage,packs,targets,training,models,target_response,clock,record,detector,recipe):
    time,segments = clock
    trajectory, ratios, response = reference_grid(stage,packs,targets,training,models)
    response[:,:len(targets)] = target_response
    refs = np.flatnonzero((np.isfinite(ratios).sum(axis=0)>=recipe['minimum_reference_visits']))
    if len(refs)<recipe['minimum_references']:
        raise ValueError(f'{detector} has only {len(refs)} usable disjoint phase-calibration stars')
    residuals, candidates = {}, {}
    for order in recipe['phase_orders']:
        for with_response in (False,True):
            choice = (order,with_response)
            design = predictors(trajectory,response,order,with_response)
            crossfit = []
            for i in refs:
                predicted = design[:,i]@fit_throughput(design,ratios,refs[refs!=i])
                crossfit.append(curve_scatter(np.exp(ratios[:,i]-predicted),time,segments))
            residuals[choice] = float(np.median(crossfit))
            candidates[choice] = design[:,:len(targets)]@fit_throughput(design,ratios,refs)
    selected = min(residuals,key=residuals.get)
    witness = (recipe['alternate_phase_order'],False)
    if witness == selected:
        witness = (recipe['alternate_if_selected_order'],False)
    if witness not in candidates:
        raise ValueError('The frozen alternate phase order is missing')
    fits = np.stack((candidates[selected],candidates[witness]))
    multiplier = np.exp(fits-np.median(fits,axis=1,keepdims=True))
    if not np.isfinite(multiplier).all():
        raise ValueError('Nonfinite phase correction on the holdout')
    label = lambda key:f'phase_{key[0]}' + ('_and_response' if key[1] else '')
    summary = dict(detector=detector,selected=label(selected),alternate=label(witness),
                   reference_sources=[training[i-len(targets)]['source'] for i in refs],
                   leave_one_star_out_residual={label(k):v for k,v in residuals.items()})
    record('holdout_phase_calibration','succeeded',**summary)
    return multiplier,summary
