"""Replay the fixed-period independent follow-up for the archived pending leads."""
from collections import defaultdict
import hashlib
import io
import json
from pathlib import Path

import asdf
import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from expanded_sample import write_json
from kepler_overlap_cutouts import YAML_END, patch_margin
from roman_dense_cutouts import existing_products, sha
from roman_lmc_discovery_followup import fit_independent_frames, independent_frame

PENDING = 'PENDING_INDEPENDENT_SIGNAL_REVIEW'


def run(work, analysis, archive, record, *, block=2):
    queue = archive / 'candidate_vetting.json'
    leads = [r for r in json.loads(queue.read_text())['candidates'] if r['disposition'] == PENDING]
    if not leads:
        raise ValueError('Archived queue contains no pending leads')
    patches = {}
    plans = {}
    tasks = defaultdict(list)
    for lead in leads:
        patch, source = lead['patch'], lead['source']
        if patch not in patches:
            path = work / f'{patch}_pixels.npz'
            manifest = json.loads((archive/f'{patch}_extraction.json').read_text())
            if sha(path) != manifest['checkpoint_sha256']:
                raise ValueError(f'{patch}: extraction checksum mismatch')
            with np.load(path) as saved:
                patches[patch] = {k:saved[k] for k in ('xy','sky','brightness','visit')}
        v = patches[patch]
        nearby = cKDTree(v['xy']).query_ball_point(v['xy'][source],12)
        neighbors = [j for j in nearby if j!=source and v['brightness'][j]>=.02*v['brightness'][source]]
        neighbor = max(neighbors,key=lambda j:v['brightness'][j]) if neighbors else None
        positions = v['sky'][:,[source] if neighbor is None else [source,neighbor]].T
        key = (patch,source)
        plans[key] = dict(patch=patch,source=source,neighbor=neighbor,period_hours=lead['period_hours'],
                          discovery_baseline_hours=lead['phased_baseline_hours'],position_deg=positions.tolist(),
                          excluded_discovery_visits=set(v['visit']),coverage=[],frames=[])
    data = Path('/data')
    history = existing_products(data)
    for visit,row in history.items():
        path = data/row['path']
        if not path.is_file():
            continue
        with path.open('rb') as handle:
            header = handle.read(524288)
        end = YAML_END.search(header)
        if end is None:
            raise ValueError(f'Missing ASDF metadata: {path.name}')
        with asdf.open(io.BytesIO(header[:end.end()]),lazy_load=True) as item:
            wcs = item['roman']['meta']['wcs']
            for key,plan in plans.items():
                if visit in plan['excluded_discovery_visits']:
                    continue
                margin = float(np.min(patch_margin(wcs,np.array(plan['position_deg']).T)))
                if np.isfinite(margin) and margin>=16:
                    selected = dict(visit=visit,block=row['block'],utc=row['utc'],margin_px=margin,
                                    archived_product_sha256=row['sha256'])
                    plan['coverage'].append(selected)
                    if row['block']==block:
                        tasks[visit].append((key,selected))
    scored = {}
    for key,plan in plans.items():
        late_count = sum(row['block']==2 for row in plan['coverage'])
        block_count = sum(row['block']==block for row in plan['coverage'])
        if block_count<10 or not plan['period_hours']:
            scored[key] = dict(status='insufficient_independent_coverage' if block_count<10 else 'period_unavailable')
        record('lead_coverage','succeeded',patch=key[0],source=key[1],late_visits=late_count,
               early_visits=len(plan['coverage'])-late_count)
    for visit,targets in sorted(tasks.items(),key=lambda item:history[item[0]]['utc']):
        targets = [(key,row) for key,row in targets if key not in scored]
        if not targets:
            continue
        payload = (data/history[visit]['path']).read_bytes()
        if hashlib.sha256(payload).hexdigest()!=history[visit]['sha256']:
            raise ValueError(f'{visit}: historical Level 2 checksum mismatch')
        with datamodels.open(io.BytesIO(payload)) as model:
            for key,row in targets:
                plan = plans[key]
                plan['frames'].append(independent_frame(model,row,np.array(plan['position_deg']).T))
        del payload
        record('independent_archive_readback','succeeded',visit=visit,targets=len(targets))
    results = []
    criterion = .05/len(leads)
    for key,plan in plans.items():
        folder = analysis/('independent_leads' if block==2 else 'independent_early_leads')/f'{key[0]}-{key[1]}'
        folder.mkdir(parents=True,exist_ok=True)
        result = scored.get(key)
        frames = plan.pop('frames')
        plan.pop('excluded_discovery_visits')
        if result is None:
            try:
                fit = fit_independent_frames(folder,record,plan,frames)
                t,n = fit['target'],fit['neighbor_fit']
                if 'p_value' not in t:
                    status='insufficient_usable_photometry'
                elif t['sampled_phase_bins']<6 or t['baseline_hours']<2*plan['period_hours']:
                    status='insufficient_phase_coverage'
                elif t['p_value']>=criterion:
                    status='period_not_reproduced'
                elif n and n.get('p_value',1)<=t['p_value']:
                    status='neighbor_competes'
                else:
                    status='fixed_period_support'
                result = dict(fit,status=status)
            except ValueError as exc:
                result = dict(status='insufficient_scene_calibration',reason=str(exc))
        result = dict(patch=key[0],source=key[1],period_hours=plan['period_hours'],tested_block=block,
                      early_visits=sum(r['block']==1 for r in plan['coverage']),
                      late_visits=sum(r['block']==2 for r in plan['coverage']),**{k:v for k,v in result.items() if k not in ('patch','source')})
        write_json(folder/'coverage.json',plan)
        results.append(result)
        record('independent_lead_result','succeeded',result=result)
    return dict(queue_sha256=sha(queue),tested_block=block,familywise_p_threshold=criterion,results=results)
