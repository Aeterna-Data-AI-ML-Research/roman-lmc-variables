"""Check nominal WFI09 follow-up coverage against the official local visit list."""
import json
from pathlib import Path
import shutil

import numpy as np

from kepler_overlap_cutouts import apertures, nominal_margins
from roman_dense_cutouts import existing_products, sha
from roman_lmc_confirmation import dataset_clock
from roman_lmc_confirmation_stats import period_scan, periodic_test
from validate_source import csv_output


def inventory(data,work):
    folders = [data/'roman-dense-lmc',work/'fresh-patch']
    rows = [r for folder in folders for r in json.loads((folder/'manifest.json').read_text())['visits']
            if (folder/r['cutout']).is_file()]
    full = existing_products(data)
    existing = {r['visit'] for r in rows} | {visit for visit,r in full.items() if (data/r['path']).is_file()}
    return existing, max((folders[1]/r['cutout']).stat().st_size for r in rows
                         if (folders[1]/r['cutout']).is_file())


def extension_power(candidates, clock, alpha):
    time = np.asarray(clock)/3600
    if len(time)<10:
        return dict(visits=len(time),leads_evaluable=0)
    time -= time[0]
    blocks = np.full(len(time),2)
    results = []
    for lead in candidates:
        error = lead['median_fractional_error']
        if not error:
            continue
        scan = period_scan(time,np.full(len(time),error),blocks,np.ones(len(time),dtype=bool),
                           lead['discovery_period_hours'],lead['discovery_baseline_hours'])
        if scan is not None:
            scale = lead['phase_free'].get('comparison_reduced_chi2',1.)
            trial = periodic_test(scan,np.zeros(len(time)),time,blocks,alpha,scale,
                                  lead['source'],lead['discovery_period_hours'])['gaussian_sensitivity']
            results.append(trial)
    return dict(visits=len(time),leads_evaluable=len(results),
                leads_at_least_80pct_power={d:sum(r['recovered'][d]>=.8*r['trials'] for r in results)
                                           for d in ('0.01','0.02')},
                median_power={d:float(np.median([r['recovered'][d]/r['trials'] for r in results])) if results else None
                              for d in ('0.01','0.02')})


def run(work, analysis, archive, record, *, host_free_bytes=None):
    metadata = Path('/metadata')
    clock = dataset_clock(metadata)
    late = [r for r in clock.values() if r['block']==2]
    use = np.split(np.arange(len(late)),np.flatnonzero(np.diff([r['epoch'] for r in late])>300)+1)
    data = Path('/data')
    existing, one_patch_bytes = inventory(data, work)
    followup = json.loads((analysis/'independent_report.json').read_text())
    candidates = followup['results']
    detector = {'WFI09':apertures(Path('/siaf.xml'))['WFI09']}
    summary, manifest = {}, []
    for patch in sorted({r['patch'] for r in candidates if r['patch'].startswith('wfi09-')}):
        with np.load(work/f'{patch}_pixels.npz') as checkpoint:
            sky = checkpoint['sky']
            used = set(checkpoint['visit'])
        low,high = sky.min(axis=1),sky.max(axis=1)
        corners = np.array([[low[0],low[1]],[low[0],high[1]],[high[0],low[1]],[high[0],high[1]]])
        center = (low+high)/2
        scale = 3600*np.array([np.cos(np.deg2rad(center[1])),1.])
        margins = [float(nominal_margins(row,detector,(corners-center)*scale,
                         sky_origin=center,sky_scale=scale).min()) for row in late]
        available = np.array([row['visit_id'] in existing for row in late])
        safe = np.array(margins)>=5.
        intervals = []
        for i, group in enumerate(use):
            rows = [late[k] for k in group]
            intervals.append(dict(start_utc=rows[0]['start_utc'],end_utc=rows[-1]['start_utc'],
                                  span_hours=(rows[-1]['epoch']-rows[0]['epoch'])/3600,
                                  official_visits=len(group),nominal_patch_visits=int(safe[group].sum()),
                                  already_local=int((safe[group]&available[group]).sum()),
                                  new_nominal_visits=int((safe[group]&~available[group]).sum())))
            for k in group:
                row = late[k]
                visit = row['visit_id']
                manifest.append(dict(patch=patch,segment=i,visit=visit,utc=row['start_utc'],detector='WFI09',
                                     margin_arcsec=margins[k],nominal_full_patch=bool(safe[k]),
                                     already_local=bool(available[k]),in_discovery=visit in used))
        unknown = int((safe&~available).sum())
        viable = [r for r in candidates if r['patch']==patch and r['status'] not in
                  ('periodic_repeat','phase_free_repeat','neighbor_supported')]
        tested = [r['periodic']['gaussian_sensitivity'] for r in viable if r['periodic']]
        fits80 = {depth:sum(s['recovered'][depth]>=.8*s['trials'] for s in tested) for depth in ('0.01','0.02')}
        projected = extension_power([r for r in viable if 'pointing_entrant' in r['cohorts']],
                                    [r['epoch'] for r,new in zip(late,safe&~available,strict=True) if new],
                                    followup['per_metric_alpha'])
        forecast = dict(lead_count=len(viable),lead_periods_evaluable=len(tested),lead_periods_with_80pct_power=fits80,
                        nominal_full_patch_visits=int(safe.sum()),new_nominal_visits=unknown,segments=intervals,
                        projected_pointing_entrant_period_sensitivity=projected,
                        retained_gib=unknown*one_patch_bytes/1024**3,
                        discovery_visits_outside_nominal_margin=sum(r['visit_id'] in used and not ok
                                                                    for r,ok in zip(late,safe,strict=True)))
        summary[patch] = forecast
        record('late_block_nominal_coverage','succeeded',patch=patch,**forecast)
    csv_output(analysis/'late_block_nominal_visits.csv',manifest)
    container_free = shutil.disk_usage(work).free
    free = min(container_free,host_free_bytes) if host_free_bytes is not None else container_free
    return dict(official_clock_sha256=sha(metadata/'visits_M.csv'),late_visits=len(late),
                late_span_hours=(late[-1]['epoch']-late[0]['epoch'])/3600,
                segment_gap_seconds=300,free_gib=free/1024**3,container_free_gib=container_free/1024**3,
                host_free_gib=host_free_bytes/1024**3 if host_free_bytes is not None else None,
                one_patch_upper_sample_mib=one_patch_bytes/1024**2,nominal_margin_arcsec=5,
                exact_wcs_verified_for_new_visits=False,patches=summary)
