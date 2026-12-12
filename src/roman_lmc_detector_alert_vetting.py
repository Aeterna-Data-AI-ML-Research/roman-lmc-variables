"""Trace the development alerts in the original native pixels."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import json
from pathlib import Path
import sqlite3

import numpy as np
import requests
from scipy.ndimage import shift as shift_image
from scipy.stats import beta

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_acquire import acquisition_checkpoint, batch, opened_product, require_budget, verified_checkpoint
from roman_lmc_17det_analyze import solution_clock
from roman_lmc_17det_catalogs import tap_cone, GAIA, OGLE
from roman_lmc_detector_replay import LEDGER, OUTPUT, SealedArchive, load_curves
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_transits import fractions
from roman_lmc_microstamps_science import frame_for
from roman_lmc_detector_replay import measure_aperture, phase_basis, fit_throughput, counts
from roman_lmc_17det import THRESHOLDS, verify_frozen_pipeline
from roman_lmc_17det_analyze import periodic_scan, score_star
from roman_lmc_transit_vetting import PhaseEventVetter, corrected_operator, route_with_vetting
from roman_lmc_detector_holdout import HOLDOUT_DETECTORS, fingerprint, verify_holdout_freeze

REPLAY = Path('/development-replay')


def matched_pairs(candidate, t, segments, xy, good):
    period, epoch, duration = (candidate[k] for k in ('period','epoch','duration_minutes'))
    fraction = fractions(t,period,epoch,duration/60)
    cycle = np.floor((t-epoch)/period+.5).astype(int)
    inside = np.flatnonzero(good & (fraction>=.8))
    outside = list(np.flatnonzero(good & (abs((t-epoch+period/2)%period-period/2)>=duration/120+.05)))
    events = sorted(set(cycle[inside]))
    selection = sorted((i for event in events for i in
                        inside[cycle[inside]==event][np.linspace(0,np.sum(cycle[inside]==event)-1,
                            min(4,np.sum(cycle[inside]==event)),dtype=int)]))
    pairs = []
    for i in selection:
        possible = np.array([j for j in outside if segments[j]==segments[i] and abs(t[j]-t[i])<=.65],dtype=int)
        if not len(possible):
            continue
        phase_distance = np.linalg.norm((xy[possible]-xy[i]+.5)%1-.5,axis=1)
        j = int(possible[np.argmin(phase_distance+.25*abs(t[possible]-t[i]))])
        outside.remove(j)
        pairs.append(dict(inside=int(i),outside=j,cycle=int(cycle[i]),phase_distance=float(
            np.linalg.norm((xy[j]-xy[i]+.5)%1-.5))))
    if len({row['cycle'] for row in pairs}) < 3:
        raise ValueError(f'Source {candidate["source"]} has fewer than three matched transit windows')
    return pairs


def plan(archive, visits, clock):
    entries = []
    for detector in ('WFI01','WFI03'):
        items = [r for r in json.loads((REPLAY/detector/'candidate_dispositions.json').read_text())
                 if r['vetted_alert']]
        freeze, _, ids, _, flux, _, _, _ = load_curves(archive,detector,visits,clock)
        with np.load(REPLAY/f'{detector}_diagnostic.npz') as data:
            trajectory = data['trajectory']
        for candidate in items:
            i = list(ids).index(candidate['source'])
            pairs = matched_pairs(candidate,*clock,trajectory[:,i],np.isfinite(flux[:,i]))
            entries.append(dict(detector=detector,source=int(ids[i]),period=candidate['period'],
                                epoch=candidate['epoch'],duration_minutes=candidate['duration_minutes'],
                                sky=freeze['targets'][i]['sky_deg'],pairs=pairs))
    if len(entries)!=4:
        raise ValueError('Development audit requires the four sealed alerts')
    return entries


def get_stamps(stage, archive, detector, visit, sealed, sources):
    prefix = f'detectors/{detector}'
    saved = archive.path(f'{prefix}/headers/{sealed["path"]}')
    dest = stage/f'{detector}-{visit}.npz'
    receipt = dest.with_suffix('.json')
    existing = verified_checkpoint(dest,receipt,visit)
    if existing is not None:
        if existing['sources'] != [r['source'] for r in sources] or existing['etag']!=sealed['etag']:
            raise ValueError('Alert acquisition checkpoint group changed')
        return existing
    public = '/roman/public/1018/L2/' in sealed['cloud']
    with requests.Session() as session:
        remote,wcs,header,identity = opened_product(session,visit,detector,sealed['cloud'] if public else None)
        if header!=saved.read_bytes() or any(identity[k]!=sealed[k] for k in ('etag','cloud','bytes','product')):
            raise ValueError('Alert stamp input differs from the archived WCS and S3 identity')
        sky = np.asarray([row['sky'][0] for row in sources])
        xy = np.asarray(wcs.invert(*sky.T,with_bounding_box=False)).T
        if not np.isfinite(xy).all() or np.any((xy<26)|(xy>=4062)):
            raise ValueError('Targeted native stamp does not fit within the detector')
        origins = np.rint(xy).astype(int)-25
        pixels = read_stamps(header,remote.read,remote.size,
                             [(*p,*(p+51)) for p in origins],read_ahead=1024**2)
    save_npz(dest,origins=origins,centers=xy,source=np.array([r['source'] for r in sources]),**pixels)
    proof = acquisition_checkpoint(dest,dict(identity,sources=[r['source'] for r in sources],
                                             transferred=remote.transferred))
    write_json(receipt,proof)
    return proof


def acquire(archive, visits, clock, record):
    stage = OUTPUT/'alert-stamps'
    stage.mkdir(exist_ok=True)
    entries = plan(archive,visits,clock)
    write_json(OUTPUT/'alert_pixel_plan.json',entries)
    grouped = defaultdict(list)
    headers = {}
    for row in entries:
        detector = row['detector']
        if detector not in headers:
            headers[detector] = {p['visit']:p for p in
                                 archive.read(f'detectors/{detector}/qualification_receipts.json')['headers']}
        indexes = sorted({pair[key] for pair in row['pairs'] for key in ('inside','outside')})
        for i in indexes:
            grouped[detector,visits[i]].append(row)
    items = sorted(grouped.items())
    proofs = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for j in range(0,len(items),16):
            require_budget(stage,1024**2)
            proofs.extend(batch(pool,lambda item:get_stamps(stage,archive,*item[0],
                          headers[item[0][0]][item[0][1]],item[1]),items[j:j+16]))
            record('alert_native_stamps','succeeded',verified=len(proofs),planned=len(items))
    write_json(OUTPUT/'alert_stamp_receipts.json',proofs)
    for row in entries:
        root = OUTPUT/'alert-catalogs'/str(row['source'])
        root.mkdir(exist_ok=True,parents=True)
        sky = dict(zip(('ra_deg','dec_deg'),row['sky'][0],strict=True))
        catalogs = {}
        services = [
            ('ogle',OGLE,'ogle.objects_all AS a','a.object_id,a.raj2000 AS ra,a.dej2000 AS dec,a.ogle_vartype,a.period',
             'a.raj2000,a.dej2000'),
            ('gaia',GAIA,'gaiadr3.gaia_source AS a LEFT OUTER JOIN gaiadr3.vari_summary AS v ON a.source_id=v.source_id',
             'a.source_id,a.ra,a.dec,a.phot_g_mean_mag,a.ruwe,v.source_id AS variable_source','a.ra,a.dec'),
        ]
        for name,url,table,columns,coords in services:
            try:
                catalogs[name] = tap_cone((url,),table,columns,coords,sky,root,name,radius=2.)
            except (ValueError,RuntimeError) as exc:
                catalogs[name] = {'unavailable':str(exc)}
        write_json(root/'catalogs.json',catalogs)
        record('alert_catalogs','succeeded',source=row['source'],
               coverage={k:isinstance(v,list) for k,v in catalogs.items()})


def native_alert(row, visits, proofs):
    samples = defaultdict(list)
    differences = []
    detector, source = row['detector'],row['source']
    for pair in row['pairs']:
        measurements, images, centers = [], [], []
        for key in ('inside','outside'):
            visit = visits[pair[key]]
            proof = proofs[(detector,visit)]
            path = OUTPUT/'alert-stamps'/proof['path']
            if sha(path)!=proof['sha256']:
                raise ValueError('Development alert stamp hash changed')
            with np.load(path) as data:
                i = list(data['source']).index(source)
                frame = frame_for(data,i)
                xy = data['centers'][i]-data['origins'][i]
            measurements.append(measure_aperture(frame,xy,3.))
            yy,xx = np.indices(frame[0].shape)
            radius = np.hypot(xx-xy[0],yy-xy[1])
            background = np.median(frame[0][(radius>=7)&(radius<=10)&~frame[3]])
            images.append(np.where(frame[3],np.nan,frame[0]-background))
            centers.append(xy)
        (in_flux,in_err),(out_flux,out_err) = measurements
        if not np.isfinite(measurements).all() or min(in_flux,out_flux)<=0:
            continue
        depth = (out_flux-in_flux)/out_flux
        error = np.hypot(in_err,out_err)/out_flux
        samples[pair['cycle']].append((float(depth),float(error)))
        # Align for localization only. Aperture photometry above uses native pixels.
        aligned = [shift_image(im,(np.array([25.,25.])-xy)[::-1],order=1,mode='constant',cval=np.nan,
                               prefilter=False) for im,xy in zip(images,centers,strict=True)]
        differences.append((aligned[1]-aligned[0])/out_flux)
    event_depths = [float(np.median(np.asarray(values)[:,0])) for values in samples.values()]
    counts_by_event = [len(v) for v in samples.values()]
    if not event_depths:
        return dict(source=source,detector=detector,usable_pairs=0)
    yy,xx = np.indices(differences[0].shape)
    region = (xx-25)**2+(yy-25)**2<=16
    stamp = np.full(differences[0].shape,np.nan)
    stack = np.asarray(differences)
    enough = np.sum(np.isfinite(stack),axis=0)>=max(1,len(stack)//2)
    stamp[region & enough] = np.nanmedian(stack[:,region & enough],axis=0)
    signal = np.where(region & np.isfinite(stamp),np.maximum(stamp,0.),0.)
    centroid = None if signal.sum()<=0 else [float(np.sum(q*signal)/signal.sum()-25) for q in (xx,yy)]
    save_npz(OUTPUT/f'alert_difference_{source}.npz',median_difference=stamp,paired_events=event_depths)
    catalogs = json.loads((OUTPUT/'alert-catalogs'/str(source)/'catalogs.json').read_text())
    return dict(source=source,detector=detector,usable_pairs=sum(counts_by_event),events=len(event_depths),
                event_depths=event_depths,pairs_by_event=counts_by_event,
                median_pair_formal_error=float(np.median([x[1] for vals in samples.values() for x in vals])),
                event_median_depth=float(np.median(event_depths)),difference_centroid_offset_px=centroid,
                median_phase_match_px=float(np.median([p['phase_distance'] for p in row['pairs']])),
                catalogs=catalogs)


def development_curves(archive, detector, visits, clock):
    _, _, ids, active, flux, err, response, _ = load_curves(archive,detector,visits,clock)
    choice = json.loads((REPLAY/f'{detector}_calibration.json').read_text())
    primary_file = REPLAY/f'{detector}_correction.npz'
    if sha(primary_file)!=choice['correction_sha256']:
        raise ValueError('Development throughput product changed')
    with np.load(primary_file) as data:
        primary = data['multiplier']
    with np.load(REPLAY/f'{detector}_diagnostic.npz') as data:
        trajectory, kept, apertures = (data[k] for k in ('trajectory','kept','apertures'))
    ratios = np.full_like(flux,np.nan)
    for k,i in enumerate(kept):
        raw = apertures[:,k,0,0]
        valid = (raw>0)&(flux[:,i]>0)
        ratios[valid,i] = np.log(raw[valid]/flux[valid,i])
    refs = [list(ids).index(source) for source in choice['reference_sources']]
    design = phase_basis(trajectory,3)
    witness = design@fit_throughput(design,ratios,refs)
    for i in refs:
        witness[:,i] = design[:,i]@fit_throughput(design,ratios,[ref for ref in refs if ref!=i])
    witness = np.exp(witness-np.median(witness,axis=0))
    return ids,active,flux,err,response,primary,witness


def develop(archive, visits, clock, record):
    verify_frozen_pipeline()
    candidates = json.loads((OUTPUT/'alert_pixel_plan.json').read_text())
    proofs = {(r['product'].split('_')[2].upper(),r['visit']):r for r in
              json.loads((OUTPUT/'alert_stamp_receipts.json').read_text())}
    evidence = [native_alert(row,visits,proofs) for row in candidates]
    write_json(OUTPUT/'four_alert_pixel_evidence.json',evidence)
    for row in evidence:
        record('alert_pixel_trace','succeeded',**row)
    settings = (
        dict(label='alternate',alternate_min_z=4.25,maximum_event_share=1.,minimum_half_sigma_events=0),
        dict(label='alternate_and_events',alternate_min_z=4.25,maximum_event_share=.70,minimum_half_sigma_events=3),
        dict(label='moderate_alternate',alternate_min_z=4.75,maximum_event_share=1.,minimum_half_sigma_events=0),
        dict(label='strong_alternate',alternate_min_z=5.5,maximum_event_share=1.,minimum_half_sigma_events=0),
    )
    comparison_path = OUTPUT/'development_vetting.json'
    comparisons = json.loads(comparison_path.read_text()) if comparison_path.is_file() else []
    completed = {(row['settings']['label'],row['detector']) for row in comparisons}
    for config in settings:
        for detector in ('WFI01','WFI02','WFI03'):
            if (config['label'],detector) in completed:
                continue
            ids, active, flux, err, response, primary, witness = development_curves(archive,detector,visits,clock)
            path = OUTPUT/'development'/config['label']/detector
            trials = path/'trials'
            trials.mkdir(parents=True,exist_ok=True)
            rows = []
            for i in active:
                use = np.isfinite(flux[:,i])
                t,b = (x[use] for x in clock)
                native = flux[use,i],err[use,i],response[use,i]
                alternate = corrected_operator(*native,witness[use,i],b)
                values = corrected_operator(*native,primary[use,i],b)
                extra = PhaseEventVetter(t,b,*alternate,config)
                score,(signal,noise) = score_star(t,b,*values,THRESHOLDS,trials/f'{ids[i]}.npz',extra_vet=extra)
                route = route_with_vetting(score,periodic_scan(t,b,signal,noise),THRESHOLDS)
                rows.append(dict(source=int(ids[i]),**score) | route)
            write_json(path/'stars.json',rows)
            row = dict(detector=detector,settings=config,results=counts(rows),
                       alerts=[r['source'] for r in rows if r['vetted_alert']])
            comparisons.append(row)
            record('development_vetting_comparison','succeeded',**row)
            print(json.dumps(row),flush=True)
    write_json(comparison_path,comparisons)


def freeze_vetting(visits, record):
    path = OUTPUT/'holdout_freeze.json'
    if path.exists():
        raise ValueError('The holdout is already frozen')
    compared = OUTPUT/'development_vetting.json'
    pixels = OUTPUT/'four_alert_pixel_evidence.json'
    rows = json.loads(compared.read_text())
    cohorts = defaultdict(list)
    for row in rows:
        cohorts[row['settings']['label']].append(row)
    baseline = json.loads((REPLAY/'comparison.json').read_text())
    original_recovery = sum(row['after']['recovered'] for row in baseline)
    valid = []
    for label, members in cohorts.items():
        if {row['detector'] for row in members}!={'WFI01','WFI02','WFI03'}:
            raise ValueError('A development comparison is incomplete')
        alerts = sum(row['results']['vetted_transits'] for row in members)
        recovered = sum(row['results']['recovered'] for row in members)
        valid.append(dict(label=label,vetted_alerts=alerts,recovered=recovered,
                          retained_recovery_fraction=recovered/original_recovery))
    # Prefer the quietest arm among those which retain at least 90% of the
    # development sensitivity. If none does, choose the highest recovery arm.
    passing = [row for row in valid if row['retained_recovery_fraction']>=.90]
    selected = (min(passing,key=lambda r:(r['vetted_alerts'],-r['recovered'])) if passing
                else max(valid,key=lambda r:r['recovered']))
    recipe = dict(phase_orders=[1,2,3,4],minimum_reference_visits=200,minimum_references=4,
                  alternate_phase_order=3,alternate_if_selected_order=2)
    freeze = dict(detectors=list(HOLDOUT_DETECTORS),visits=visits,source_sha256=fingerprint(),
                  development_comparison_sha256=sha(compared),development_alert_evidence_sha256=sha(pixels),
                  calibration=recipe,settings=cohorts[selected['label']][0]['settings'],
                  selection=selected,development_options=valid,thresholds=list(THRESHOLDS),
                  depth=.01,scope='two independent detector fields, shared commissioning visit clock')
    with closing(sqlite3.connect(LEDGER.as_uri()+'?mode=ro',uri=True)) as db:
        if db.execute("SELECT 1 FROM runs WHERE job LIKE '%WFI04%' OR job LIKE '%WFI05%'").fetchone():
            raise ValueError('A fresh detector entered the ledger before freezing')
    write_json(path,freeze)
    record('holdout_vetting_frozen','succeeded',sha256=sha(path),**selected)
    print(json.dumps(selected),flush=True)


def verify_heldout(visits, record):
    rows = []
    manifest = {}
    path = OUTPUT/'holdout_freeze.json'
    with closing(sqlite3.connect(LEDGER.as_uri()+'?mode=ro',uri=True)) as db:
        if db.execute('PRAGMA integrity_check').fetchall()!=[('ok',)]:
            raise ValueError('Holdout SQLite integrity check failed')
        for detector in HOLDOUT_DETECTORS:
            freeze = verify_holdout_freeze(path,detector,visits)
            entries = dict(db.execute("SELECT e.stage,e.details FROM events e JOIN runs r ON r.id=e.run_id "
                                      "WHERE r.job=? AND r.status='succeeded' AND e.status='succeeded' "
                                      "AND e.stage IN ('verified_holdout_freeze','holdout_detector_archive_verified',"
                                      "'holdout_detector_staging_purged') ORDER BY e.id",
                                      (f'roman_lmc_17det_det-analyze_{detector}',)))
            if json.loads(entries['verified_holdout_freeze'])['sha256']!=sha(path):
                raise ValueError(f'{detector} ran under a different freeze')
            digests = json.loads(entries['holdout_detector_archive_verified'])['sha256']
            if json.loads(entries['holdout_detector_staging_purged'])['bytes_after']!=0:
                raise ValueError(f'{detector} staging purge was incomplete')
            folder = OUTPUT/'detectors'/detector
            if {p.relative_to(folder).as_posix() for p in folder.rglob('*') if p.is_file()}!=digests.keys():
                raise ValueError(f'{detector} output inventory differs from the archive')
            for name,checksum in digests.items():
                if sha(folder/name)!=checksum:
                    raise ValueError(f'{detector} archive checksum changed for {name}')
                manifest[f'detectors/{detector}/{name}'] = checksum
            cohort = json.loads((folder/'cohort_freeze.json').read_text())
            if cohort['visits']!=visits:
                raise ValueError(f'{detector} completed a different visit grid')
            result = folder/'results'
            original = json.loads((result/'baseline_dispositions.json').read_text())
            vetted = json.loads((result/'candidate_dispositions.json').read_text())
            if [row['source'] for row in original]!=[row['source'] for row in vetted]:
                raise ValueError('Holdout comparison source IDs changed')
            rows.append(dict(detector=detector,before=counts(original),after=counts(vetted),
                             alerts=[r for r in vetted if r['raw_alert']]))
    n = sum(row['after']['stars'] for row in rows)
    alerts = sum(row['after']['vetted_transits'] for row in rows)
    covered = sum(row['after']['covered'] for row in rows)
    recovered = sum(row['after']['recovered'] for row in rows)
    upper = float(beta.ppf(.95,alerts+1,n-alerts)) if alerts<n else 1.
    result = dict(detectors=rows,source_fingerprint=freeze['source_sha256'],covered=covered,recovered=recovered,
                  recovery=recovered/covered,unmodified_stars=n,vetted_alerts=alerts,
                  one_sided_95_alert_upper=upper,archive_files_verified=len(manifest))
    write_json(OUTPUT/'heldout_comparison.json',result)
    record('holdout_results_verified','succeeded',covered=covered,recovered=recovered,unmodified_stars=n,
           vetted_alerts=alerts,one_sided_95_alert_upper=upper,archive_files_verified=len(manifest))
    print(json.dumps(result),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('acquire-alerts','develop-vetting','freeze-vetting','verify-heldout'))
    stage = parser.parse_args().stage
    archive = SealedArchive()
    visits = archive.read('visit_freeze.json')['visits']['search']
    clock = solution_clock(visits)
    with progress_run(LEDGER,f'roman_lmc_{stage}') as record:
        with resource_log(OUTPUT/f'{stage}_resources.csv',working_set_guard=True) as metrics:
            if stage == 'acquire-alerts':
                acquire(archive,visits,clock,record)
            elif stage == 'develop-vetting':
                develop(archive,visits,clock,record)
            elif stage == 'freeze-vetting':
                freeze_vetting(visits,record)
            else:
                verify_heldout(visits,record)
        record('resource_monitor','succeeded',**metrics)


if __name__ == '__main__':
    main()
