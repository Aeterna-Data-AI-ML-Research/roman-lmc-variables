"""Confirm the archived Roman LMC leads using disjoint, locally stored exposures."""
from collections import Counter, defaultdict
import csv
from datetime import datetime
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from astropy.stats import sigma_clipped_stats
from photutils.psf import ImagePSF
from roman_datamodels import datamodels
from scipy.spatial import cKDTree

from expanded_sample import write_json
from kepler_native_transits import registered_centers
from roman_dense_cutouts import existing_products, sha
from roman_lmc_confirmation_stats import excess_test, good_flux, period_scan, periodic_test
from roman_lmc_discovery_pixels import FRESH, inputs, load, save_npz
from roman_lmc_discovery_search import catalog_matches
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_offline_differences import groups_for, localize
from roman_visit_precision import differential
from validate_source import csv_output


def archived(path, manifest=None):
    manifest = manifest or path.parent/'SHA256SUMS'
    name = path.relative_to(manifest.parent).as_posix()
    checks = dict(reversed(line.split('  ', 1)) for line in manifest.read_text().splitlines())
    if sha(path) != checks[name]:
        raise ValueError(f'Archived evidence checksum changed: {name}')
    return path


def select_leads(archive):
    original = json.loads(archived(archive/'candidate_vetting.json').read_text())['candidates']
    refined = archive/'offline-refinement'
    with archived(refined/'pointing_review_queue.csv').open() as stream:
        entrants = [row for row in csv.DictReader(stream) if row['previous_queue']=='False']
    with archived(refined/'difference_localizations.csv').open() as stream:
        localized = [row for row in csv.DictReader(stream) if row['status'] in ('target_supported','neighbor_supported')]
    with archived(refined/'pointing_entrant_light_curves.csv').open() as stream:
        corrected = defaultdict(dict)
        for row in csv.DictReader(stream):
            corrected[row['patch'],int(row['source'])][row['visit']] = float(row['flux_after'])
    lookup = {(row['patch'],row['source']):row for row in original}
    leads = {}
    for cohort, rows in (('pointing_entrant',entrants),('difference_localized',localized),
                         ('original_pending',[r for r in original if r['disposition']=='PENDING_INDEPENDENT_SIGNAL_REVIEW'])):
        for row in rows:
            key = row['patch'], int(row['source'])
            if key not in leads:
                leads[key] = dict(lookup.get(key,{}),patch=key[0],source=key[1],cohorts=[])
            lead = leads[key]
            lead['cohorts'].append(cohort)
            if cohort=='pointing_entrant':
                lead.update(detector=row['detector'],period_hours=float(row['period_hours']) if row['period_hours'] else None,
                            event={},corrected_curve=corrected[key])
    return list(leads.values())


def read_patch(work, archive, patch, leads, *, fixed_calibrators=None):
    path = work/f'{patch}_pixels.npz'
    meta = json.loads(archived(archive/f'{patch}_extraction.json').read_text())
    if sha(path) != meta['checkpoint_sha256']:
        raise ValueError(f'{patch}: discovery checkpoint checksum mismatch')
    with np.load(path) as saved:
        v = {key:saved[key] for key in ('xy','sky','brightness','ratio','eligible','visit','time',
                                       'flux','centers','fitted','truth','factor')}
    tree = cKDTree(v['xy'])
    wanted = {r['source'] for r in leads}
    nearby = tree.query_ball_point(v['xy'], 9.)
    restricted = {k for j in wanted for k in nearby[j]}
    eligible = [k for k in np.flatnonzero(v['eligible'] & (v['brightness']>0)) if k not in restricted]
    calibrators = (sorted((k for k in eligible if v['ratio'][k]<.15), key=lambda k:-v['brightness'][k])[:40]
                   if fixed_calibrators is None else fixed_calibrators)
    if wanted.intersection(calibrators):
        raise ValueError('Targets must be disjoint from the calibration ensemble')
    pool = np.array(sorted(set(eligible)-set(calibrators)))
    comparators = set()
    for row in leads:
        j = row['source']
        row['ra_deg'],row['dec_deg'] = map(float,v['sky'][:,j])
        controls = pool[(v['brightness'][pool]>=v['brightness'][j]/3)&(v['brightness'][pool]<=v['brightness'][j]*3)]
        if len(controls) < 12:
            controls = pool
        distance = np.linalg.norm(v['xy'][controls]-v['xy'][j],axis=1)
        contrast = np.abs(np.log(v['brightness'][controls]/v['brightness'][j]))
        crowding = np.abs(np.log1p(v['ratio'][controls])-np.log1p(v['ratio'][j]))
        ordered = np.argsort(distance/350 + 2*contrast + 2*crowding,kind='stable')
        row['controls'] = controls[ordered[:14]].tolist()
        comparators.update(row['controls'])
    stars = [*sorted(wanted), *calibrators, *sorted(comparators)]
    scene = {j:[j,*sorted((int(k) for k in nearby[j] if k!=j and v['brightness'][k]>=.015*v['brightness'][j]),
                           key=lambda k:-v['brightness'][k])[:5]] for j in stars}
    referenced = sorted({k for members in scene.values() for k in members})
    return dict(patch=patch,v=v,leads=leads,stars=stars,calibrators=calibrators,scene=scene,
                referenced=referenced,index={k:i for i,k in enumerate(referenced)},discovery_visits=set(v['visit']),
                psf=ImagePSF(v['fitted'],oversampling=4),alternate=ImagePSF(v['truth'],oversampling=4),measurements={})


def crop_stamp(frame, center):
    x,y = np.rint(center).astype(int)
    if min(x,y)<13 or x+13>=frame[0].shape[1] or y+13>=frame[0].shape[0]:
        return None
    box = np.s_[y-13:y+14,x-13:x+14]
    return (*(part[box].copy() for part in frame[:3]), np.array([x-13,y-13]))


def discovery_localization(context, data, metadata, destination, record):
    v = context['v']
    targets, tasks, output = {}, defaultdict(list), {}
    for row in context['leads']:
        j = row['source']
        if 'corrected_curve' in row:
            flux = np.array([row['corrected_curve'].get(visit,np.nan) for visit in v['visit']])
            selection = dict(row,event={'first':None})
        else:
            flux = v['flux'][:,j]
            selection = row
        valid = np.flatnonzero(np.isfinite(flux))
        sections = np.split(valid,np.flatnonzero(np.diff(v['time'][valid])>.5)+1)
        longest = max((v['time'][i[-1]]-v['time'][i[0]] for i in sections if len(i)),default=0.)
        row['discovery_baseline_hours'] = float(longest)
        high,low,sign = groups_for(selection,v['time'],flux)
        targets[j] = ({},high,low,sign)
        for i in set(high)|set(low):
            tasks[int(i)].append(j)
    _, rows, paths, name = inputs(data,metadata,context['patch'])
    if [r['visit'] for r in rows] != v['visit'].tolist():
        raise ValueError('Discovery exposure index changed')
    for i, ids in sorted(tasks.items()):
        if sha(paths[i]) != rows[i]['cutout_sha256']:
            raise ValueError(f'{paths[i].name}: discovery cutout checksum changed')
        frame,_,origin = load(paths[i],rows[i],name)
        for j in ids:
            center = v['centers'][i,j]-origin
            if np.isfinite(center).all() and (stamp:=crop_stamp(frame,center)) is not None:
                targets[j][0][i] = (*stamp[:3],stamp[3]+origin)
    for j, selection in targets.items():
        result, image = localize(*selection,v,j,context['scene'][j][1:],context['psf'])
        if image is not None:
            save_npz(destination/f'{context["patch"]}-{j}_discovery.npz',**image)
        output[j] = result
        record('discovery_difference_localization','succeeded',patch=context['patch'],source=j,result=result)
    return output


def dataset_clock(metadata):
    with (metadata/'visits_M.csv').open(encoding='utf-8-sig') as stream:
        rows = [row for row in csv.DictReader(stream) if row['exposure_type']=='WFI_IMAGE' and row['filters']=='F146×1']
    rows.sort(key=lambda row:row['start_utc'])
    block = 1
    prior = None
    for row in rows:
        current = datetime.fromisoformat(row['start_utc']).timestamp()
        if prior is not None and current-prior > 6*3600:
            block += 1
        row.update(block=block,epoch=current)
        prior = current
    return {row['visit_id']:row for row in rows}


def measures_on_frame(context, frame, wcs, origin, visit):
    sky = context['v']['sky'][:,context['referenced']]
    xy = np.asarray(wcs.invert(*sky,with_bounding_box=False)).T-origin
    groups = context['scene']
    index = context['index']
    wanted = {r['source'] for r in context['leads']}
    inside = np.isfinite(xy).all(axis=1)&np.all((xy>=15)&(xy<np.array(frame[0].shape[::-1])-15),axis=1)
    if not any(inside[index[j]] for j in wanted):
        return 0
    # Register from preselected ensemble stars, never from the target or its neighbors.
    calibrators = np.array([index[j] for j in context['calibrators'] if inside[index[j]]])
    if len(calibrators)<5:
        return 0
    force,_,matched = registered_centers(frame,wcs,{'bounds':origin},sky[:,calibrators])
    if matched < 5:
        return 0
    xy += np.median(force-xy[calibrators],axis=0)
    epoch = context['measurements'].setdefault(visit,dict(raw={},stamps={},centers={},coverage=set()))
    for j in context['stars']:
        if j in epoch['raw'] or not inside[index[j]]:
            continue
        scene = xy[[index[k] for k in groups[j]]]
        if not np.isfinite(scene).all():
            continue
        if j in wanted:
            epoch['coverage'].add(j)
        try:
            fit = corrected_aperture(frame,scene,context['psf'],refit_center=False)
            other = corrected_aperture(frame,scene,context['alternate'],refit_center=False)
        except (ValueError,np.linalg.LinAlgError):
            continue
        split = abs(fit['rate']-other['rate'])
        error = np.hypot(fit['formal']*fit['core_inflation'],split)
        epoch['raw'][j] = (fit['rate'],float(error),fit['throughput'])
        if context.get('error_diagnostics'):
            epoch.setdefault('errors',{})[j] = (fit['formal'],fit['formal']*fit['core_inflation'],
                                                 other['rate']-fit['rate'])
            if j in wanted:
                epoch.setdefault('detector_scene',{})[j] = scene+origin
        if j in wanted and (stamp:=crop_stamp(frame,scene[0])) is not None:
            epoch['stamps'][j] = stamp
            epoch['centers'][j] = scene
    return len(epoch['coverage'])


def full_frame(model, sky):
    wcs = model.meta.wcs
    xy = np.asarray(wcs.invert(*sky,with_bounding_box=False)).T
    limit = np.array(model.data.shape[::-1])
    valid = np.isfinite(xy).all(axis=1)&np.all((xy>=0)&(xy<limit),axis=1)
    if not valid.any():
        return None
    lower = np.maximum(0,np.floor(xy[valid].min(axis=0)).astype(int)-17)
    upper = np.minimum(limit,np.ceil(xy[valid].max(axis=0)).astype(int)+18)
    box = np.s_[lower[1]:upper[1],lower[0]:upper[0]]
    image,error,dq = (np.array(getattr(model,k)[box]) for k in ('data','err','dq'))
    bad = (dq!=0)|~np.isfinite(image)|~np.isfinite(error)|(error<=0)
    _,sky_level,sigma = sigma_clipped_stats(image,mask=bad)
    return (np.where(bad,0.,image-sky_level),error,dq,bad,float(sigma)),wcs,lower


def read_independent(contexts,data,clock,record):
    inventory = [(data/'roman-dense-lmc','visits','cutout',('development','holdout')),
                 (Path('/fresh'),'visits','cutout',('fresh',)),
                 (data/'roman-lmc-cadence','verified','product',('cadence',)),
                 (data/'roman-lmc-repeat','verified','product',('cadence',))]
    hashes = set()
    for folder,key,file,names in inventory:
        rows = json.loads((folder/'manifest.json').read_text())[key]
        for row in rows:
            visit = row['visit']
            digest = row['cutout_sha256']
            if visit not in clock or digest in hashes:
                continue
            detector = row['detector'].lower()
            selected = [(contexts[f'{detector}-{name}'],name) for name in names if f'{detector}-{name}' in contexts
                        and visit not in contexts[f'{detector}-{name}']['discovery_visits']]
            if not selected:
                continue
            path = folder/row[file]
            if not path.is_file():
                record('local_cutout_inventory','succeeded',product=path.name,available=False)
                continue
            if sha(path)!=digest:
                raise ValueError(f'{path.name}: independent cutout checksum changed')
            hashes.add(digest)
            for context,name in selected:
                count = measures_on_frame(context,*load(path,row,name),visit)
                record('independent_cutout_readback','succeeded',visit=visit,patch=context['patch'],covered=count,sha256=digest)
    for visit,row in sorted(existing_products(data).items(),key=lambda pair:pair[1]['utc']):
        selected = [c for p,c in contexts.items() if p.startswith(row['detector'].lower()+'-') and visit not in c['discovery_visits']]
        path = data/row['path']
        if not selected or visit not in clock or not path.is_file():
            continue
        payload = path.read_bytes()
        if hashlib.sha256(payload).hexdigest()!=row['sha256']:
            raise ValueError(f'{path.name}: independent full exposure checksum changed')
        with datamodels.open(io.BytesIO(payload)) as model:
            coverage = {}
            for context in selected:
                frame = full_frame(model,context['v']['sky'][:,context['referenced']])
                if frame is not None:
                    coverage[context['patch']] = measures_on_frame(context,*frame,visit)
        del payload
        record('independent_exposure_readback','succeeded',visit=visit,coverage=coverage,sha256=row['sha256'])


def normalize(flux,error,blocks):
    for block in np.unique(blocks):
        select = blocks==block
        good = select[:,None]&good_flux(flux,error)
        for j in np.flatnonzero(good.any(axis=0)):
            level = np.median(flux[good[:,j],j])
            if level>0:
                flux[select,j] = flux[select,j]/level-1
                error[select,j] /= level
            else:
                flux[select,j] = np.nan
                error[select,j] = np.nan


def calibrated_curves(context, clock, record, *, drop_visit=None):
    stars = context['stars']
    visits = sorted((v for v in context['measurements'] if v!=drop_visit),key=lambda v:clock[v]['epoch'])
    epochs = [context['measurements'][v] for v in visits]
    time = np.array([clock[v]['epoch']/3600 for v in visits])
    blocks = np.array([clock[v]['block'] for v in visits],dtype=int)
    if len(time):
        time -= time[0]
    raw = np.full((len(epochs),len(stars),3),np.nan)
    stamps_index = {j:i for i,j in enumerate(stars)}
    for i, epoch in enumerate(epochs):
        for j, measure in epoch['raw'].items():
            raw[i,stamps_index[j]] = measure
    calibrators = np.array([stamps_index[j] for j in context['calibrators']],dtype=int)
    flux,error,factor = np.full((3,*raw.shape[:2]),np.nan)
    # Differential calibration is separate per block and calibrators are disjoint from held-out comparisons.
    for block in np.unique(blocks):
        select = blocks==block
        f,e,_ = differential(raw[select],calibrators,np.arange(select.sum()),True)
        flux[select],error[select] = f,e
        factor[select] = np.divide(raw[select,:,0],f,out=np.full_like(f,np.nan),where=np.isfinite(f)&(f!=0))
        record('independent_differential_calibration','succeeded',patch=context['patch'],block=int(block),
               registered_visits=int(select.sum()),calibrated_visits=int(np.isfinite(f).any(axis=1).sum()),
               median_usable_calibrators=float(np.median(np.isfinite(raw[select][:,calibrators,0]).sum(axis=1))))
    if len(visits) and not np.isfinite(flux[:, :len(context['leads'])]).any():
        raise ValueError(f'{context["patch"]}: no registered target survived differential calibration')
    normalize(flux,error,blocks)
    return visits, epochs, time, blocks, flux, error, factor, stamps_index


def independent_difference(context, j, epochs, blocks, values, usable, factor):
    split = defaultdict(list)
    epoch_stamps = {}
    nscene = len(context['scene'][j])
    centers = np.full((len(epochs),nscene,2),np.nan)
    for i in np.flatnonzero(usable):
        if j in epochs[i]['stamps']:
            epoch_stamps[i] = epochs[i]['stamps'][j]
            centers[i] = epochs[i]['centers'][j]
            split[blocks[i]].append(i)
    block = int(max(split,key=lambda key:len(split[key]))) if split else None
    order = sorted(split[block],key=lambda i:values[i]) if block is not None else []
    size = min(8,len(order)//3)
    delta,image = localize(epoch_stamps,order[-size:] if size else [],order[:size],1,
                           dict(centers=centers,factor=factor),0,list(range(1,nscene)),context['psf'])
    if 'best_source' in delta:
        delta['source_ids'] = context['scene'][j]
        delta['best_source'] = context['scene'][j][delta['best_source']]
    return delta, image, block


def compare(context, clock, discovery, catalogs, destination, alpha, record):
    visits,epochs,time,blocks,flux,error,factor,stamps_index = calibrated_curves(context,clock,record)
    output = []
    for row in context['leads']:
        j = row['source']
        col = stamps_index[j]
        values, noise = flux[:,col],error[:,col]
        usable = good_flux(values,noise)
        controls = [stamps_index[k] for k in row['controls']]
        phase_free = excess_test(values,noise,blocks,flux[:,controls].T,error[:,controls].T)
        scan = period_scan(time,noise,blocks,usable,row['period_hours'],row['discovery_baseline_hours'])
        periodic = periodic_test(scan,values,time,blocks,alpha,phase_free.get('comparison_reduced_chi2',1.),
                                 j,row['period_hours'])
        delta,image,block = independent_difference(context,j,epochs,blocks,values,usable,factor[:,col])
        if image is not None:
            save_npz(destination/f'{context["patch"]}-{j}_independent.npz',**image)
        if delta['status']=='neighbor_supported' or discovery[j]['status']=='neighbor_supported':
            status='neighbor_supported'
        elif usable.sum()<10:
            status='insufficient_aperture_visits'
        elif (delta['status']=='target_supported' and periodic.get('lobe_p_value',1.)<alpha
              and 22.8<=periodic['best_period_hours']*60<=25.2):
            status='pointing_alias_review'
        elif delta['status']=='target_supported' and periodic.get('lobe_p_value',1.)<alpha:
            status='periodic_repeat'
        elif (delta['status']==discovery[j]['status']=='target_supported'
              and phase_free.get('p_value',1.)<alpha):
            status='phase_free_repeat'
        elif 'p_value' not in phase_free and not periodic:
            status='insufficient_comparison_or_phase_coverage'
        else:
            status='no_independent_confirmation'
        result = dict(patch=context['patch'],source=j,ra_deg=row['ra_deg'],dec_deg=row['dec_deg'],cohorts=row['cohorts'],
                      discovery_detector=row['detector'],discovery_period_hours=row['period_hours'],
                      discovery_baseline_hours=row['discovery_baseline_hours'],catalogs=catalogs[j],
                      discovery_localization=discovery[j],independent_localization=delta,localization_block=block,
                      covered_visits={str(b):sum(j in e['coverage'] for e,k in zip(epochs,blocks,strict=True) if k==b) for b in (1,2)},
                      usable_visits={str(b):int(np.count_nonzero(usable&(blocks==b))) for b in (1,2)},
                      median_fractional_error=float(np.median(noise[usable])) if usable.any() else None,
                      phase_free=phase_free,periodic=periodic,status=status)
        name = f'{context["patch"]}-{j}'
        csv_output(destination/f'{name}_light_curve.csv',[dict(visit=v,utc=clock[v]['start_utc'],block=int(blocks[i]),
             flux=float(values[i]),error=float(noise[i]),usable=bool(usable[i])) for i,v in enumerate(visits)
             if j in epochs[i]['coverage']],fields=['visit','utc','block','flux','error','usable'])
        output.append(result)
        record('independent_confirmation_result','succeeded',result=result)
    return output


def run(work, analysis, archive, record, *, reuse_discovery=False):
    data, metadata = Path('/data'),Path('/metadata')
    leads = select_leads(archive)
    if not leads:
        raise ValueError('No archived leads')
    alpha = .05 / (2*len(leads))
    clock = dataset_clock(metadata)
    destination = analysis/'targets'
    destination.mkdir(exist_ok=True)
    contexts, discovery, catalogs = {}, {}, {}
    prior = {}
    if reuse_discovery:
        old = archived(archive/'confirmation'/'independent_report.json')
        prior = {(r['patch'],r['source']):r for r in json.loads(old.read_text())['results']}
        if set(prior)!={(r['patch'],r['source']) for r in leads}:
            raise ValueError('Archived discovery check has a different cohort')
    for patch in sorted({row['patch'] for row in leads}):
        selected = [r for r in leads if r['patch']==patch]
        context = read_patch(work,archive,patch,selected)
        contexts[patch] = context
        catalogs[patch] = catalog_matches(selected,archive,patch,reuse_cones=True)
        record('offline_catalog_crossmatch','succeeded',patch=patch,targets=len(selected),matches=catalogs[patch])
        if reuse_discovery:
            discovery[patch] = {}
            for row in selected:
                old = prior[patch,row['source']]
                if old['discovery_period_hours']!=row['period_hours']:
                    raise ValueError('Archived discovery check has a different period')
                row['discovery_baseline_hours'] = old['discovery_baseline_hours']
                discovery[patch][row['source']] = old['discovery_localization']
            record('reuse_verified_discovery_localization','succeeded',patch=patch,targets=len(selected))
        else:
            discovery[patch] = discovery_localization(context,data,metadata,destination,record)
    read_independent(contexts,data,clock,record)
    results = [r for patch,context in contexts.items()
               for r in compare(context,clock,discovery[patch],catalogs[patch],destination,alpha,record)]
    fields = ['patch','source','cohorts','status','usable_early','usable_late','discovery_period_hours','best_period_hours',
              'lobe_p_value','excess_p_value','discovery_localization','independent_localization','variable_catalog_matches',
              'median_fractional_error']
    summaries = [dict(r,cohorts=','.join(r['cohorts']),
               usable_early=r['usable_visits']['1'],usable_late=r['usable_visits']['2'],
               best_period_hours=r['periodic'].get('best_period_hours'),lobe_p_value=r['periodic'].get('lobe_p_value'),
               excess_p_value=r['phase_free'].get('p_value'),discovery_localization=r['discovery_localization']['status'],
               independent_localization=r['independent_localization']['status'],
               variable_catalog_matches=sum(m['variable_catalog'] for m in r['catalogs']['matches'])) for r in results]
    csv_output(analysis/'confirmation_summary.csv',[{key:r[key] for key in fields} for r in summaries],fields=fields)
    return dict(candidate_count=len(leads),familywise_alpha=.05,per_metric_alpha=alpha,
                cohorts=dict(Counter(c for row in leads for c in row['cohorts'])),
                statuses=dict(Counter(r['status'] for r in results)),results=results)
