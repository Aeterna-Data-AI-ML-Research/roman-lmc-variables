"""Diagnose the 1272/1252 residuals and validate local scene changes on unused visits."""

import argparse
import csv
import json
import signal
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import qr
from scipy.optimize import minimize, nnls
from scipy.spatial import cKDTree

from crowded_psf import MIN_FIT_PIXELS, PSF_RADIUS, scene_matrix
from expanded_photometry import (SIZE, common_catalog, fit_block_models, locate_patch, read_frame,
                                 sources, to_epoch)
from expanded_sample import stop, write_json
from holdout_photometry import PAIR, constancy
from holdout_sample import validate_selection
from pointing_diagnostics import load_photometry
from progress import progress_run
from real_photometry import align, footprints, resource_log
from validate_source import FOLDS, HALF, HEIGHT, csv_output, four_models, profile_fit


@dataclass
class Stamp:
    row: dict
    psf: object
    sky_map: np.ndarray
    xy: np.ndarray
    pair: np.ndarray
    weight: np.ndarray
    data: np.ndarray
    nuisance: np.ndarray
    basis: np.ndarray
    projected_data: np.ndarray
    apertures: np.ndarray
    focus: np.ndarray
    folds: np.ndarray
    dq: np.ndarray

    def project(self, array):
        return array - self.basis @ (self.basis.T @ array)

    def template(self, center):
        use = np.all(np.abs(self.xy - np.round(center)) <= PSF_RADIUS, axis=1)
        result = np.zeros(len(self.xy))
        x, y = self.xy[use].T
        result[use] = self.psf.evaluate(x, y, 1, *center) * self.weight[use]
        return result

    def pair_templates(self, offsets, spread=None):
        target, neighbor = self.pair + offsets @ self.sky_map.T
        first, second = self.template(target), self.template(neighbor)
        if spread is not None:
            shift = self.sky_map @ spread
            second = 0.5*second + 0.25*(self.template(neighbor+shift) + self.template(neighbor-shift))
        return np.column_stack((first, second))


def stamp(frame, row, psf, positions, neighbors, sky_map, scale):
    image, error, dq, mask, _ = frame
    center = np.round(positions[PAIR].mean(axis=0)).astype(int)
    left, bottom = center-HALF
    right, top = center+HALF+1
    region = np.s_[bottom:top, left:right]
    if left < 0 or bottom < 0 or image[region].shape != (HEIGHT, HEIGHT):
        raise ValueError(f'Native stamp crosses detector bounds for {row["visit"]}')
    offset = np.array([left, bottom])
    pair = positions[PAIR]-offset
    surrounding = np.vstack((np.delete(positions, PAIR, axis=0), neighbors))-offset
    inside = np.all((surrounding >= -PSF_RADIUS) & (surrounding < HEIGHT+PSF_RADIUS), axis=1)
    good = ~mask[region].ravel()
    weight = scale/error[region].ravel()[good]
    data = image[region].ravel()[good]*weight/scale
    nuisance = scene_matrix((HEIGHT, HEIGHT), surrounding[inside], psf).toarray()[good]*weight[:, None]
    basis, triangular, _ = qr(nuisance, mode='economic', pivoting=True, check_finite=False)
    diag = np.abs(np.diag(triangular))
    basis = basis[:, :np.count_nonzero(diag > diag[0]*1e-9)]
    projected = data - basis @ (basis.T @ data)
    yy, xx = np.indices((HEIGHT,HEIGHT))
    pixels = np.column_stack((xx.ravel()[good], yy.ravel()[good]))
    boxes = np.array([np.all(np.abs(pixels-np.round(p)) <= 5, axis=1) for p in pair])
    focus = np.any([np.linalg.norm(pixels-p, axis=1) <= 4 for p in pair], axis=0)
    index = ((xx+2*yy)%FOLDS).ravel()[good]
    return Stamp(row, psf, sky_map, pixels, pair, weight, data, nuisance, basis, projected,
                 boxes, focus, index, footprints(dq[region], pair))


def fit_projected(templates, data):
    normal = templates.T @ templates
    flux = np.linalg.solve(normal, templates.T @ data)
    return flux, data-templates @ flux, np.linalg.inv(normal)


def model_pixels(s, model):
    params = model['blocks'][str(s.row['block'])]
    target = s.pair_templates(np.array(params['offsets']), params.get('spread'))
    data = s.data
    if model.get('components') and not model.get('free_components'):
        data = data - component_templates(s, model) @ params['component_flux']
    return target, data


def component_templates(s, model):
    return np.column_stack([s.template(s.pair[1] + s.sky_map @ shift)
                            for shift in model['components']])


def model_loss(stamps, offsets, spread=None):
    total = 0.0
    for s in stamps:
        target = s.project(s.pair_templates(offsets, spread))
        _, residual, _ = fit_projected(target, s.projected_data)
        total += residual @ residual
    return total


def learn_shifts(stamps, record):
    baseline, centroid, broadened = ({'blocks': {}} for _ in range(3))
    for b in (1,2):
        train = [s for s in stamps if s.row['block'] == b]
        key = str(b)
        zero = np.zeros((2,2))
        baseline['blocks'][key] = {'offsets':zero.tolist()}
        # Pool shape parameters across visits while profiling independent stellar fluxes.
        func = lambda p: model_loss(train, p.reshape(2,2))
        offset = minimize(func, zero.ravel(), method='Powell', bounds=[(-0.65,0.65)]*4,
                          options={'xtol':0.003,'ftol':1e-7,'maxiter':30})
        if not np.isfinite(offset.fun):
            raise ValueError(f'Centroid fit failed in block {b}')
        shifted = offset.x.reshape(2,2)
        centroid['blocks'][key] = {'offsets':shifted.tolist()}
        def spread_loss(p):
            return model_loss(train, p[:4].reshape(2,2), p[4:])
        seeds = ([0.5,0.05],[0.05,0.5])
        attempts = [minimize(spread_loss, np.r_[offset.x, seed], method='Powell',
                    bounds=[(-0.65,0.65)]*4+[(-1.25,1.25)]*2,
                    options={'xtol':0.008,'ftol':1e-7,'maxiter':24}) for seed in seeds]
        best = min(attempts, key=lambda item:item.fun)
        if not np.isfinite(best.fun):
            raise ValueError(f'Width fit failed in block {b}')
        broadened['blocks'][key] = {'offsets':best.x[:4].reshape(2,2).tolist(),
                                     'spread':best.x[4:].tolist()}
        record('learn_centroids_and_width', 'succeeded', block=b, visits=len(train),
               baseline_sse=float(func(zero.ravel())), centroid_sse=float(offset.fun),
               broadened_sse=float(best.fun), centroid=centroid['blocks'][key],
               broadened=broadened['blocks'][key])
    return {'baseline':baseline, 'centroids':centroid, 'broadened':broadened}


def residual_grid(stamps, model, catalog_offsets, output, record, step):
    """Locate coherent positive residuals with a common sky position and block fluxes."""
    radius = 7.5
    grid = np.array([(x,y) for x in np.arange(-radius,radius+0.01,0.5)
                     for y in np.arange(-radius,radius+0.01,0.5)])
    forbidden = cKDTree(np.vstack((catalog_offsets, np.asarray(model.get('components', [])).reshape(-1,2))))
    ok = (forbidden.query(grid)[0] >= 0.9) & (np.linalg.norm(grid,axis=1) <= radius)
    grid = grid[ok]
    profiles = []
    for s in stamps:
        target, data = model_pixels(s, model)
        design = s.project(target)
        _, residual, _ = fit_projected(design, s.project(data))
        basis, _ = qr(design, mode='economic', check_finite=False)
        profiles.append((basis,residual))
    def evaluate(choices):
        cross = np.zeros((len(choices),2))
        norms = np.zeros_like(cross)
        for s,(basis,residual) in zip(stamps,profiles,strict=True):
            b = s.row['block']-1
            templates = np.column_stack([s.template(s.pair[1] + s.sky_map @ shift) for shift in choices])
            profiled = s.project(templates)
            profiled -= basis @ (basis.T @ profiled)
            cross[:,b] += residual @ profiled
            norms[:,b] += np.sum(profiled**2, axis=0)
        flux = np.maximum(cross,0)/norms
        return np.sum(flux**2*norms, axis=1), flux
    score, strengths = evaluate(grid)
    top = grid[np.argmax(score)]
    finer = np.array([top + (x,y) for x in np.arange(-0.4,0.401,0.1) for y in np.arange(-0.4,0.401,0.1)])
    fine = finer[(forbidden.query(finer)[0] >= 0.9) & (np.linalg.norm(finer,axis=1) <= radius)]
    score_fine, strength_fine = evaluate(fine)
    best = int(np.argmax(score_fine))
    peak = fine[best]
    strengths_out = strength_fine[best].tolist()
    rows = [{'dx':float(x),'dy':float(y),'delta_chi2':float(v),
             'block_1_flux':float(f[0]),'block_2_flux':float(f[1])}
            for (x,y),v,f in zip(grid,score,strengths,strict=True)]
    csv_output(output/f'residual_search_{step}.csv', rows)
    record('search_missing_component', 'succeeded', step=step, reference_dxdy=peak.tolist(),
           radius_px=float(np.linalg.norm(peak)), nearest_catalog_center_px=float(cKDTree(catalog_offsets).query(peak)[0]),
           discovery_delta_chi2=float(score_fine[best]), flux_by_block=strengths_out)
    updated = {'components':model.get('components', [])+[peak.tolist()],
               'blocks':{key:dict(params) for key,params in model['blocks'].items()}}
    for b in (1,2):
        matrices, flux_data = [], []
        for s in (item for item in stamps if item.row['block'] == b):
            base = s.project(s.pair_templates(np.array(updated['blocks'][str(b)]['offsets']),
                                             updated['blocks'][str(b)].get('spread')))
            pair_basis,_ = qr(base,mode='economic',check_finite=False)
            matrix = s.project(component_templates(s,updated))
            matrices.append(matrix-pair_basis @ (pair_basis.T @ matrix))
            flux_data.append(s.projected_data-pair_basis @ (pair_basis.T @ s.projected_data))
        flux,_ = nnls(np.vstack(matrices),np.concatenate(flux_data))
        updated['blocks'][str(b)]['component_flux'] = flux.tolist()
    return updated


def assess(s, model):
    columns, data = model_pixels(s, model)
    nuisance = s.nuisance
    project = s.project
    if model.get('free_components'):
        extra = component_templates(s,model)
        nuisance = np.column_stack((nuisance,extra))
        extra_basis,_ = qr(s.project(extra),mode='economic',check_finite=False)
        def project(array):
            base = s.project(array)
            return base - extra_basis @ (extra_basis.T @ base)
    flux, residual, inv = fit_projected(project(columns),project(data))
    dof = np.maximum(1,s.apertures.sum(axis=1)-1)
    # Match the production 11×11 definition at the original centers.
    reduced = np.sum(s.apertures*residual**2,axis=1)/dof
    pixel_folds = []
    mse, counts = np.zeros(2), np.zeros(2)
    for fold in range(FOLDS):
        train = s.folds != fold
        test = ~train
        normal,rhs,coef,_,_ = profile_fit(columns[train],nuisance[train],data[train])
        f = np.linalg.solve(normal,rhs)
        pred = columns[test] @ f + nuisance[test] @ (coef[:,0]-coef[:,1:] @ f)
        err = (data[test]-pred)**2
        mse += s.apertures[:,test] @ err
        counts += s.apertures[:,test].sum(axis=1)
        focus = test & s.focus
        pixel_folds.append((normal,rhs,columns[focus],nuisance[focus],coef,data[focus]))
    return {'flux':flux, 'error':np.sqrt(np.diag(inv)), 'reduced':reduced, 'mse':mse/counts,
            'count':s.apertures.sum(axis=1), 'folds':pixel_folds, 'core_dq':s.dq}


def evaluate_models(stamps, models, training_size, floors, output, record):
    blocks = np.array([s.row['block'] for s in stamps])
    subsets = {'discovery':np.arange(len(stamps))<training_size,
               'holdout':np.arange(len(stamps))>=training_size}
    result, rows = {}, []
    for name, model in models.items():
        record('refit_model', 'started', model=name)
        trials = [assess(s,model) for s in stamps]
        result[name] = {}
        flux = np.array([r['flux'] for r in trials])
        reduced = np.array([r['reduced'] for r in trials])
        mse = np.array([r['mse'] for r in trials])
        errors = np.array([r['error'] for r in trials])*np.sqrt(np.maximum(reduced,1))
        errors = np.hypot(errors, flux*np.array([floors[str(b)] for b in blocks])[:,None])
        valid = np.array([(r['core_dq']==0)&(r['count']>=MIN_FIT_PIXELS)&(r['reduced']<15)
                          &(r['flux']>0)&np.isfinite(r['error']) for r in trials])
        for j,(s,t) in enumerate(zip(stamps,trials,strict=True)):
            for i,star in enumerate(PAIR):
                rows.append({'visit':s.row['visit'],'block':s.row['block'],'source_id':int(star+1),
                             'sample':'discovery' if j<training_size else 'holdout','model':name,
                             'flux':float(flux[j,i]),'effective_error':float(errors[j,i]),
                             'reduced_chi2':float(reduced[j,i]),'heldout_pixel_mse':float(mse[j,i]),
                             'core_dq':int(t['core_dq'][i]),'usable':bool(valid[j,i])})
        for label, subset in subsets.items():
            folder = output/name/label
            folder.mkdir(parents=True,exist_ok=True)
            def log(stage,status,**details):
                record(stage,status,scene_model=name,sample=label,**details)
            h = four_models([r for r,use in zip(trials,subset,strict=True) if use],blocks[subset],folder,log)
            result[name][label] = {}
            for i,star in enumerate(PAIR):
                s = constancy(flux[:,i],errors[:,i],valid[:,i]&subset,blocks)
                result[name][label][str(star+1)] = {'median_reduced_chi2':float(np.median(reduced[subset,i])),
                    'median_heldout_mse':float(np.median(mse[subset,i])), 'constancy':s}
            result[name][label]['hypotheses'] = h
        record('refit_model', 'succeeded', model=name, epochs=len(stamps))
    csv_output(output/'blend_measurements.csv', rows)
    return result


def run(args, record):
    data, output = args.data, args.output
    archive = json.loads((data/'lmc-sample/manifest.json').read_text())
    new = json.loads((data/'lmc-holdout/manifest.json').read_text())
    validate_selection(new,archive)
    combined = archive+new
    original, meta = load_photometry(args.previous,archive)
    with (args.holdout/'holdout_pair.csv').open(newline='') as stream:
        new_scales = {r['visit']:float(r['relative_scale']) for r in csv.DictReader(stream) if r['source_id']=='1272'}
    if {row['visit'] for row in new} != new_scales.keys():
        raise ValueError('Holdout scales do not describe the 12 unused exposures')
    ri,ref,origin,wcs,bounds = locate_patch(data,combined,record)
    if origin.tolist() != meta['patch_origin_xy']:
        raise ValueError('Reference patch changed')
    frame = read_frame(data/archive[ri]['path'],bounds[ri])
    _, detections = sources(frame[0],frame[3],frame[4])
    detections += bounds[ri][:2]
    pos = detections[np.all((detections>=origin+22)&(detections<origin+SIZE-22),axis=1)]
    psfs,reps = fit_block_models(data,archive,bounds[:len(archive)],wcs[:len(archive)],ref,pos,record)
    neighbors = common_catalog(detections,pos,reps)
    catalog_offsets = np.vstack((pos,neighbors))-pos[PAIR[1]]
    stored = []
    for j,row in enumerate(combined):
        record('prepare_native_pixels','started',visit=row['visit'],block=row['block'])
        origin_j = np.array(bounds[j][:2])
        prediction = to_epoch(ref,wcs[j],pos)-origin_j
        frame = read_frame(data/row['path'],bounds[j])
        if j < len(archive):
            offset = np.array(meta['epoch_diagnostics'][j]['offset_xy'])
            scale = float(original['flux'][j,PAIR[0]]/original['scaled_flux'][j,PAIR[0]])
            expected = np.column_stack((original['detector_x'][j],original['detector_y'][j]))
            np.testing.assert_allclose(prediction+offset+origin_j,expected,atol=1e-6,rtol=0)
        else:
            catalog, xy = sources(frame[0],frame[3],frame[4])
            offset,_,_ = align(prediction,catalog,xy)
            scale = new_scales[row['visit']]
        extra = to_epoch(ref,wcs[j],neighbors)-origin_j+offset
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f'Bad archived flux scale for {row["visit"]}')
        anchor = pos[PAIR[1]]
        geometry = to_epoch(ref,wcs[j],np.vstack((anchor, anchor+np.eye(2)*0.1)))
        jacobian = ((geometry[1:] - geometry[0]) / 0.1).T
        stored.append(stamp(frame,row,psfs[row['block']],prediction+offset,extra,jacobian,scale))
        record('prepare_native_pixels','succeeded',visit=row['visit'],block=row['block'],
               usable_pixels=len(stored[-1].data), dq=stored[-1].dq.tolist())
        print(f'{len(stored)}/45 native stamps prepared',flush=True)
    original_stamps = stored[:len(archive)]
    models = learn_shifts(original_stamps,record)
    model = models['broadened']
    for step in range(1,4):
        model = residual_grid(original_stamps,model,catalog_offsets,output,record,step)
        models[f'components_{step}'] = model
    models['components_free'] = {**model,'free_components':True}
    floors = meta['block_scatter_floors']
    result = evaluate_models(stored,models,len(archive),floors,output,record)
    write_json(output/'blend_diagnosis.json',{'models':models,'results':result,'visits':len(combined),
                                             'training_visits':len(archive),'holdout_visits':len(new)})
    record('write_blend_diagnosis','succeeded',models=list(models),visits=len(combined))


def review(output, record):
    """Check the original blend veto on the saved fits without refitting pixels."""
    with (output/'blend_measurements.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    summary = {}
    for model in sorted({row['model'] for row in rows}):
        picked = [row for row in rows if row['model'] == model]
        by_source = {str(i+1): {row['visit']: row for row in picked if row['source_id'] == str(i+1)}
                     for i in PAIR}
        target, neighbor = (by_source[str(i+1)] for i in PAIR)
        if target.keys() != neighbor.keys() or len(target) != 45:
            raise ValueError(f'Incomplete measurement grid for {model}')
        model_result = {}
        for sample in ('discovery', 'holdout', 'all'):
            scope = [visit for visit, row in target.items() if sample == 'all' or row['sample'] == sample]
            residuals = [{}, {}]
            for b in ('1','2'):
                for group, z in zip((target,neighbor),residuals,strict=True):
                    active = [i for i in scope if group[i]['block'] == b and group[i]['usable'] == 'True']
                    if len(active) < 3:
                        continue
                    vals = np.array([float(group[i]['flux']) for i in active])
                    errors = np.array([float(group[i]['effective_error']) for i in active])
                    scores = (vals - np.average(vals,weights=1/errors**2))/errors
                    z.update(zip(active,scores.tolist(),strict=True))
            zt, zn = residuals
            excursions = [i for i in zt if abs(zt[i])>=3]
            model_result[sample] = {'target_excursion_visits':excursions,
                 'target_excursions_with_measured_neighbor':sum(i in zn for i in excursions),
                 'coincident_neighbor_excursions':[i for i in excursions if i in zn and abs(zn[i])>=3],
                 'paired_usable_visits':sum(target[i]['usable'] == neighbor[i]['usable'] == 'True' for i in scope),
                 'neighbor_checkable_visits':len(zn),
                 'max_neighbor_abs_z':max(map(abs,zn.values()),default=None)}
        summary[model] = model_result
        record('neighbor_veto_review','succeeded',model=model,**model_result)
    write_json(output/'neighbor_veto_review.json',summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--previous',type=Path,default=Path('/previous'))
    parser.add_argument('--holdout',type=Path,default=Path('/holdout'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--review-only',action='store_true')
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    if args.review_only:
        with progress_run(args.output/'progress.sqlite3','lmc_45_neighbor_veto_review') as record:
            review(args.output,record)
        return
    with progress_run(args.output/'progress.sqlite3','lmc_45_blend_diagnostics') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as resources:
            run(args,record)
        record('resource_monitor','succeeded',**resources)


if __name__ == '__main__':
    main()
