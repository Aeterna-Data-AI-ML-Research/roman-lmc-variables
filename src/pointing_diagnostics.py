"""Test pooled-PSF residuals and fluxes against phase, pointing and guide jitter."""

import argparse
import csv
import json
import signal
from pathlib import Path

import numpy as np
from roman_datamodels import datamodels
from scipy.spatial import cKDTree
from scipy.stats import chi2

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


MODELS = {'constant': [], 'phase': list(range(4)), 'pointing': list(range(4, 10)),
          'jitter': [10, 11], 'combined': list(range(12))}
TARGET, NEIGHBOR = 1271, 1251
RIDGE = 3.0
COLUMNS = ('detector_x', 'detector_y', 'flux', 'flux_err', 'scaled_flux', 'reduced_chi2',
           'fit_flags', 'dq_core', 'usable')


def load_photometry(directory, visits):
    report = json.loads((directory/'run.json').read_text())
    if report['visits'] != visits:
        raise ValueError('Pooled photometry and verified manifest describe different visits')
    indices = {row['visit']: i for i, row in enumerate(visits)}
    fields = np.full((len(visits), report['sources'], len(COLUMNS)), np.nan)
    seen = np.zeros(fields.shape[:2], dtype=bool)
    with (directory/'photometry.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            index, star = indices[row['visit']], int(row['source_id'])-1
            if seen[index, star]:
                raise ValueError('Duplicate source-visit measurement')
            fields[index, star] = [float(row[key]) if key != 'usable' else row[key] == 'True'
                                   for key in COLUMNS]
            seen[index, star] = True
    if not seen.all():
        raise ValueError('Incomplete source-visit measurement grid')
    return dict(zip(COLUMNS, fields.transpose(2, 0, 1), strict=True)), report


def visit_features(data, visits, diagnostics, record):
    ref = next(row for row in visits if row['visit'] == '0101802001001002195')
    with datamodels.open(data/ref['path']) as model:
        anchor = model.meta.wcs(768, 768)
    output = []
    for row, diagnostic in zip(visits, diagnostics, strict=True):
        with datamodels.open(data/row['path']) as model:
            x, y = (float(v) for v in model.meta.wcs.invert(*anchor))
            guide = model.meta.guide_star
            item = {'visit': row['visit'], 'block': row['block'], 'wcs_x': x, 'wcs_y': y,
                    'registration_x': diagnostic['offset_xy'][0],
                    'registration_y': diagnostic['offset_xy'][1],
                    'registration_scatter': diagnostic['residual_px'],
                    'jitter_major': float(guide.jitter_major), 'jitter_minor': float(guide.jitter_minor),
                    'guide_id': str(guide.guide_star_id), 'guide_quality': str(guide.jitter_quality)}
        output.append(item)
        record('read_visit_pointing', 'succeeded', **item)
    keys = ('wcs_x','wcs_y','registration_x','registration_y','registration_scatter',
            'jitter_major','jitter_minor')
    values = np.array([[row[key] for key in keys] for row in output])
    if not np.isfinite(values).all():
        raise ValueError('Non-finite pointing or guide measurements')
    blocks = np.array([row['block'] for row in visits])
    offsets = values[:, :2].copy()
    for b in (1, 2):
        offsets[blocks == b] -= np.median(offsets[blocks == b], axis=0)
    radii = np.linalg.norm(offsets, axis=1)
    for row, xy, rad in zip(output, offsets, radii, strict=True):
        row.update(dither_x=float(xy[0]), dither_y=float(xy[1]), dither_radius=float(rad))
    return np.column_stack((offsets, radii, values[:, 2:])), output


def make_design(fields, pointing):
    xy = 2*np.pi*np.stack((fields['detector_x'], fields['detector_y']), axis=-1)
    phase = np.concatenate((np.sin(xy), np.cos(xy)), axis=-1)
    return np.concatenate((phase, np.broadcast_to(pointing[:, None, :],
                                                   (*phase.shape[:2], pointing.shape[1]))), axis=-1)


def weighted_means(array, weights, axis=0):
    numerator = np.sum(array * weights, axis=axis)
    denominator = np.sum(weights, axis=axis)
    return np.divide(numerator, denominator, out=np.zeros_like(numerator), where=denominator > 0)


def loo_panel(response, design, valid, block, error=None, requested_star=None, shared=True):
    """Predict entire omitted visits with training-only source and block intercepts."""
    predictions = {key: np.full_like(response, np.nan) for key in MODELS}
    terms = {key: np.full_like(response, np.nan) for key in MODELS}
    transfer = {key: np.full(len(block), np.nan) for key in MODELS}
    weights = np.where(valid, 1.0 if error is None else 1/error**2, 0.0)
    if error is None:
        weights /= np.maximum(weights.sum(axis=1, keepdims=True), 1)
    safe_response = np.where(valid, response, 0)
    global_reference = np.median(design.reshape(-1, design.shape[-1]), axis=0)
    for epoch, b in enumerate(block):
        w = weights.copy()
        w[epoch] = 0
        support = (w[block == b] > 0).sum(axis=0) >= 4
        observed = valid[epoch] & support
        if not shared:
            w[block != b] = 0
        y_center, x_center = safe_response.copy(), design.copy()
        train_mean = None
        for use_block in (1, 2):
            include = block == use_block
            center = weighted_means(safe_response[include], w[include])
            location = weighted_means(design[include], w[include, :, None])
            y_center[include] -= center
            x_center[include] -= location
            if use_block == b:
                train_mean = center
        active = w > 0
        if not active.any():
            continue
        weight = w[active]
        # A unit average weight gives the fixed ridge penalty the same meaning across fits.
        # For a panel, the effective sample size for visit-level features is the visit count.
        weight = weight * np.count_nonzero(w.sum(axis=1)) / weight.sum()
        x = x_center[active]
        scales = np.maximum(np.sqrt(np.average(x*x, weights=weight, axis=0)), 1e-8)
        y = y_center[active]
        for key, features in MODELS.items():
            if features:
                matrix = x[:, features] / scales[features]
                gram = matrix.T @ (matrix * weight[:, None])
                coefficients = np.linalg.solve(gram + RIDGE*np.eye(len(features)),
                                               matrix.T @ (y*weight)) / scales[features]
                correction = x_center[epoch][:, features] @ coefficients
                attributed = (design[epoch][:, features] - global_reference[features]) @ coefficients
                if requested_star is not None:
                    transfer[key][epoch] = (requested_star[epoch, features] - global_reference[features]) @ coefficients
            else:
                correction = attributed = np.zeros(design.shape[1])
                transfer[key][epoch] = 0
            predictions[key][epoch, observed] = (train_mean+correction)[observed]
            terms[key][epoch, observed] = attributed[observed]
    return predictions, terms, transfer


def prediction_scores(response, predictions, block, error=None):
    out = {}
    for key, prediction in predictions.items():
        out[key] = {}
        for b in (1, 2):
            delta = response[block == b] - prediction[block == b]
            if error is not None:
                delta = delta / error[block == b]
            visits = np.isfinite(delta).any(axis=1)
            mse = np.nanmean(delta[visits]**2, axis=1)
            out[key][str(b)] = {'visits': int(visits.sum()), 'mse': float(mse.mean())}
    for b in ('1','2'):
        base = out['constant'][b]['mse']
        for item in out.values():
            item[b]['mse_change_pct'] = 100*(item[b]['mse']/base-1)
    return out


def phase_adequacy(values, phase, error, predicted):
    """Check whether a phase-only signal plus the archived errors leaves this much scatter."""
    n = len(values)
    smoother = np.zeros((n, n))
    for i in range(n):
        train = np.arange(n) != i
        weight = 1/error[train]**2
        weight *= (n-1)/weight.sum()
        center = np.average(phase[train], axis=0, weights=weight)
        x = phase[train] - center
        scale = np.maximum(np.sqrt(np.average(x*x, axis=0, weights=weight)), 1e-8)
        x /= scale
        gram = x.T @ (x*weight[:, None])
        smoother[i, train] = (weight/weight.sum() +
            ((phase[i]-center)/scale) @ np.linalg.solve(gram+RIDGE*np.eye(x.shape[1]), x.T*weight))
    np.testing.assert_allclose(smoother @ values, predicted)
    residual = (np.eye(n)-smoother) / error[:, None]
    design = np.column_stack((np.ones(n), phase))
    mean = design @ np.linalg.lstsq(design/error[:, None], values/error, rcond=None)[0]
    rng = np.random.default_rng(1272)
    trials = mean[:, None] + error[:, None]*rng.standard_normal((n, 4096))
    observed = np.mean((residual @ values)**2)
    simulated = np.mean((residual @ trials)**2, axis=0)
    return {'observed_standardized_mse': float(observed), 'simulated_median_mse':float(np.median(simulated)),
            'simulated_95th_mse': float(np.quantile(simulated, 0.95)),
            'conditional_tail_probability': float((1+np.sum(simulated >= observed))/(1+len(simulated)))}


def residual_test(fields, design, blocks, exclude, record):
    chi = fields['reduced_chi2']
    clean = ((fields['dq_core'] == 0) & (fields['fit_flags'] == 0) & np.isfinite(chi)
             & (chi > 0))
    keep = ~exclude & np.logical_and.reduce([(clean[blocks == b].sum(axis=0) >= 7) for b in (1, 2)])
    mask = clean[:, keep]
    response = np.log(np.where(mask, chi[:, keep], np.nan))
    fits, terms, _ = loo_panel(response, design[:, keep], mask, blocks)
    scores = prediction_scores(response, fits, blocks)
    # The matched panel uses the visit-average of log chi-squared, then averages visits.
    # This prevents high-coverage visits from driving apparent block differences.
    raw = np.nanmean(response, axis=1)
    gaps = {}
    for key, effect in terms.items():
        modeled = np.nanmean(response - effect, axis=1)
        before = raw[blocks == 1].mean()-raw[blocks == 2].mean()
        after = modeled[blocks == 1].mean()-modeled[blocks == 2].mean()
        gaps[key] = {'raw_ratio': float(np.exp(before)), 'adjusted_ratio': float(np.exp(after)),
                     'log_gap_explained_pct': float(100*(1-after/before))}
    subsets = {str(b): {'measurements':int(mask[blocks == b].sum()),
                        'median_chi2':float(np.nanmedian(np.exp(response[blocks == b])))}
               for b in (1, 2)}
    record('heldout_residual_test', 'succeeded', stars=int(keep.sum()), scores=scores, gaps=gaps)
    return {'stars': int(keep.sum()), 'blocks': subsets, 'predictive_scores': scores, 'block_gaps': gaps}, raw


def candidate_test(fields, report, design, blocks, exclude, ref_index, record):
    usable = fields['usable'].astype(bool)
    flux = fields['scaled_flux']
    measured = fields['flux']
    chi = fields['reduced_chi2']
    fs = np.array([report['block_scatter_floors'][str(b)] for b in blocks])[:, None]
    uncertainty = np.hypot(fields['flux_err'] * flux / measured * np.sqrt(np.maximum(chi, 1)), fs*flux)
    typical = np.nanmedian(np.where(usable[:, TARGET], flux[:, TARGET], np.nan))
    avg = np.ma.median(np.ma.array(flux, mask=~usable), axis=0).filled(np.nan)
    positions = np.column_stack((fields['detector_x'][ref_index], fields['detector_y'][ref_index]))
    nearest = cKDTree(positions).query(positions, k=2)[0][:, 1]
    comparable = ((nearest <= 9) & (avg >= typical/3) & (avg <= typical*3) & ~exclude
                  & np.logical_and.reduce([(usable[blocks == b].sum(axis=0) >= 7) for b in (1, 2)]))
    if comparable.sum() < 15:
        raise ValueError('Too few comparison blends to estimate flux systematics')
    normed = flux / avg
    _, _, transferred = loo_panel(normed[:, comparable], design[:, comparable], usable[:, comparable],
                                   blocks, requested_star=design[:, TARGET])
    valid = usable[:, TARGET] & np.isfinite(uncertainty[:, TARGET])
    response = np.where(valid, flux[:, TARGET], np.nan)[:, None]
    error = uncertainty[:, TARGET, None]
    own, _, _ = loo_panel(response, design[:, TARGET:TARGET+1], valid[:, None], blocks, error=error, shared=False)
    candidate_scores = prediction_scores(response, own, blocks, error=error)
    phase_check = {}
    for b in (1, 2):
        use = valid & (blocks == b)
        phase_check[str(b)] = phase_adequacy(response[use, 0], design[use, TARGET, :4],
                                            error[use, 0], own['phase'][use, 0])
    corrected = {}
    summaries = {}
    for key, effect in transferred.items():
        y = flux[:, TARGET] - effect*typical
        corrected[key] = y
        delta = []
        block_scores = {}
        for b in (1,2):
            use = (blocks == b) & valid
            err = error[use, 0]
            center = np.average(y[use], weights=1/err**2)
            z = (y[use]-center)/err
            delta.extend(z.tolist())
            block_scores[str(b)] = {'usable': int(use.sum()), 'chi2': float(z @ z),
                                    'excursions_ge_3': int((np.abs(z) >= 3).sum())}
        z = np.asarray(delta)
        summaries[key] = {'p_value_conditional': float(chi2.sf(z@z, len(z)-2)),
                          'excursions_ge_3': int((np.abs(z) >= 3).sum()),
                          'chi2':float(z@z), 'blocks': block_scores}
    record('source_1272', 'succeeded', comparison_blends=int(comparable.sum()),
           flux_after_transfer=summaries, self_prediction=candidate_scores, phase_adequacy=phase_check)
    return {'comparison_blends': int(comparable.sum()), 'flux_after_transfer': summaries,
            'self_prediction': candidate_scores, 'phase_adequacy': phase_check,
            'usable': int(valid.sum())}, corrected, own, valid


def run(args, record):
    visits = json.loads((args.data/'lmc-sample/manifest.json').read_text())
    if len(visits) != 33:
        raise ValueError('Expected the same 33 exposures')
    fields, report = load_photometry(args.pooled, visits)
    blocks = np.array([row['block'] for row in visits])
    ref_index = next(i for i,row in enumerate(visits) if row['visit'] == '0101802001001002195')
    compare = json.loads((args.pooled.parent/'comparison.json').read_text())
    exclude = np.zeros(report['sources'], dtype=bool)
    exclude[np.array(compare['training_source_ids'])-1] = True
    exclude[[TARGET, NEIGHBOR]] = True
    production, original = load_photometry(args.production, visits)
    pointing, rows = visit_features(args.data, visits, original['epoch_diagnostics'], record)
    diagnostics = {}
    for name, archive in (('matched_pooled', args.pooled), ('production_pooled', args.production)):
        values, meta = (fields, report) if archive == args.pooled else (production, original)
        design = make_design(values, pointing)
        residuals, med = residual_test(values, design, blocks, exclude,
                                      lambda label, status, **details: record(label, status, archive=name, **details))
        ranked, corrected, own, valid = candidate_test(values, meta, design, blocks, exclude, ref_index,
                                      lambda label, status, **details: record(label, status, archive=name, **details))
        diagnostics[name] = {'residuals': residuals, 'source_1272': ranked}
        for i, row in enumerate(rows):
            row[name+'_mean_log_chi2'] = float(med[i])
        target_rows = []
        for i, row in enumerate(rows):
            target_rows.append({'visit':row['visit'], 'block':row['block'], 'usable':bool(valid[i]),
                'phase_x':float(values['detector_x'][i,TARGET]%1), 'phase_y':float(values['detector_y'][i,TARGET]%1),
                'flux':float(values['scaled_flux'][i,TARGET]),
                **{key+'_corrected_flux':float(series[i]) for key,series in corrected.items()},
                **{key+'_heldout_flux_prediction':float(series[i,0]) for key,series in own.items()}})
        csv_output(args.output/(name+'_source_1272.csv'), target_rows)
    csv_output(args.output/'visit_pointing.csv', rows)
    summary = {str(b): {'median_jitter_major': float(np.median(pointing[blocks == b,-2])),
                         'median_jitter_minor': float(np.median(pointing[blocks == b,-1])),
                         'median_dither_radius_px':float(np.median(pointing[blocks == b,2])),
                         'guide_ids':sorted({row['guide_id'] for row in rows if row['block']==b}),
                         'guide_quality':sorted({row['guide_quality'] for row in rows if row['block']==b})}
               for b in (1,2)}
    write_json(args.output/'pointing_diagnostics.json', {'visits':len(visits), 'telemetry':summary, 'archives':diagnostics})
    record('write_diagnostics', 'succeeded', visits=len(visits), archives=list(diagnostics))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--pooled', type=Path, default=Path('/comparison/pooled'))
    parser.add_argument('--production', type=Path, default=Path('/production'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'lmc_33_pointing_diagnostics') as record:
        with resource_log(args.output/'resources.csv', working_set_guard=True) as metrics:
            run(args, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
