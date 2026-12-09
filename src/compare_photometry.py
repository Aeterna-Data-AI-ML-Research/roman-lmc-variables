"""Compare the original and joint PSF measurements on the same Roman sources."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.stats import mad_std
from scipy.spatial import cKDTree

from progress import progress_run


def read_run(directory):
    report = json.loads((directory / 'run.json').read_text())
    with (directory / 'epoch_photometry.csv').open(newline='') as stream:
        rows = sorted(csv.DictReader(stream), key=lambda row: (int(row['source_id']), row['visit']))
    count = report['detected_sources']
    keys = [(row['source_id'], row['visit']) for row in rows]
    if len(rows) != count * 3 or len(set(keys)) != len(rows):
        raise ValueError('Expected three unique measurements per reported source')
    fields = {key: np.array([float(row[key]) for row in rows]).reshape(count, 3)
              for key in ('flux', 'flux_error', 'reduced_chi2', 'fit_flags', 'dq_core',
                          'detector_x', 'detector_y')}
    if rows and 'valid_fit_pixels' in rows[0]:
        fields['valid_fit_pixels'] = np.array([int(row['valid_fit_pixels']) for row in rows]).reshape(count, 3)
    return report, keys, fields


def quality_counts(fields, isolation):
    flux, error = fields['flux'], fields['flux_error']
    positive = np.all(np.isfinite(flux) & np.isfinite(error) & (flux > 0) & (error > 0), axis=1)
    no_flags = np.all(fields['fit_flags'] == 0, axis=1)
    dq = np.all(fields['dq_core'] == 0, axis=1)
    chi2 = np.all(np.isfinite(fields['reduced_chi2']) & (fields['reduced_chi2'] < 5), axis=1)
    accepted = positive & no_flags & dq & chi2
    return {key: int(mask.sum()) for key, mask in (
        ('positive_finite_flux_and_error', positive), ('and_no_fit_flags', positive & no_flags),
        ('and_no_dq_core_flags', positive & no_flags & dq), ('and_chi2_below_5', accepted),
        ('and_isolated_above_9px', accepted & isolation),
    )}


def matched_scatter(fields, mask):
    flux = fields['flux'][mask]
    ratios = flux / flux[:, 1:2]
    return float(np.max(mad_std(ratios / np.median(ratios, axis=0), axis=0)))


def compare(baseline, improved):
    old, before_keys, before = read_run(baseline)
    new, after_keys, after = read_run(improved)
    if (old['input_sha256'] != new['input_sha256'] or old['patch_origin_xy'] != new['patch_origin_xy']
            or before_keys != after_keys):
        raise ValueError('Inputs, patch, or comparison source keys differ')
    for field in ('detector_x', 'detector_y'):
        np.testing.assert_allclose(before[field], after[field], rtol=0, atol=1e-6)
    coordinates = np.column_stack((before['detector_x'][:, 1], before['detector_y'][:, 1]))
    nearest = cKDTree(coordinates).query(coordinates, k=2)[0][:, 1]
    isolated = nearest > 9
    old_chi2, new_chi2 = before['reduced_chi2'], after['reduced_chi2']
    pairs = np.isfinite(old_chi2) & np.isfinite(new_chi2)
    residuals = {}
    for label, separation in (('all', nearest >= 0), ('within_5px', nearest <= 5), ('above_9px', isolated)):
        selected = pairs & separation[:, None]
        residuals[label] = {'paired_source_epochs': int(selected.sum()),
                            'before_median': float(np.median(old_chi2[selected])),
                            'after_median': float(np.median(new_chi2[selected]))}

    controls = isolated.copy()
    for fields in (before, after):
        controls &= np.all(np.isfinite(fields['flux']) & (fields['flux'] > 10 * fields['flux_error'])
                           & np.isfinite(fields['flux_error']) & (fields['flux_error'] > 0)
                           & (fields['dq_core'] == 0), axis=1)
    kept_without_mask_policy_change = np.all((after['valid_fit_pixels'] == 121)
                                            & (new_chi2 < 5) & (after['dq_core'] == 0)
                                            & (after['fit_flags'] == 0), axis=1)
    if np.count_nonzero(controls) < 10:
        raise ValueError('Insufficient matched high-SNR comparison sources')
    return {'source_count': len(coordinates), 'psf_mode': new.get('psf_mode', 'per-visit'),
            'neighbor_mode': new.get('neighbor_mode', 'per-visit'),
            'before_quality_counts': quality_counts(before, isolated),
            'after_quality_counts': quality_counts(after, isolated), 'matched_residuals': residuals,
            'before_partial_window_sources': int(np.any(before['fit_flags'].astype(int) & 1, axis=1).sum()),
            'after_clean_with_all_121_pixels': int(kept_without_mask_policy_change.sum()),
            'after_isolated_clean_with_all_121_pixels': int((kept_without_mask_policy_change & isolated).sum()),
            'matched_comparison_count': int(controls.sum()),
            'before_matched_repeatability': matched_scatter(before, controls),
            'after_matched_repeatability': matched_scatter(after, controls),
            'before_candidates': old['candidate_count'], 'after_candidates': new['candidate_count'],
            'resources': new['resources']}


def write_comparison(output, result):
    old, new = result['before_quality_counts'], result['after_quality_counts']
    rows = '\n'.join(f'| {gate.replace("_", " ")} | {old[gate]} | {new[gate]} |' for gate in old)
    residuals = '\n'.join(f'| {group.replace("_", " ")} | {values["paired_source_epochs"]} | '
                          f'{values["before_median"]:.2f} | {values["after_median"]:.2f} |'
                          for group, values in result['matched_residuals'].items())
    memory = result['resources']['peak_memory_bytes'] / 2**20
    cpu = result['resources']['peak_cpu_cores']
    markdown = f'''# Crowded-field photometry comparison

Both runs use the same three WFI09/F146 exposures, the same 512 × 512 patch at `(512, 512)`, and the same {result['source_count']:,} matched positions. The baseline used individual ePSF fits and a sky annulus. The rerun simultaneously fitted detected stars and a 32-pixel background mesh. It used the ASDF uncertainties as weights and included neighbor and sky covariance in the flux errors. The rerun used a {result['psf_mode']} ePSF and a {result['neighbor_mode']} neighbor catalog.

The first fit quality gate rejected any Photutils flag. The partial-window bit affected {result['before_partial_window_sources']:,} sources across one or more visits. Among the {old['and_no_dq_core_flags']:,} sources that still passed the flux, flag, and core DQ gates, only {old['and_chi2_below_5']} had reduced chi-squared below five at every visit. This was the main final bottleneck. Independent fits also left neighbor flux in their fit residuals, as the matched residual comparison shows. Astrometric and PSF modeling errors may contribute to the remaining residuals.

| Cumulative gate | Baseline | Joint fit |
| --- | ---: | ---: |
{rows}

The joint fit masks flagged wing pixels and requires at least 80 valid pixels in each 11 × 11 window, with an unflagged core still required. Under the original requirement for all 121 pixels, the new fit yields {result['after_clean_with_all_121_pixels']} clean sources, of which {result['after_isolated_clean_with_all_121_pixels']} also pass the original nine-pixel isolation rule. This helps separate improvement from the change in how partly masked fits are handled.

| Matched residual subset | Source-epochs | Median reduced chi-squared before | After |
| --- | ---: | ---: | ---: |
{residuals}

Using the same {result['matched_comparison_count']} isolated high-SNR sources in both methods, the worst-epoch robust flux repeatability changed from {result['before_matched_repeatability']:.2%} to {result['after_matched_repeatability']:.2%}. Candidate counts were {result['before_candidates']} before and {result['after_candidates']} after the unchanged isolation and corrected five-sigma gates. These three visits cover under four minutes and cannot confirm variability.

The joint run sampled a peak of {memory:.0f} MiB RAM and {cpu:.2f} CPU cores under the 2 GiB and 1.5-core Docker limits. See `run.json`, `candidates.csv`, `epoch_photometry.csv`, `resources.csv`, and `progress.sqlite3` for the recorded results.
'''
    with TemporaryDirectory(dir=output, prefix='.comparison-') as temporary:
        files = {'comparison.json': json.dumps(result, indent=2, allow_nan=False) + '\n',
                 'COMPARISON.md': markdown}
        for name, content in files.items():
            path = Path(temporary) / name
            path.write_text(content)
            path.replace(output / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, default=Path('/baseline'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    with progress_run(args.output / 'progress.sqlite3', 'compare_photometry') as record:
        record('matched_comparison', 'started')
        result = compare(args.baseline, args.output)
        write_comparison(args.output, result)
        record('matched_comparison', 'succeeded', **result)


if __name__ == '__main__':
    main()
