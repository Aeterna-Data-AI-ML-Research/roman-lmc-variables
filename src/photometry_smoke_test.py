"""Run an offline, three-frame injection recovery check on the STScI control."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from astropy.nddata import NDData
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from photutils.detection import DAOStarFinder
from photutils.psf import EPSFBuilder, ImagePSF, PSFPhotometry, extract_stars
from roman_datamodels import datamodels
from scipy.ndimage import binary_dilation, gaussian_filter
from scipy.spatial import cKDTree

from progress import progress_run
from roman_pilot import SIMULATION


SIZE = 512
CUTOUT_ORIGIN = (3200, 128)
JITTER = ((0.0, 0.0), (0.17, -0.14), (-0.23, 0.12))
SEED = 1018
ELECTRONS_PER_RATE = 200.0
READ_NOISE_ELECTRONS = 5.0


def detect(image, mask, threshold):
    return DAOStarFinder(threshold=threshold, fwhm=2.0, min_separation=3)(image, mask=mask)


def fit(image, error, mask, psf, positions, *, forced=False, local_bkg_estimator=None):
    model = psf.copy()
    model.x_0.fixed = model.y_0.fixed = forced
    photometry = PSFPhotometry(model, fit_shape=11, aperture_radius=4, progress_bar=False,
                               local_bkg_estimator=local_bkg_estimator)
    initial = Table({'x_init': positions[:, 0], 'y_init': positions[:, 1]})
    return photometry(image, error=error, mask=mask, init_params=initial)


def read_patch(path):
    with datamodels.open(path) as model:
        if not isinstance(model, datamodels.ImageModel):
            raise ValueError('Expected the STScI simulated Roman Level 2 ImageModel')
        x0, y0 = CUTOUT_ORIGIN
        region = np.s_[y0:y0 + SIZE, x0:x0 + SIZE]
        data = np.array(model.data[region], dtype=float)
        error = np.array(model.err[region], dtype=float)
        valid = (np.asarray(model.dq[region]) == 0) & np.isfinite(data)
        valid &= np.isfinite(error) & (error > 0)
    _, sky, scatter = sigma_clipped_stats(data, mask=~valid)
    return np.where(valid, data - sky, 0), error, ~valid, float(sky), float(scatter), (x0, y0)


def build_psf(image, mask, catalog, positions, *, isolated=None):
    if isolated is None:
        distance = cKDTree(positions).query(positions, k=2)[0][:, 1]
        pixels = np.round(positions).astype(int)
        clean = ~binary_dilation(mask, structure=np.ones((19, 19)), border_value=1)
        isolated = np.flatnonzero((distance > 12) & clean[pixels[:, 1], pixels[:, 0]])
    bright = isolated[np.argsort(np.asarray(catalog['flux'])[isolated])[::-1]][:40]
    if len(bright) < 8:
        raise RuntimeError(f'Only {len(bright)} isolated, clean stars available for the ePSF')
    stars = extract_stars(NDData(image, mask=mask), Table({'x': positions[bright, 0],
                                                         'y': positions[bright, 1]}), size=17)
    psf, _ = EPSFBuilder(oversampling=4, maxiters=7, progress_bar=False)(stars)
    return psf, len(stars)


def photon_psf(psf):
    # Suppress noise-driven negative wings before using the fitted PSF as a photon model.
    profile = gaussian_filter(np.maximum(psf.data, 0), sigma=0.85)
    profile *= np.prod(psf.oversampling) / profile.sum()
    return ImagePSF(profile, oversampling=psf.oversampling, origin=psf.origin)


def flux_sequences():
    """Three samples of six sinusoids plus two flares and two eclipses."""
    time = np.arange(3)
    curves = [900 + (150 + 20 * index) * np.sin(2 * np.pi * time / (3.3 + 0.2 * index)
                                              + 0.3 * index) for index in range(6)]
    curves += [np.array([900, middle, 900]) for middle in (1250, 1400, 600, 520)]
    return np.array(curves)


def injection_positions(mask, scene_positions, rng):
    clean = ~binary_dilation(mask, structure=np.ones((21, 21)), border_value=1)
    tree = cKDTree(scene_positions)
    chosen = []
    for xy in rng.uniform(28, SIZE - 28, size=(5000, 2)):
        x, y = np.round(xy).astype(int)
        if clean[y, x] and tree.query(xy)[0] > 10 and all(
            np.linalg.norm(xy - other) > 18 for other in chosen
        ):
            chosen.append(xy)
            if len(chosen) == 10:
                return np.array(chosen)
    raise RuntimeError('Could not find ten separated, unflagged injection positions')


def render(psf, positions, fluxes, sky):
    image = np.full((SIZE, SIZE), sky, dtype=float)
    # Evaluate the oversampled profile at native pixel centers in each frame.
    for (x, y), flux in zip(positions, fluxes, strict=True):
        left, right = max(0, int(x) - 10), min(SIZE, int(x) + 11)
        bottom, top = max(0, int(y) - 10), min(SIZE, int(y) + 11)
        yy, xx = np.mgrid[bottom:top, left:right]
        model = psf.evaluate(xx, yy, flux, x, y)
        image[bottom:top, left:right] += model
    return image


def simulate(psf, scene_positions, scene_flux, injected_xy, truth, sky, mask, rng, record):
    input_xy = np.vstack((scene_positions, injected_xy))
    flux, errors, chi2, detected = [], [], [], []
    for frame, offset in enumerate(JITTER):
        record('injection_frame', 'started', frame=frame, jitter_xy=offset)
        xy = input_xy + offset
        expected = render(psf, xy, np.concatenate((scene_flux, truth[:, frame])), sky)
        electrons = np.maximum(expected * ELECTRONS_PER_RATE, 0)
        noisy = (rng.poisson(electrons) + rng.normal(0, READ_NOISE_ELECTRONS, electrons.shape))
        image = noisy / ELECTRONS_PER_RATE - sky
        uncertainty = np.sqrt(electrons + READ_NOISE_ELECTRONS**2) / ELECTRONS_PER_RATE

        catalog = detect(image, mask, 5 * np.median(uncertainty[~mask]))
        found_xy = np.column_stack((catalog['x_centroid'], catalog['y_centroid']))
        positions = xy[-len(injected_xy):]
        detected.append(cKDTree(found_xy).query(positions)[0] < 1.0)
        result = fit(image, uncertainty, mask, psf, positions, forced=True)
        flux.append(np.asarray(result['flux_fit']))
        errors.append(np.asarray(result['flux_err']))
        chi2.append(np.asarray(result['reduced_chi2']))
        record('injection_frame', 'succeeded', frame=frame, detected=int(detected[-1].sum()))
    return np.transpose(flux), np.transpose(errors), np.transpose(chi2), np.transpose(detected)


def run(path, record):
    record('detect_sources', 'started', file=path.name)
    image, error, mask, sky, scatter, origin = read_patch(path)
    catalog = detect(image, mask, 5 * scatter)
    if catalog is None or len(catalog) < 8:
        raise RuntimeError('Too few detected sources to build the empirical PSF')
    record('detect_sources', 'succeeded', sources=len(catalog))
    record('fit_reference_psf', 'started')
    positions = np.column_stack((catalog['x_centroid'], catalog['y_centroid']))
    psf, star_count = build_psf(image, mask, catalog, positions)
    measured = fit(image, error, mask, psf, positions)
    good = ((np.asarray(measured['flags']) == 0) & (np.asarray(measured['flux_fit']) > 0)
            & np.isfinite(measured['flux_err']) & np.isfinite(measured['reduced_chi2']))
    scene = measured[good]
    if not len(scene):
        raise RuntimeError('No usable PSF fits for the simulated scene')
    record('fit_reference_psf', 'succeeded', epsf_stars=star_count, usable_fits=len(scene))
    scene_xy = np.column_stack((scene['x_fit'], scene['y_fit']))
    rng = np.random.default_rng(SEED)
    injected_xy = injection_positions(mask, scene_xy, rng)
    truth = flux_sequences()
    flux, errors, chi2, detected = simulate(photon_psf(psf), scene_xy, scene['flux_fit'], injected_xy,
                                           truth, max(sky, 0.01), mask, rng, record)
    true_delta = truth[:, 1:] - truth[:, :1]
    measured_delta = flux[:, 1:] - flux[:, :1]
    delta_error = np.hypot(errors[:, 1:], errors[:, :1])
    residual = measured_delta - true_delta
    scale = np.max(np.abs(true_delta), axis=1)
    peak = np.argmax(np.abs(true_delta), axis=1)
    rows = np.arange(len(truth))
    recovered = ((np.sum(detected, axis=1) >= 2) & (np.max(np.abs(residual), axis=1) <= 0.15 * scale)
                 & (np.abs(measured_delta[rows, peak]) >= 5 * delta_error[rows, peak])
                 & np.all(np.isfinite(delta_error) & (delta_error > 0), axis=1))
    injections = []
    for i, (xy, kind) in enumerate(zip(injected_xy, ['sinusoid'] * 6 + ['flare'] * 2
                                        + ['eclipse'] * 2, strict=True)):
        injections.append({'kind': kind, 'cutout_xy': xy.tolist(), 'truth_flux': truth[i].tolist(),
                           'fit_flux': flux[i].tolist(), 'fit_flux_error': errors[i].tolist(),
                           'reduced_chi2': chi2[i].tolist(), 'detected': detected[i].tolist(),
                           'injected_delta_flux': true_delta[i].tolist(),
                           'recovered_delta_flux': measured_delta[i].tolist(),
                           'delta_flux_error': delta_error[i].tolist(),
                           'recovered': bool(recovered[i])})
    return {'input': path.name, 'simulated': True, 'seed': SEED, 'cutout_origin_xy': origin,
            'cutout_shape': list(image.shape), 'unflagged_pixels': int(np.count_nonzero(~mask)),
            'detected_sources': len(catalog), 'usable_psf_fits': len(scene), 'epsf_stars': star_count,
            'cutout_median_reduced_chi2': float(np.median(scene['reduced_chi2'])),
            'cutout_median_qfit': float(np.median(scene['qfit'])),
            'injection_median_reduced_chi2': float(np.nanmedian(chi2)),
            'delta_flux_rmse': float(np.sqrt(np.mean(residual**2))),
            'recovered_count': int(np.count_nonzero(recovered)), 'injection_count': len(injections),
            'passed': bool(np.all(recovered)), 'jitter_xy': JITTER,
            'recovery_criteria': {'minimum_detected_frames': 2, 'maximum_delta_error_fraction': 0.15,
                                  'minimum_peak_delta_snr': 5},
            'electrons_per_rate_unit': ELECTRONS_PER_RATE, 'read_noise_electrons': READ_NOISE_ELECTRONS,
            'injections': injections}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path('/data'))
    directory = parser.parse_args().data_dir / 'simulation'
    output = directory / 'photometry_smoke_report.json'
    with progress_run(directory / 'progress.sqlite3', 'photometry_smoke') as record:
        report = run(directory / SIMULATION.rsplit('/', 1)[-1], record)
        record('write_report', 'started', file=output.name)
        with TemporaryDirectory(dir=directory, prefix='.photometry-') as temporary:
            staged = Path(temporary) / output.name
            # Record failed fits as JSON nulls while preserving the nonzero exit status.
            report = json.loads(json.dumps(report), parse_constant=lambda _: None)
            staged.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
            staged.replace(output)
        record('write_report', 'succeeded', file=output.name)
        record('evaluate_recovery', 'succeeded' if report['passed'] else 'failed',
               recovered=report['recovered_count'], total=report['injection_count'])
    print(f'{report["recovered_count"]}/{report["injection_count"]} recovered. Report: {output}')
    return int(not report['passed'])


if __name__ == '__main__':
    raise SystemExit(main())
