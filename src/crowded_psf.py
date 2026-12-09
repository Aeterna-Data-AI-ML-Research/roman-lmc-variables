"""Joint native-pixel PSF and smooth-background fitting for a small Roman patch."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import lsmr, splu
from scipy.spatial import cKDTree


PSF_RADIUS = 8
SKY_SPACING = 32
DAMPING = 1e-5
MIN_FIT_PIXELS = 80  # Out of the 121 pixels used for the local residual diagnostic.


def scene_matrix(shape, xy, psf):
    height, width = shape
    radius = getattr(psf, 'fit_radius', PSF_RADIUS)
    rows, cols, values = [], [], []
    for index, (x, y) in enumerate(xy):
        ix, iy = np.round([x, y]).astype(int)
        native_y, native_x = np.mgrid[max(0, iy - radius):min(height, iy + radius + 1),
                                     max(0, ix - radius):min(width, ix + radius + 1)]
        pixels = (native_y * width + native_x).ravel()
        rows.append(pixels)
        cols.append(np.full(len(pixels), index))
        values.append(np.asarray(psf.evaluate(native_x, native_y, 1, x, y)).ravel())

    # Fit node values on a smooth bilinear background mesh together with star fluxes.
    gy, gx = np.indices(shape).reshape(2, -1) / SKY_SPACING
    ix, iy = gx.astype(int), gy.astype(int)
    fx, fy = gx - ix, gy - iy
    nx = int(ix.max()) + 2
    ny = int(iy.max()) + 2
    for dx, wx in enumerate((1 - fx, fx)):
        for dy, wy in enumerate((1 - fy, fy)):
            rows.append(np.arange(height * width))
            cols.append(len(xy) + nx * (iy + dy) + ix + dx)
            values.append(wx * wy)
    matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                        shape=(height * width, len(xy) + nx * ny)).tocsr()
    matrix.eliminate_zeros()
    return matrix


def flux_uncertainties(design, source_columns):
    """Take the source diagonal of the inverse normal matrix, including neighbors and sky."""
    normal = (design.T @ design).tocsc()
    normal.setdiag(normal.diagonal() + DAMPING**2)
    factor = splu(normal)
    errors = np.empty(len(source_columns))
    for start in range(0, len(source_columns), 32):
        block = source_columns[start:start + 32]
        indexes = np.arange(len(block))
        rhs = np.zeros((design.shape[1], len(block)))
        rhs[block, indexes] = 1
        inverse_diagonal = factor.solve(rhs)[block, indexes]
        errors[start:start + len(block)] = np.sqrt(inverse_diagonal)
    return errors


def fit_crowded_scene(image, error, mask, psf, positions, extra_positions):
    xy = np.vstack((positions, extra_positions))
    matrix = scene_matrix(image.shape, xy, psf)
    good = ~mask.ravel()
    weights = 1 / error.ravel()[good]
    weighted = matrix[good].multiply(weights[:, None]).tocsr()
    norms = np.sqrt(np.asarray(weighted.power(2).sum(axis=0)).ravel())
    active = norms > 0
    scaled = (weighted[:, active] @ diags(1 / norms[active])).tocsr()
    solution = lsmr(scaled, weights * image.ravel()[good], damp=DAMPING,
                    atol=2e-7, btol=2e-7, maxiter=300)
    if solution[1] not in (0, 1, 2, 4, 5):
        raise RuntimeError(f'Joint fit did not converge (LSMR stop {solution[1]})')
    amplitudes = np.zeros(matrix.shape[1])
    amplitudes[active] = solution[0] / norms[active]
    residual = image - (matrix @ amplitudes).reshape(image.shape)

    count = len(positions)
    fitted = active[:count]
    active_indexes = np.cumsum(active) - 1
    flux = amplitudes[:count]
    flux_error = np.full(count, np.nan)
    flux_error[fitted] = (flux_uncertainties(scaled, active_indexes[:count][fitted])
                          / norms[:count][fitted])
    reduced_chi2 = np.full(count, np.nan)
    qfit = np.full(count, np.nan)
    valid_pixels = np.zeros(count, dtype=int)
    for i, (x, y) in enumerate(np.round(positions).astype(int)):
        fit_slice = np.s_[y-5:y+6, x-5:x+6]
        include = ~mask[fit_slice]
        valid_pixels[i] = np.count_nonzero(include)
        if valid_pixels[i] < MIN_FIT_PIXELS or not fitted[i] or flux[i] <= 0:
            continue
        local_residual = residual[fit_slice][include]
        reduced_chi2[i] = np.sum((local_residual / error[fit_slice][include])**2) / (valid_pixels[i] - 1)
        qfit[i] = np.sum(np.abs(local_residual)) / flux[i]
    flags = np.where(np.isfinite(reduced_chi2) & np.isfinite(flux_error) & (flux_error > 0), 0, 1)
    result = {'flux_fit': flux, 'flux_err': flux_error, 'reduced_chi2': reduced_chi2,
              'qfit': qfit, 'flags': flags, 'valid_fit_pixels': valid_pixels}
    diagnostics = {'fitted_sources': int(active[:len(xy)].sum()), 'nuisance_sources': len(extra_positions),
                   'solver_iterations': int(solution[2]), 'solver_stop': int(solution[1])}
    return result, diagnostics


def additional_detections(positions, detections):
    # Per-visit detections absent from the fixed comparison catalog still act as neighbors.
    distance = cKDTree(positions).query(detections)[0]
    return detections[distance > 1.7]
