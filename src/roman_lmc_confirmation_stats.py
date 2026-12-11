"""Independent-block variability tests on Roman aperture light curves."""
from dataclasses import dataclass

import numpy as np
from scipy.stats import f as fisher_f


@dataclass
class PeriodScan:
    indices: np.ndarray
    frequencies: np.ndarray
    basis: np.ndarray
    residual_dof: int
    signal_dof: int
    error: np.ndarray

    def evaluate(self, flux):
        values = np.atleast_2d(flux)[..., self.indices] / self.error
        base = self.basis[:, :, :self.signal_dof // 2]
        null = np.sum(values**2, axis=1)[:, None] - np.sum((values @ base[0])**2, axis=1)[:, None]
        explained = np.sum(np.einsum('tn,fnk->tfk', values, self.basis[:, :, self.signal_dof // 2:])**2, axis=-1)
        residual = np.maximum(null - explained, 1e-15)
        statistic = (explained / self.signal_dof) / (residual / self.residual_dof)
        best = np.argmax(statistic, axis=1)
        p = fisher_f.sf(statistic[np.arange(len(best)), best], self.signal_dof, self.residual_dof)
        return best, np.minimum(1., p * len(self.frequencies))


def good_flux(flux, error):
    return np.isfinite(flux) & np.isfinite(error) & (error > 0)


def scatter(flux, error, blocks):
    """Formal-error-scaled scatter after fitting a separate mean in each block."""
    chi2, dof, excess, count = 0., 0, 0., 0
    for block in np.unique(blocks):
        good = (blocks == block) & good_flux(flux, error)
        if good.sum() < 5:
            continue
        values, noise = flux[good], error[good]
        center = np.average(values, weights=noise**-2)
        chi2 += np.sum(((values-center)/noise)**2)
        dof += len(values)-1
        excess += (len(values)-1)*np.var(values, ddof=1) - np.sum(noise**2)*(1-1/len(values))
        count += len(values)
    return float(chi2), dof, float(excess/max(1, dof)), count


def excess_test(flux, error, blocks, controls, control_errors):
    chi2, dof, excess, count = scatter(flux, error, blocks)
    usable = good_flux(flux, error)
    comparisons = [scatter(f[usable], e[usable], blocks[usable]) for f, e in zip(controls, control_errors, strict=True)]
    comparisons = [(c, d) for c, d, _, n in comparisons if d and n >= max(8, .7*count)]
    report = dict(visits=count, degrees_of_freedom=dof, comparison_stars=len(comparisons),
                  fractional_excess_variance=excess if dof else None)
    if count < 10 or len(comparisons) < 5:
        return report
    control_chi, control_dof = map(sum, zip(*comparisons, strict=True))
    scale = max(1., control_chi / control_dof)
    ratio = (chi2/dof)/scale
    report.update(target_reduced_chi2=chi2/dof, comparison_reduced_chi2=scale,
                  test_ratio=ratio, p_value=float(fisher_f.sf(ratio, dof, control_dof)),
                  comparison_curves_above_target=sum(c/d>=chi2/dof for c,d in comparisons))
    return report


def period_scan(time, error, blocks, usable, period, discovery_hours):
    if not period or not discovery_hours or period <= 0 or discovery_hours <= 0:
        return None
    center = 1/period
    half_width = 1/(2*discovery_hours)
    lower, upper = max(center-half_width, 1e-6), center+half_width
    eligible = []
    for block in np.unique(blocks):
        indices = np.flatnonzero((blocks == block) & usable)
        if len(indices) >= 8:
            eligible.append(indices)
    if not eligible:
        return None
    # Sample the fixed Rayleigh lobe finely enough for the longest held-out block.
    samples = max(9, int(np.ceil((upper-lower) * max(np.ptp(time[g]) for g in eligible) * 8))+1)
    frequencies = np.unique(np.r_[np.linspace(lower, upper, samples), center])
    indices = np.concatenate(eligible)
    t, e = time[indices], error[indices]
    b = blocks[indices]
    unique = np.unique(b)
    base = (b[:, None] == unique).astype(float)
    relative_t = t - np.array([t[b == block][0] for block in b])
    retained, bases = [], []
    for freq in frequencies:
        cycles = relative_t*freq
        # A long gap by itself supplies no phase coverage.
        if not any(np.ptp(cycles[b==block]) >= 2 and
                   len(np.unique(np.floor(cycles[b==block] % 1 * 8))) >= 6 for block in unique):
            continue
        phase = 2*np.pi*cycles
        design = np.column_stack((base, base*np.sin(phase)[:, None], base*np.cos(phase)[:, None])) / e[:, None]
        if np.linalg.cond(design) >= 100:
            continue
        retained.append(freq)
        bases.append(np.linalg.qr(design, mode='reduced')[0])
    if not retained:
        return None
    return PeriodScan(indices, np.array(retained), np.array(bases), len(t)-3*len(unique), 2*len(unique), e)


def periodic_test(scan, flux, time, blocks, alpha, noise_scale, source, discovery_period):
    if scan is None:
        return {}
    peak, p = scan.evaluate(flux)
    f = scan.frequencies[peak[0]]
    rng = np.random.default_rng(1018+source)
    repetitions = 128
    ii = scan.indices
    phases = rng.uniform(0, 2*np.pi, (repetitions, len(np.unique(blocks[ii]))))
    _, group = np.unique(blocks[ii], return_inverse=True)
    clock = time[ii] - time[ii].min()
    test_frequency = scan.frequencies[np.argmin(abs(scan.frequencies-1/discovery_period))]
    waveform = np.sin(2*np.pi*test_frequency*clock + phases[:, group])
    noise = rng.normal(size=waveform.shape)*scan.error*np.sqrt(noise_scale)
    rates = {}
    for amplitude in (.01, .02):
        trials = np.zeros((repetitions, len(flux)))
        trials[:, ii] = amplitude*waveform + noise
        rates[str(amplitude)] = int(np.count_nonzero(scan.evaluate(trials)[1] < alpha))
    return dict(best_period_hours=float(1/f), lobe_p_value=float(p[0]), grid_points=len(scan.frequencies),
                tested_period_bounds_hours=[float(1/scan.frequencies[-1]), float(1/scan.frequencies[0])],
                visits=len(ii), blocks=np.unique(blocks[ii]).tolist(),
                gaussian_sensitivity=dict(trials=repetitions,recovered=rates,noise_scale=noise_scale,
                                          injected_period_hours=float(1/test_frequency)))
