"""Validate shallow transit recovery on held-out TESS light curves."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from io import BytesIO
from itertools import islice
import json
import os
from pathlib import Path
import re
import signal
from tempfile import NamedTemporaryFile
import time
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
import numpy as np
from scipy.ndimage import median_filter
from scipy.stats import beta

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from tess_transit_control import TIC_ID
from validate_source import csv_output


SECTORS = (2, 4, 7, 8)
TEST_PER_SECTOR = 75
PILOT_PER_SECTOR = 5
SEED = 1018
DEPTH = 0.01
PERIOD = (0.8, 5.0)
DURATIONS = np.array([1.5, 2, 2.5, 3.0]) / 24
BIN = 10 / 1440
MIN_EVENTS = 3
INDEX = 'https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh'
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?'
PRODUCT = re.compile(r'tess\d{13}-s(\d{4})-(\d{16})-\d{4}-s_lc\.fits')
LIMITS = {'min_snr': 12., 'min_depth': .003, 'max_depth': .022, 'min_events': MIN_EVENTS,
          'min_event_snr': 3., 'min_points_per_event': 3, 'max_odd_even_snr': 4.}
GROUPS = {'magnitude': (8., 10., 12.), 'period_days': (1.5, 3.),
          'coverage_fraction': (.8, .9)}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_curve(source, sector, tic):
    with fits.open(source, memmap=False) as hdus:
        header = hdus[0].header
        if int(header['TICID']) != tic or int(header['SECTOR']) != sector:
            raise ValueError('FITS target or sector disagrees with the manifest')
        table = hdus[1].data
        t, flux, error = (np.array(table[k], dtype=float)
                          for k in ('TIME', 'PDCSAP_FLUX', 'PDCSAP_FLUX_ERR'))
        quality = table['QUALITY']
        mag = float(header['TESSMAG'])
    good = (quality == 0) & np.isfinite(t) & np.isfinite(flux) & (flux > 0)
    good &= np.isfinite(error) & (error > 0)
    order = np.argsort(t[good])
    t, flux, error = (x[good][order] for x in (t, flux, error))
    if len(t) < 9000 or np.ptp(t) < 22 or not np.isfinite(mag):
        raise ValueError('Light curve falls below the frozen sample coverage or metadata cut')
    if np.any(np.diff(t) <= 0):
        raise ValueError('Light curve has repeated timestamps')
    scale = np.median(flux)
    coverage = min(1., len(t) / (np.ptp(t) * 720. + 1))
    return t, flux / scale, error / scale, mag, coverage


def fetch_bytes(url, cap):
    with urlopen(url, timeout=25) as response:
        raw = response.read(cap + 1)
    if len(raw) > cap:
        raise ValueError('Archive response exceeds the configured limit')
    return raw


def get_index(sector, scratch):
    path = scratch / f'sector{sector}-products.sh'
    try:
        raw = path.read_bytes()
    except FileNotFoundError:
        raw = fetch_bytes(INDEX.format(sector), 20_000_000)
        cache_product(path, raw)
    products = {}
    for name in PRODUCT.finditer(raw.decode()):
        product_sector, padded = name.groups()
        tic = int(padded)
        if int(product_sector) == sector and tic != TIC_ID:
            products[tic] = name[0]
    if len(products) < 1000:
        raise ValueError(f'Incomplete official product index for Sector {sector}')
    items = sorted(products.items())
    np.random.default_rng(SEED + sector).shuffle(items)
    return items


def cache_product(path, raw):
    with NamedTemporaryFile(dir=path.parent, prefix='.tess-', suffix='.part', delete=False) as stream:
        stage = Path(stream.name)
        try:
            stream.write(raw)
            stream.flush()
            os.fsync(stream.fileno())
            stage.replace(path)
        finally:
            stage.unlink(missing_ok=True)


def fetch_curve(data, sector, item):
    tic, product = item
    path = data / product
    failure = None
    for attempt in range(3):
        try:
            if path.exists():
                raw = path.read_bytes()
            else:
                padded = str(tic).zfill(16)
                chunks = '/'.join(padded[j:j + 4] for j in range(0, 16, 4))
                cloud = f'https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sector:04d}/{chunks}/{product}'
                url = MAST + urlencode({'uri': f'mast:TESS/product/{product}'})
                try:
                    raw = fetch_bytes(cloud, 8_000_000)
                except OSError:
                    raw = fetch_bytes(url, 8_000_000)
            if not raw.startswith(b'SIMPLE'):
                raise OSError('Archive response is not FITS')
            t, _, _, mag, coverage = read_curve(BytesIO(raw), sector, tic)
            if not path.exists():
                cache_product(path, raw)
            return {'tic': tic, 'product': product, 'sector': sector, 'sha256': digest(raw),
                    'tess_mag': mag, 'coverage_fraction': coverage, 'points': len(t)}
        except ValueError as exc:
            return {'tic': tic, 'sector': sector, 'status': 'ineligible', 'reason': str(exc)}
        except OSError as exc:
            failure = str(exc)
            if attempt < 2:
                time.sleep(attempt + 1)
    return {'tic': tic, 'sector': sector, 'status': 'unavailable', 'reason': failure}


def acquire(data, output, record, *, exclude=()):
    rows, used = [], set(exclude)
    for sector in SECTORS:
        products = get_index(sector, output)
        record('index_sector', 'succeeded', sector=sector, products=len(products))
        items = (item for item in products if item[0] not in used)
        accepted = 0
        with ThreadPoolExecutor(max_workers=6) as pool:
            while accepted < TEST_PER_SECTOR + PILOT_PER_SECTOR:
                batch = list(islice(items, min(12, TEST_PER_SECTOR + PILOT_PER_SECTOR - accepted)))
                if not batch:
                    raise RuntimeError(f'Sector {sector} yielded only {accepted} suitable light curves')
                for row in pool.map(lambda item: fetch_curve(data, sector, item), batch):
                    if 'status' in row:
                        record('check_light_curve', 'succeeded', **{k:v for k,v in row.items() if k != 'status'},
                               disposition=row['status'])
                        continue
                    row['cohort'] = 'benchmark' if accepted < TEST_PER_SECTOR else 'candidate'
                    record('cache_light_curve', 'succeeded', **row)
                    rows.append(row)
                    used.add(row['tic'])
                    accepted += 1
        write_json(output / 'acquisition_progress.json', rows)
    write_json(data / 'manifest.json', rows)
    record('publish_tess_manifest', 'succeeded', stars=len(rows))


def load_manifest(data):
    manifest = json.loads((data / 'manifest.json').read_text())
    if len({r['tic'] for r in manifest}) != len(manifest):
        raise ValueError('The benchmark and candidate targets must be disjoint')
    for sector in SECTORS:
        for cohort, count in (('benchmark', TEST_PER_SECTOR), ('candidate', PILOT_PER_SECTOR)):
            if sum(r['sector'] == sector and r['cohort'] == cohort for r in manifest) != count:
                raise ValueError('Manifest does not match the frozen cohort sizes')
    if len(manifest) != len(SECTORS) * (TEST_PER_SECTOR + PILOT_PER_SECTOR):
        raise ValueError('Manifest has extra targets')
    return manifest


def projected_curve(time, flux, error, *, return_trend=False):
    slot = np.floor(time / BIN).astype(int)
    weights = 1 / error**2
    weight = np.bincount(slot, weights)
    has_data = weight > 0
    valid = np.flatnonzero(has_data)
    t = np.bincount(slot, time * weights)[has_data] / weight[has_data]
    y = np.bincount(slot, flux * weights)[has_data] / weight[has_data]
    sigma = 1 / np.sqrt(weight[has_data])
    interpolated = np.interp(np.arange(len(weight)), valid, y)
    trend = median_filter(interpolated, size=109, mode='nearest')[valid]
    if np.any(trend <= 0):
        raise ValueError('Invalid baseline for median detrending')
    y = y / trend
    sigma = sigma / trend
    differences = np.diff(y)[np.diff(valid) == 1]
    scatter = 1.4826 * np.median(np.abs(differences - np.median(differences))) / np.sqrt(2)
    result = t, y, np.maximum(sigma, max(scatter, 1e-6))
    return (*result, trend) if return_trend else result


def phase_mask(time, period, epoch, duration):
    return np.abs((time - epoch + period / 2) % period - period / 2) < duration / 2


def box_peak(t, y, sigma):
    spacing = DURATIONS[0] / (4 * np.ptp(t))
    period = 1 / np.arange(1 / PERIOD[1], 1 / PERIOD[0] + spacing / 2, spacing)
    bls = BoxLeastSquares(t, y, dy=sigma)
    grid = bls.power(period, DURATIONS, objective='snr', oversample=6)
    k = int(np.nanargmax(grid.depth_snr))
    p, epoch, duration, depth, snr = map(float, (grid.period[k], grid.transit_time[k],
                                                  grid.duration[k], grid.depth[k], grid.depth_snr[k]))
    return p, epoch, duration, depth, snr


def search(time, raw, error):
    t, y, sigma = projected_curve(time, raw, error)
    p, epoch, duration, depth, snr = box_peak(t, y, sigma)
    cycles = np.rint((t - epoch) / p).astype(int)
    in_transit = phase_mask(t, p, epoch, duration)
    local = phase_mask(t, p, epoch, 3 * duration) & ~in_transit
    levels = []
    baseline = []
    for cycle in np.unique(cycles[in_transit]):
        inside = (cycles == cycle) & in_transit
        outside = (cycles == cycle) & local
        if inside.sum() < LIMITS['min_points_per_event'] or outside.sum() < 4:
            continue
        w_in, w_out = 1 / sigma[inside]**2, 1 / sigma[outside]**2
        level = np.average(y[outside], weights=w_out) - np.average(y[inside], weights=w_in)
        event_error = np.sqrt(1 / w_in.sum() + 1 / w_out.sum())
        baseline.append((int(cycle), float(level), float(event_error)))
        if level / event_error >= LIMITS['min_event_snr'] and depth / 3 <= level <= depth * 3:
            levels.append(level)
    parity = [[(d, e) for j, d, e in baseline if j % 2 == value] for value in (0, 1)]
    odd_even = None
    if all(parity):
        fits_by_parity = []
        for group in parity:
            d, e = np.array(group).T
            weight = 1 / e**2
            fits_by_parity.append((np.average(d, weights=weight), 1 / weight.sum()))
        (amplitude1, var1), (amplitude2, var2) = fits_by_parity
        odd_even = float(abs(amplitude1 - amplitude2) / np.sqrt(var1 + var2))
    flag = (snr >= LIMITS['min_snr'] and LIMITS['min_depth'] <= depth <= LIMITS['max_depth']
            and len(levels) >= MIN_EVENTS and odd_even is not None
            and odd_even <= LIMITS['max_odd_even_snr'])
    return {'period_days': p, 'epoch_offset_days': epoch, 'duration_hours': duration * 24,
            'depth': depth, 'snr': snr, 'events': len(levels), 'odd_even_snr': odd_even,
            'alert': bool(flag)}


def inject(time, tic, ordinal):
    rng = np.random.default_rng(np.random.SeedSequence([SEED, tic]))
    edges = (PERIOD[0], *GROUPS['period_days'], PERIOD[1])
    index = ordinal % (len(edges) - 1)
    period = float(rng.uniform(edges[index], edges[index + 1]))
    epoch = float(rng.uniform(0, period))
    duration = float(rng.choice(DURATIONS))
    mask = phase_mask(time, period, epoch, duration)
    cycles = np.rint((time[mask] - epoch) / period).astype(int)
    count = np.unique(cycles, return_counts=True)[1]
    events = int(np.sum(count >= int(0.5 * duration * 720)))
    return period, epoch, duration, mask, events


def checked_curve(data, row):
    raw = (data / row['product']).read_bytes()
    if digest(raw) != row['sha256']:
        raise ValueError(f"Checksum mismatch for TIC {row['tic']}")
    return read_curve(BytesIO(raw), row['sector'], row['tic'])


def tally(rows):
    return {'trials': len(rows), 'evaluable': sum(r['evaluable'] for r in rows),
            'recovered': sum(r['recovered'] for r in rows),
            'unmodified_alerts': sum(r['unmodified_alert'] for r in rows)}


def stratify(rows):
    result = []
    columns = {'magnitude': 'tess_mag', 'period_days': 'injected_period_days',
               'coverage_fraction': 'coverage_fraction'}
    for group, breaks in GROUPS.items():
        labels = (None, *breaks, None)
        for lower, upper in zip(labels[:-1], labels[1:], strict=True):
            subset = [r for r in rows
                      if (lower is None or r[columns[group]] >= lower)
                      and (upper is None or r[columns[group]] < upper)]
            result.append({'group': group, 'lower': lower, 'upper': upper, **tally(subset)})
    return result


def benchmark(data, output, record):
    manifest = load_manifest(data)
    stars = [row for row in manifest if row['cohort'] == 'benchmark']
    rows = []
    record('freeze_tess_search', 'succeeded', seed=SEED, depth=DEPTH, limits=LIMITS,
           period_range=PERIOD, durations_hours=(DURATIONS * 24).tolist(),
           manifest_sha256=digest((data / 'manifest.json').read_bytes()))
    for ordinal, star in enumerate(stars):
        time, rate, error, mag, coverage = checked_curve(data, star)
        t = time - time[0]
        period, epoch, duration, mask, events = inject(t, star['tic'], ordinal)
        null = search(t, rate, error)
        result = search(t, rate * (1 - DEPTH * mask), error)
        fitted = phase_mask(t, result['period_days'], result['epoch_offset_days'],
                            result['duration_hours'] / 24)
        overlap = np.count_nonzero(fitted & mask) / max(1, np.count_nonzero(fitted | mask))
        evaluable = events >= MIN_EVENTS
        period_agrees = abs(result['period_days'] / period - 1) <= .01
        recovered = evaluable and result['alert'] and period_agrees and overlap >= .5
        row = {'tic': star['tic'], 'sector': star['sector'], 'tess_mag': mag,
               'coverage_fraction': coverage, 'points': len(t), 'span_days': float(np.ptp(t)),
               'injected_period_days': period, 'injected_epoch_btjd': float(time[0] + epoch),
               'injected_duration_hours': duration * 24, 'injected_depth': DEPTH,
               'sampled_injected_events': events, 'evaluable': evaluable,
               'overlap': float(overlap), 'period_agrees': period_agrees, 'recovered': bool(recovered),
               **{f'unmodified_{k}': v for k, v in null.items()},
               **{f'fit_{k}': v for k, v in result.items()}}
        record('light_curve_trials', 'succeeded', **row)
        rows.append(row)
        if len(rows) % 25 == 0:
            print(f'{len(rows)}/{len(stars)} test stars evaluated', flush=True)
    counts = tally(rows)
    n = counts['trials']
    alerts = counts['unmodified_alerts']
    upper = float(beta.ppf(.95, alerts + 1, n - alerts)) if alerts < n else 1.
    rate = counts['recovered'] / n
    passing = rate >= .8 and upper < .01
    report = {**counts, 'recovery_fraction_all_trials': rate,
              'recovery_fraction_evaluable': counts['recovered'] / max(1, counts['evaluable']),
              'unmodified_alert_fraction': alerts / n, 'alert_upper_95': upper,
              'passes_gate': passing, 'recovery_gate': .8, 'alert_upper_gate': .01,
              'limits': LIMITS, 'period_range_days': PERIOD, 'injected_depth': DEPTH,
              'manifest_sha256': digest((data / 'manifest.json').read_bytes()),
              'code_sha256': digest(Path(__file__).read_bytes())}
    csv_output(output / 'tess_trials.csv', rows)
    csv_output(output / 'tess_strata.csv', stratify(rows))
    write_json(output / 'tess_benchmark.json', report)
    record('search_gate', 'succeeded', **report)


def candidates(data, output, gate_file, record):
    report = json.loads(gate_file.read_text())
    if (report['manifest_sha256'] != digest((data / 'manifest.json').read_bytes())
            or report['code_sha256'] != digest(Path(__file__).read_bytes())):
        raise ValueError('Candidate search requires the same cohort manifest and frozen code')
    if not report['passes_gate']:
        decision = {'searched': 0, 'outcome': 'skipped', 'reason': 'benchmark_gate_failed'}
        write_json(output / 'tess_candidates.json', decision)
        record('candidate_search_gate', 'succeeded', **decision)
        return
    results = []
    for star in load_manifest(data):
        if star['cohort'] != 'candidate':
            continue
        time, flux, error, _, _ = checked_curve(data, star)
        result = search(time - time[0], flux, error)
        row = {'tic': star['tic'], 'sector': star['sector'], **result,
               'epoch_btjd': float(time[0] + result['epoch_offset_days'])}
        record('candidate_light_curve', 'succeeded', **row)
        results.append(row)
    csv_output(output / 'tess_candidate_scores.csv', results)
    shortlist = [r for r in results if r['alert']]
    decision = {'searched': len(results), 'outcome': 'succeeded', 'unvetted_alerts': shortlist}
    write_json(output / 'tess_candidates.json', decision)
    record('candidate_search_complete', 'succeeded', **decision)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('acquire', 'benchmark', 'candidates'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--gate', type=Path, default=Path('/gate/tess_benchmark.json'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', f'tess_{args.stage}') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'acquire':
                acquire(args.data, args.output, record)
            elif args.stage == 'benchmark':
                benchmark(args.data, args.output, record)
            else:
                candidates(args.data, args.output, args.gate, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
