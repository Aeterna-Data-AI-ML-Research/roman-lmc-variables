"""Check published variability against archived outer M13 native-pixel PSF photometry."""

import argparse
import csv
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re
import signal
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import urlopen

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
from roman_datamodels import datamodels
from scipy.stats import chi2

from expanded_photometry import SIZE
from expanded_sample import stop, write_json
from m13_local_psf import OUTER, epoch_geometry
from m13_sample import check_manifest
from patch_comparison import read_patches
from progress import progress_run
from real_photometry import resource_log, sources
from validate_source import csv_output


CENTER = (250.43257366853, 36.52251561082)
RADIUS_DEG = 0.2
MATCH_ARCSEC = 0.35
MIN_VISITS = 6
ALPHA = 0.01
SPECIFIC = ('agn', 'cepheid', 'compact_companion', 'eclipsing_binary', 'flaring_star',
            'long_period_variable', 'microlensing', 'planetary_transit', 'pms_oscillator',
            'rotation_modulation', 'rrlyrae', 'short_timescale', 'yso')
CLEMENT = 'https://www.astro.utoronto.ca/gccat/cat/C1639p365'
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
CONE = f"1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{CENTER[0]},{CENTER[1]},{RADIUS_DEG}))"
GAIA_COLS = 'g.source_id,g.ra,g.dec,g.ref_epoch,g.pmra,g.pmdec,g.phot_g_mean_mag,g.phot_variable_flag'
QUERIES = {
    'gaia-dr3.csv': f"""SELECT {GAIA_COLS},c.best_class_name
        FROM gaiadr3.gaia_source AS g LEFT OUTER JOIN gaiadr3.vari_classifier_result AS c
        ON g.source_id=c.source_id WHERE {CONE} AND g.phot_variable_flag='VARIABLE'""",
    'gaia-dr4.csv': f"""SELECT {GAIA_COLS},g.phot_variable_best_class AS best_class_name
        FROM gaiadr4.gaia_source AS g
        WHERE {CONE} AND g.phot_variable_flag IN ('VARIABLE','POSSIBLE')""",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tap_url(query):
    return TAP + '?' + urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv',
                                  'MAXREC': 50000, 'QUERY': ' '.join(query.split())})


def numeric(value):
    value = str(value or '').strip()
    return float(value) if value and set(value) != {'-'} else None


def parse_clement(content):
    rows = []
    for line in content.splitlines():
        if not (line[:8].strip().isdigit() and re.fullmatch(r'\d{2}:\d{2}:\d{2}\.\d+', line[9:20])):
            continue
        sky = SkyCoord(line[9:32], unit=(u.hourangle, u.deg), frame='fk5').icrs
        kind = line[60:65].strip()
        status = ('constant' if kind.startswith('CST') else
                  'possible' if '?' in kind or not kind else 'published_variable')
        rows.append({'catalog': 'clement', 'external_id': 'V' + line[:8].strip(),
                     'ra_deg': float(sky.ra.deg), 'dec_deg': float(sky.dec.deg),
                     'class': kind, 'catalog_status': status, 'period_days': numeric(line[36:44]),
                     'proper_motion_applied': False, 'gaia_g_mag': None})
    if len(rows) < 50:
        raise ValueError('Unexpected Clement M13 table format or incomplete catalog')
    return rows


def parse_gaia(content, name, epoch):
    table = csv.DictReader(content.splitlines())
    expected = {'source_id', 'ra', 'dec', 'ref_epoch', 'pmra', 'pmdec',
                'phot_g_mean_mag', 'phot_variable_flag', 'best_class_name'}
    if not table.fieldnames or not expected <= set(table.fieldnames):
        raise ValueError(f'{name} contains an invalid TAP result: {content[:200]}')
    rows = []
    for item in table:
        ra, dec = float(item['ra']), float(item['dec'])
        pmra, pmdec = numeric(item['pmra']), numeric(item['pmdec'])
        tracked = pmra is not None and pmdec is not None
        if tracked:
            years = epoch - float(item['ref_epoch'])
            # Gaia pmra already includes cos(dec); these local displacements are in mas.
            ra += years * pmra / (3.6e6 * np.cos(np.deg2rad(dec)))
            dec += years * pmdec / 3.6e6
        rows.append({'catalog': name, 'external_id': item['source_id'],
                     'ra_deg': float(ra), 'dec_deg': float(dec), 'class': item['best_class_name'],
                     'catalog_status': item['phot_variable_flag'].lower(), 'period_days': None,
                     'proper_motion_applied': tracked, 'gaia_g_mag': numeric(item['phot_g_mean_mag'])})
    if not rows or len(rows) >= 50000 or len({r['external_id'] for r in rows}) != len(rows):
        raise ValueError(f'{name} is empty, truncated, or has duplicate IDs')
    return rows


def fetch(directory, record):
    directory.mkdir(parents=True, exist_ok=True)
    urls = {'clement.txt': CLEMENT, **{name: tap_url(query) for name, query in QUERIES.items()}}
    for name, url in urls.items():
        record('fetch_catalog', 'started', path=name, url=url)
        with urlopen(url, timeout=90) as response:
            content = response.read(12_000_001)
        if len(content) > 12_000_000:
            raise ValueError(f'Unexpectedly large result from {name}')
        if name == 'clement.txt':
            count = len(parse_clement(content.decode('utf-8')))
        else:
            count = len(parse_gaia(content.decode('utf-8'), Path(name).stem, 2026.84))
        with TemporaryDirectory(dir=directory) as temp:
            staged = Path(temp) / name
            staged.write_bytes(content)
            staged.replace(directory / name)
        record('fetch_catalog', 'succeeded', path=name, rows=count, sha256=sha256(content).hexdigest())


def fetch_details(directory, output, record):
    path = output / 'known_variable_recovery.json'
    report = json.loads(path.read_text())
    ids = sorted({str(int(r['external_id'])) for r in report['in_patch_entries']
                  if r['catalog'] == 'gaia-dr4' and r['catalog_status'] == 'variable'})
    fields = ','.join(f'in_vari_{kind}' for kind in SPECIFIC)
    if ids:
        url = tap_url(f"SELECT source_id,{fields} FROM gaiadr4.vari_summary "
                      f"WHERE source_id IN ({','.join(ids)})")
        record('fetch_gaia_dr4_specific_tables', 'started', sources=len(ids), url=url)
        with urlopen(url, timeout=90) as response:
            content = response.read(1_000_001)
        reader = csv.DictReader(content.decode('utf-8').splitlines())
        if (len(content) > 1_000_000 or not reader.fieldnames
                or not {'source_id', *fields.split(',')} <= set(reader.fieldnames)):
            raise ValueError('Invalid Gaia DR4 specific-table flags response')
        details = {row['source_id']: [kind for kind in SPECIFIC
                                      if row[f'in_vari_{kind}'].lower() in ('true', '1', 't')]
                   for row in reader}
    else:
        details = {}
    report['gaia_dr4_specific_tables'] = {'queried_sources': len(ids), 'summary_rows': len(details),
                                         'specific_table_sources': {k: v for k, v in details.items() if v}}
    write_json(path, report)
    if ids:
        with TemporaryDirectory(dir=directory) as temp:
            staged = Path(temp) / 'gaia-dr4-in-patch-specific-tables.csv'
            staged.write_bytes(content)
            staged.replace(directory / staged.name)
    record('fetch_gaia_dr4_specific_tables', 'succeeded', **report['gaia_dr4_specific_tables'])


def inside(points, lower, upper):
    return np.all((points >= lower) & (points < upper), axis=1)


def read_field(args, record):
    manifest = args.data / 'm13-f146/manifest.json'
    visits = sorted(json.loads(manifest.read_text()), key=lambda row: row['utc'])
    check_manifest(visits, 'WFI14')
    prior = json.loads((args.comparison / 'm13_sparse_comparison.json').read_text())
    origin = np.array(prior['patches'][OUTER]['origin_xy'])
    ri, ref, wcs, bounds = epoch_geometry(args.data, visits, origin)
    frames, _ = read_patches(args.data / visits[ri]['path'], {OUTER: bounds[OUTER][ri]})
    image, _, _, mask, scatter = frames[OUTER]
    _, xy = sources(image, mask, scatter)
    xy += bounds[OUTER][ri][:2]
    positions = xy[inside(xy, origin + 22, origin + SIZE - 22)]
    sky = SkyCoord(*ref(*positions.T), unit='deg')
    with (args.photometry / 'ranked_sources.csv').open() as stream:
        ranks = {int(r['source_id']): r for r in csv.DictReader(stream)}
    for source_id, row in ranks.items():
        coord = SkyCoord(float(row['ra_deg']), float(row['dec_deg']), unit='deg')
        if sky[source_id-1].separation(coord).arcsec > 1e-5:
            raise ValueError(f'Reference source {source_id} does not reproduce the frozen photometry')
    curves = defaultdict(list)
    with (args.photometry / 'field_photometry.csv').open() as stream:
        for row in csv.DictReader(stream):
            curves[int(row['source_id'])].append(row)
    ids = {row['uid']: row['utc'] for row in visits}
    if (len(positions) != prior['patches'][OUTER]['stars']
            or curves.keys() != set(range(1, len(positions)+1))
            or any(len(rows) != len(ids) or {r['exposure']: r['utc'] for r in rows} != ids
                   for rows in curves.values())):
        raise ValueError('The archived photometry does not cover the regenerated catalog and 12 visits')
    files = ('field_photometry.csv', 'ranked_sources.csv', 'variable_candidates.json')
    record('verify_native_psf_photometry', 'succeeded', manifest_sha256=digest(manifest),
           reference=visits[ri]['uid'], visits=len(visits), sources=len(sky), eligible=len(ranks),
           sha256={name: digest(args.photometry / name) for name in files}, origin_xy=origin.tolist())
    shapes = []
    for visit in visits:
        with datamodels.open(args.data / visit['path']) as model:
            shapes.append(model.data.shape[::-1])
    epoch = Time(visits[ri]['utc'].split('+')[0], format='isot').jyear
    return visits, ri, ref, wcs, shapes, epoch, origin, sky, ranks, curves


def project(rows, ref, wcs, shapes, origin, sky):
    coords = SkyCoord([r['ra_deg'] for r in rows], [r['dec_deg'] for r in rows], unit='deg')
    world = coords.ra.deg, coords.dec.deg
    points = np.column_stack(ref.invert(*world, with_bounding_box=False))
    patch = inside(points, origin, origin + SIZE)
    inset = inside(points, origin + 22, origin + SIZE - 22)
    # Distance to the nearest point of the reference square, evaluated on the sky.
    edge_points = np.clip(points, origin, origin + SIZE)
    edge_dist = np.where(patch, 0.0, coords.separation(SkyCoord(*ref(*edge_points.T), unit='deg')).arcsec)
    seen = sum(inside(np.column_stack(model.invert(*world)), 0, shape).astype(int)
               for model, shape in zip(wcs, shapes, strict=True))
    output = []
    for j, row in enumerate(rows):
        candidates = []
        if patch[j] or edge_dist[j] <= MATCH_ARCSEC:
            distances = coords[j].separation(sky).arcsec
            candidates = sorted((float(distances[i]), int(i)+1)
                                for i in np.flatnonzero(distances <= MATCH_ARCSEC))
        output.append({**row, 'reference_x': float(points[j, 0]), 'reference_y': float(points[j, 1]),
                       'edge_distance_arcsec': float(edge_dist[j]), 'in_patch': bool(patch[j]),
                       'in_inset': bool(inset[j]), 'detector_visits': int(seen[j]),
                       'counterparts': candidates})
    return output


def test_flux(rows, period):
    clean = [row for row in rows if row['usable'] == 'True']
    result = {'usable_visits': len(clean), 'constancy_p': None, 'published_period_p': None,
              'largest_phase_gap_cycles': None, 'peak_to_peak_fraction': None}
    if len(clean) < MIN_VISITS:
        return result
    flux = np.array([float(r['flux']) for r in clean])
    error = np.array([float(r['uncertainty']) for r in clean])
    average = np.average(flux, weights=error**-2)
    statistic = np.sum(((flux - average)/error)**2)
    result.update(constancy_p=float(chi2.sf(statistic, len(flux)-1)),
                  peak_to_peak_fraction=float(np.ptp(flux)/average))
    if period is not None and period > 0:
        time = Time([r['utc'].split('+')[0] for r in clean], format='isot').jd
        phase = np.sort(((time-time.min())/period) % 1)
        gap = float(np.max(np.diff(np.r_[phase, phase[0]+1])))
        phase_angle = 2*np.pi*(time-time.min())/period
        design = np.array([np.ones(len(time)), np.cos(phase_angle), np.sin(phase_angle)]).T / error[:, None]
        if gap <= 0.5 and np.linalg.matrix_rank(design) == 3:
            fit = np.linalg.lstsq(design, flux/error, rcond=None)[0]
            improvement = max(0.0, statistic - np.sum((flux/error - design @ fit)**2))
            result['published_period_p'] = float(chi2.sf(improvement, 2))
        result['largest_phase_gap_cycles'] = gap
    return result


def run(args, record):
    visits, ri, ref, wcs, shapes, epoch, origin, sky, ranks, curves = read_field(args, record)
    parsers = {'clement.txt': parse_clement}
    for name in QUERIES:
        parsers[name] = lambda content, name=name: parse_gaia(content, Path(name).stem, epoch)
    tallies, projected = {}, []
    for name, parse in parsers.items():
        path = args.catalogs / name
        record('project_catalog', 'started', file=name, sha256=digest(path))
        rows = project(parse(path.read_text()), ref, wcs, shapes, origin, sky)
        projected += rows
        for status in sorted({r['catalog_status'] for r in rows}):
            selected = [r for r in rows if r['catalog_status'] == status]
            key = rows[0]['catalog'] + '/' + status
            closest = min(selected, key=lambda row: row['edge_distance_arcsec'])
            tallies[key] = {'rows': len(selected),
                            'in_patch': sum(r['in_patch'] for r in selected),
                            'in_inset': sum(r['in_inset'] for r in selected),
                            'on_detector_all_12': sum(r['detector_visits'] == len(visits) for r in selected),
                            'unique_positional_counterparts': sum(r['in_patch'] and len(r['counterparts']) == 1
                                                                  for r in selected),
                            'closest_id': closest['external_id'],
                            'closest_edge_arcsec': closest['edge_distance_arcsec']}
            record('project_catalog', 'succeeded', catalog_group=key, **tallies[key])
    in_patch = [r for r in projected if r['in_patch']]
    targets = defaultdict(list)
    for row in in_patch:
        if row['in_inset'] and len(row['counterparts']) == 1:
            targets[row['counterparts'][0][1]].append(row)
    tests = []
    for source_id, entries in sorted(targets.items()):
        period = next((r['period_days'] for r in entries if r['period_days']), None)
        rank = ranks.get(source_id, {})
        neighbors = sky[source_id-1].separation(sky).arcsec
        close = np.flatnonzero((neighbors <= 1.0) & (neighbors > 0))
        light_curve = curves[source_id]
        measurement = test_flux(light_curve, period)
        clear = [r for r in light_curve if int(r['dq_core']) == 0]
        over_residual = [r for r in clear if numeric(r['reduced_chi2']) is not None
                         and float(r['reduced_chi2']) >= 15]
        measurement.update(core_dq_visits=len(light_curve)-len(clear),
                           residual_cut_visits_with_clean_core=len(over_residual),
                           other_failed_visits=len(clear)-len(over_residual)-measurement['usable_visits'])
        tests.append({'source_id': source_id, 'catalog_entries': [
            {**{k: r[k] for k in ('catalog', 'external_id', 'class', 'catalog_status')},
             'separation_arcsec': r['counterparts'][0][0]} for r in entries],
            'period_days': period, 'blind_flag': rank.get('flagged') == 'True',
            'neighbors_within_1_arcsec': sorted(int(i)+1 for i in close), **measurement})
    hypotheses = sum(t[key] is not None for t in tests for key in ('constancy_p', 'published_period_p'))
    for test in tests:
        test['targeted_significant'] = any(p is not None and p*hypotheses <= ALPHA
                                           for p in (test['constancy_p'], test['published_period_p']))
        record('test_archived_light_curve', 'succeeded', **test)
    record('test_recovery', 'succeeded', in_patch_entries=len(in_patch), matched_sources=len(tests),
           evaluable=sum(t['constancy_p'] is not None for t in tests),
           significant=sum(t['targeted_significant'] for t in tests))
    csv_output(args.output / 'catalog_footprints.csv', [
        {**r, 'counterparts': json.dumps(r['counterparts'])} for r in projected])
    summary = {'reference': visits[ri]['uid'], 'exposures': [v['uid'] for v in visits],
               'origin_xy': origin.tolist(), 'size_px': SIZE, 'inset_margin_px': 22,
               'match_arcsec': MATCH_ARCSEC, 'minimum_usable_visits': MIN_VISITS,
               'catalogs': tallies, 'in_patch_entries': in_patch, 'tests': tests}
    write_json(args.output / 'known_variable_recovery.json', summary)
    record('write_report', 'succeeded', catalog_rows=len(projected), targets=len(tests))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--fetch', action='store_true')
    mode.add_argument('--fetch-details', action='store_true')
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--catalogs', type=Path, default=Path('/catalogs'))
    parser.add_argument('--comparison', type=Path, default=Path('/comparison'))
    parser.add_argument('--photometry', type=Path, default=Path('/photometry'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    job = ('m13_fetch_variable_catalogs' if args.fetch else
           'm13_fetch_gaia_details' if args.fetch_details else 'm13_outer_known_variable_recovery')
    with progress_run(args.output / 'progress.sqlite3', job) as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.fetch:
                fetch(args.catalogs, record)
            elif args.fetch_details:
                fetch_details(args.catalogs, args.output, record)
            else:
                run(args, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
