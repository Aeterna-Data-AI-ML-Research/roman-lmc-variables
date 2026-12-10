"""Catalog and detector-pixel localization checks for LMC source 1272."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astroquery.vizier import Vizier
import numpy as np
from scipy.linalg import qr
from scipy.optimize import minimize

import blend_diagnostics as blend
from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log, sources
from validate_source import csv_output


def read_json(path):
    return json.loads(path.read_text())


def summarize_cone(name, table, position, digest):
    if {'RA_ICRS','DE_ICRS'} <= set(table.colnames):
        coords = SkyCoord(table['RA_ICRS'], table['DE_ICRS'], unit=u.deg)
    else:
        ra, dec = table['RAJ2000'], table['DEJ2000']
        units = (u.hourangle,u.deg) if ra.dtype.kind in 'SUO' else (u.deg,u.deg)
        coords = SkyCoord(ra,dec,unit=units)
    distances = position.separation(coords).arcsec
    if len(distances) and not np.all(distances<=30.2):
        raise ValueError(f'{name} contains coordinates beyond the requested cone')
    ranked = sorted((float(x),j) for j,x in enumerate(distances))
    column = next((c for c in ('Source','EROS-ID','Star','MACHO','OGLE','ID','Name') if c in table.colnames),None)
    def identifier(j):
        if column:
            return str(table[column][j])
        if {'Field','Tile','Seqn'} <= set(table.colnames):
            return '.'.join(str(table[c][j]) for c in ('Field','Tile','Seqn'))
        return None
    return dict(table=name,rows=len(table),within_2_arcsec=sum(x<=2. for x,_ in ranked),
                matches=[dict(separation_arcsec=x,identifier=identifier(j)) for x,j in ranked if x<=2.],
                nearest_arcsec=ranked[0][0] if ranked else None,
                nearest_id=identifier(ranked[0][1]) if ranked else None,sha256=digest)


def match_catalog(key, catalog, position, output):
    errors = []
    for mirror in ('vizier.cds.unistra.fr', 'vizier.cfa.harvard.edu'):
        client = Vizier(columns=['**', '+_r'], row_limit=-1, timeout=24, vizier_server=mirror)
        try:
            tables = client.query_region(position, radius=30*u.arcsec, catalog=catalog)
            break
        except Exception as exc:
            errors.append(dict(host=mirror, error=type(exc).__name__))
    else:
        return key, dict(catalog=catalog, errors=errors, status='unavailable')
    results = []
    for i, (name, table) in enumerate(zip(tables.keys(), tables, strict=True)):
        stream = StringIO()
        table.write(stream, format='ascii.ecsv')
        body = stream.getvalue()
        name_file = f'{key}_{i}.ecsv'
        with TemporaryDirectory(dir=output) as folder:
            staging = Path(folder)/name_file
            staging.write_text(body)
            staging.replace(output/name_file)
        results.append(summarize_cone(name,table,position,hashlib.sha256(body.encode()).hexdigest()))
    return key, dict(catalog=catalog, mirror=mirror, status='completed', tables=results, errors=errors)


def catalogs(evidence, archive, output, record, cached=False):
    position = read_json(evidence/'lmc-validation/ogle_match.json')['1272']
    sky = SkyCoord(position['ra_deg']*u.deg, position['dec_deg']*u.deg)
    remote = {'gaia_dr3_variables': 'I/358/varisum', 'gaia_dr3_sources': 'I/355/gaiadr3',
              'macho_variables': 'II/247', 'macho_eclipsers': 'J/ApJ/663/249/table1',
              'ogle_iii_lpv': 'J/AcA/59/239/catalog', 'eros2_periodic': 'J/A+A/566/A43'}
    if cached:
        prior = read_json(output/'catalog_report.json')['catalogs']
        results = {key: prior[key] for key in remote}
        for key, info in results.items():
            refreshed = []
            for i, old in enumerate(info.get('tables',[])):
                body = (output/f'{key}_{i}.ecsv').read_bytes()
                digest = hashlib.sha256(body).hexdigest()
                if digest != old['sha256']:
                    raise ValueError(f'Archived match table changed for {key}')
                refreshed.append(summarize_cone(old['table'],Table.read(body.decode(),format='ascii.ecsv'),sky,digest))
            if 'tables' in info:
                info['tables'] = refreshed
    else:
        with ThreadPoolExecutor(max_workers=3) as pool:
            results = dict(pool.map(lambda kv: match_catalog(*kv, sky, output), remote.items()))
    from catalog_match import parse_catalog
    for name in ('lpv','rrlyr','cep','ecl','dsct','t2cep','acep','hb'):
        file = archive/'ogle-lmc'/f'{name}-ident.dat'
        if not file.is_file():
            continue
        ids, coords = parse_catalog(file.read_bytes())
        distance = sky.separation(coords).arcsec
        i = int(np.argmin(distance))
        results['ogle_'+name] = dict(status='completed', rows=len(ids), nearest_id=ids[i],
                                    nearest_arcsec=float(distance[i]), within_2_arcsec=int(sum(distance <= 2)))
    for name, result in results.items():
        record('crossmatch_1272', 'succeeded', catalog=name, result=result)
    write_json(output/'catalog_report.json', dict(ra_deg=position['ra_deg'], dec_deg=position['dec_deg'],
                                                  search_radius_arcsec=30, matching_radius_arcsec=2, catalogs=results))


def fit_centroid(s, model, target):
    columns, y = blend.model_pixels(s, model)
    offsets = np.asarray(model['blocks'][str(s.row['block'])]['offsets'], dtype=float)
    others = np.column_stack((s.nuisance, columns[:, 1-target]))
    basis, triangular, _ = qr(others, mode='economic', pivoting=True, check_finite=False)
    diagonal = abs(np.diag(triangular))
    basis = basis[:, :sum(diagonal > diagonal[0]*1e-9)]
    project = lambda x: x-basis@(basis.T@x)
    y = project(y)
    nominal = s.pair[target] + s.sky_map @ offsets[target]

    def fit(shift):
        model_pixels = project(s.template(nominal + s.sky_map @ shift))
        den = float(model_pixels @ model_pixels)
        amplitude = float(model_pixels @ y)/den if den else 0.
        residual = y-amplitude*model_pixels
        return float(residual @ residual)

    result = minimize(fit, [0.,0.], method='Powell', bounds=[(-.7,.7)]*2,
                      options={'xtol':.001,'maxiter':35})
    return result.x, bool(result.success), float(fit([0.,0.])-result.fun)


def centroid(evidence, archive, output, record):
    original = read_json(archive/'lmc-sample/manifest.json')
    holdout = read_json(archive/'lmc-holdout/manifest.json')
    combined = original + holdout
    data, meta = blend.load_photometry(evidence/'lmc-33', original)
    with (evidence/'lmc-holdout/holdout_pair.csv').open() as f:
        scales = {r['visit']:float(r['relative_scale']) for r in csv.DictReader(f) if r['source_id']=='1272'}
    with (evidence/'lmc-blend-diagnostics/blend_measurements.csv').open() as f:
        flux = {r['visit']: float(r['flux']) for r in csv.DictReader(f) if
                r['source_id']=='1272' and r['model']=='components_3' and r['usable']=='True'}
    model = read_json(evidence/'lmc-blend-diagnostics/blend_diagnosis.json')['models']['components_3']
    ri, ref, origin, wcs, bounds = blend.locate_patch(archive, combined, record)
    frame = blend.read_frame(archive/original[ri]['path'], bounds[ri])
    _, detections = sources(frame[0], frame[3], frame[4])
    detections += bounds[ri][:2]
    positions = detections[np.all((detections >= origin+22)&(detections < origin+blend.SIZE-22),axis=1)]
    psfs, reps = blend.fit_block_models(archive, original, bounds[:len(original)], wcs[:len(original)], ref,
                                        positions, record)
    neighbors = blend.common_catalog(detections, positions, reps)
    result, groups = [], {}
    for b in (1, 2):
        ranked = sorted([i for i,r in enumerate(combined) if r['block']==b and r['visit'] in flux],
                        key=lambda i: flux[combined[i]['visit']])
        groups[b] = dict(low=ranked[:4],high=ranked[-4:])
    for block, labels in groups.items():
        for label, indices in labels.items():
            for i in indices:
                row = combined[i]
                origin_j = np.array(bounds[i][:2])
                prediction = blend.to_epoch(ref,wcs[i],positions)-origin_j
                frame = blend.read_frame(archive/row['path'],bounds[i])
                if i < len(original):
                    offset = np.asarray(meta['epoch_diagnostics'][i]['offset_xy'])
                    scale = float(data['flux'][i,blend.PAIR[0]]/data['scaled_flux'][i,blend.PAIR[0]])
                else:
                    catalog, xy = sources(frame[0], frame[3], frame[4])
                    offset,_,_ = blend.align(prediction,catalog,xy)
                    scale = scales[row['visit']]
                anchor = positions[blend.PAIR[1]]
                world = blend.to_epoch(ref,wcs[i],np.vstack((anchor,anchor+np.eye(2)*.1)))
                jacobian = ((world[1:]-world[0])/.1).T
                extra = blend.to_epoch(ref,wcs[i],neighbors)-origin_j+offset
                stamp = blend.stamp(frame,row,psfs[block],prediction+offset,extra,jacobian,scale)
                a, fit_a, gain = fit_centroid(stamp,model,0)
                b, fit_b, _ = fit_centroid(stamp,model,1)
                result.append(dict(visit=row['visit'], block=block, group=label, flux=flux[row['visit']],
                                   dx=float(a[0]),dy=float(a[1]),neighbor_dx=float(b[0]),neighbor_dy=float(b[1]),
                                   target_fit=fit_a, neighbor_fit=fit_b, chi2_gain=gain))
    csv_output(output/'centroid_extrema.csv', result)
    rng = np.random.default_rng(1272)
    summary = {}
    for block in groups:
        vectors = [np.array([[x['dx']-x['neighbor_dx'],x['dy']-x['neighbor_dy']] for x in result
                              if x['block']==block and x['group']==g]) for g in ('high','low')]
        diff = vectors[0].mean(axis=0)-vectors[1].mean(axis=0)
        samples = [v[rng.integers(0,len(v),(4096,len(v)))].mean(axis=1) for v in vectors]
        summary[block] = dict(shift_ref_pixels=diff.tolist(), bootstrap_interval_95=np.quantile(
            samples[0]-samples[1],[.025,.975],axis=0).tolist(), extrema_per_group=len(vectors[0]),
            boundary_fits=sum(max(abs(r[k]) for k in ('dx','dy','neighbor_dx','neighbor_dy')) >= .69
                              for r in result if r['block']==block))
    write_json(output/'centroid_report.json',dict(method='free centroids at archived flux extrema, differential against 1252',
                                                  blocks=summary))
    record('compare_flux_extrema_astrometry','succeeded',blocks=summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('catalogs','centroid'))
    parser.add_argument('--cached',action='store_true')
    args = parser.parse_args()
    output = Path('/output')
    with progress_run(output/'progress.sqlite3','roman_1272_'+args.stage) as record:
        with resource_log(output/(args.stage+'_resources.csv'),working_set_guard=True) as metrics:
            if args.stage=='catalogs':
                catalogs(Path('/evidence'),Path('/archive'),output,record,cached=args.cached)
            else:
                centroid(Path('/evidence'),Path('/archive'),output,record)
        record('resource_monitor','succeeded',**metrics)
