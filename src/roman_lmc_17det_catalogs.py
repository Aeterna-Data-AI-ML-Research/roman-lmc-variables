"""Archive independent catalog receipts and measure covered Dataset Q bands offline."""

from collections import defaultdict
from itertools import combinations
import csv
import io
from pathlib import Path

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
import requests

from catalog_match import parse_catalog
from expanded_sample import write_json
from kepler_overlap_cutouts import apertures, nominal_margins
from real_photometry import sources
from roman_dense_cutouts import durable_asdf, sha
from roman_lmc_17det_acquire import open_named_product, require_budget
from roman_lmc_17det_confirm import confirmation_lock
from roman_lmc_17det_core import core_quality
from roman_lmc_17det_report import read_json
from roman_lmc_discovery_archive import BANDS, catalog_products
from roman_lmc_discovery_sed import smooth_local_psf
from roman_lmc_microstamps import atomic_bytes
from roman_lmc_microstamps_science import frame_for
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_offline_colors import corrected_aperture
from roman_lmc_repeat_catalogs import GAIA, OGLE, OGLE_III, SIMBAD, VIZIER, official_vsx, separation

WORK, OUT = Path('/night'), Path('/reported')
VIZIER_MIRRORS = (VIZIER, 'https://vizier.cds.unistra.fr/viz-bin/asu-tsv')
TABLES = (*OGLE_III,'II/247','J/ApJ/663/249','J/A+A/566/A43','II/375/vmc_dr6','II/366/catv2021')
ECL = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/ident.dat'


def request_receipt(endpoints, params, root, label):
    errors = []
    for i,url in enumerate(endpoints):
        try:
            response = requests.get(url,params=params,timeout=(12,40))
        except requests.RequestException as error:
            errors.append([url,type(error).__name__])
            continue
        body = response.text
        write_json(root/f'{label}-{i}.json',dict(url=response.url,status=response.status_code,body=body))
        if (response.ok and 'QUERY_STATUS=OVERFLOW' not in body and 'QUERY_STATUS="ERROR"' not in body
                and not body.lstrip().lower().startswith(('<html','<!doctype html')) and '#Error' not in body):
            return body
        errors.append([url,response.status_code])
    raise RuntimeError(f'Catalog service {label} did not return a complete response: {errors}')


def tap_cone(endpoints, table, columns, coords, row, directory, name, radius=2., condition=None):
    query = (f'SELECT {columns} FROM {table} WHERE '
             f"1=CONTAINS(POINT('ICRS',{coords}),CIRCLE('ICRS',{row['ra_deg']:.9f},"
             f"{row['dec_deg']:.9f},{radius/3600:.12f}))")
    if condition is not None:
        query += f' AND ({condition})'
    body = request_receipt(endpoints,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),directory,name)
    response = csv.DictReader(io.StringIO(body))
    if not response.fieldnames or not {'ra','dec'}.issubset({v.lower() for v in response.fieldnames}):
        raise ValueError(f'{name} did not return recognized coordinate columns')
    return [dict(item,separation_arcsec=separation(row,item['ra'],item['dec'])) for item in response]


def vizier_cones(row, directory):
    output = {}
    for i,table in enumerate(TABLES):
        params = {'-source':table,'-c':f'{row["ra_deg"]:.9f} {row["dec_deg"]:.9f}','-c.rs':2,
                  '-out.max':1000,'-out.add':'_r,_RAJ2000,_DEJ2000','-out':'**'}
        body = request_receipt(VIZIER_MIRRORS,params,directory,f'vizier-{i:02}')
        names = [line.removeprefix('#Name: ').strip() for line in body.splitlines() if line.startswith('#Name: ')]
        if not any(v==table or v.startswith(table+'/') for v in names):
            raise ValueError(f'VizieR did not explicitly report the requested table {table}')
        lines = [line for line in body.splitlines() if line and not line.startswith('#')]
        data = csv.DictReader(lines,delimiter='\t')
        output[table] = []
        for item in data:
            if not item.get('_RAJ2000','').strip() or not item.get('_DEJ2000','').strip():
                continue
            if item['_RAJ2000'].strip()=='deg' or item['_RAJ2000'].strip().replace('-','')=='':
                continue
            distance = separation(row,item['_RAJ2000'],item['_DEJ2000'])
            if distance<=2.0001:
                output[table].append(dict(item,separation_arcsec=distance))
    return output


def catalog_query(row, directory, binary_ids, binary_coordinates):
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    directory.mkdir(parents=True,exist_ok=True)
    gaia = tap_cone((GAIA,),
                    'gaiadr3.gaia_source AS a LEFT OUTER JOIN gaiadr3.vari_summary AS v ON a.source_id=v.source_id',
                    'a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmra_error,a.pmdec,a.pmdec_error,'
                    'a.bp_rp,a.ruwe,a.phot_g_mean_mag,v.source_id AS vari_summary_id',
                    'a.ra,a.dec',row,directory,'gaia_dr3')
    gaia_scene = tap_cone((GAIA,),'gaiadr3.gaia_source AS a',
                         'a.source_id,a.ra,a.dec,a.pmra,a.pmdec',
                         'a.ra,a.dec',row,directory,'gaia_scene',radius=2.5)
    local_motion = []
    if gaia:
        local_motion = tap_cone((GAIA,),'gaiadr3.gaia_source AS a',
                                'a.source_id,a.ra,a.dec,a.pmra,a.pmdec,a.pmra_error,a.pmdec_error',
                                'a.ra,a.dec',row,directory,'gaia_local_motion',radius=180.,
                                condition='a.ruwe < 1.4 AND a.parallax_error < 0.3 AND '
                                          'ABS(a.parallax - 0.020) < 3*a.parallax_error AND '
                                          'a.pmra_error < 0.4 AND a.pmdec_error < 0.4')
    ogle = tap_cone((OGLE,),'ogle.objects_all AS a',
                    'a.object_id,a.raj2000 AS ra,a.dej2000 AS dec,a.ogle_vartype,a.subtype,a.period',
                    'a.raj2000,a.dej2000',row,directory,'ogle_iv_ocvs')
    simbad = tap_cone(SIMBAD,'basic AS a','a.main_id,a.ra,a.dec,a.otype','a.ra,a.dec',row,directory,'simbad')
    vizier = vizier_cones(row,directory)
    position = SkyCoord(row['ra_deg'],row['dec_deg'],unit=u.deg)
    nearby = np.flatnonzero(position.separation(binary_coordinates).arcsec<=2)
    binary = [binary_ids[i] for i in nearby]
    vsx = official_vsx(dict(row,patch='dataset-m'),directory)
    simbad_variable_types = {'V*','RR*','EB*','Ce*','LP*','Mi*','Pu*','dS*','BY*','RS*'}
    known = bool(ogle or binary or vsx or any(x['vari_summary_id'] for x in gaia)
                 or any(x['otype'] in simbad_variable_types for x in simbad)
                 or any(v for k,v in vizier.items() if k!='II/375/vmc_dr6'))
    return dict(known=known,gaia_dr3=gaia,gaia_scene=gaia_scene,gaia_local_motion=local_motion,
                ogle_iv=ogle,ogle_iv_ecl=binary,
                vizier=vizier,simbad=simbad,aavso_vsx=vsx)


def q_plan(row):
    names_and_models = apertures(Path('/siaf.xml'))
    names = tuple(names_and_models)
    origin = np.asarray(row['sky_deg'])
    scale = np.array([3600*np.cos(np.radians(origin[1])),3600.])
    result = defaultdict(list)
    with Path('/metadata/visits_Q.csv').open(encoding='utf-8-sig') as stream:
        for visit in csv.DictReader(stream):
            if visit['exposure_type']!='WFI_IMAGE' or not visit['visit_id'].startswith('01006'):
                continue
            margin = nominal_margins(visit,names_and_models,np.zeros((1,2)),sky_origin=origin,sky_scale=scale)[:,0]
            for sca in np.flatnonzero(margin>=-15.):
                for band in BANDS:
                    if band+'×' in visit['filters']:
                        result[band].append((float(margin[sca]),visit['visit_id'],names[sca],visit['start_utc']))
    return {band:sorted(result[band],reverse=True) for band in BANDS}


def q_product(product, row, key, stage):
    visit, detector, band = product['visit'], product['detector'], product['filter']
    sky = np.asarray(row['sky_deg'])
    with requests.Session() as session:
        # Dataset Q uses the same archive retrieval checks with a different exact product.
        remote,wcs,header,identity = open_named_product(session,product['product'],visit,detector,band)
        xy = np.asarray(wcs.invert(*sky,with_bounding_box=False))
        if not np.isfinite(xy).all():
            raise ValueError('Dataset Q WCS projected a nonfinite candidate location')
        if not ((xy>=26)&(xy<4062)).all():
            return dict(product,status='outside_calibrated_footprint')
        origin = np.rint(xy).astype(int)-25
        found = read_stamps(header,remote.read,remote.size,[(*origin,*(origin+51))],read_ahead=1024**2)
        if not core_quality(frame_for(found,0),xy-origin)[0]:
            return dict(product,status='masked_core')
        file = stage/f'{key}-{band}.asdf'
        with asdf.open(io.BytesIO(header),lazy_load=True) as tree:
            phot = tree['roman']['meta']['photometry']
            conversion = float(phot['conversion_megajanskys'])*float(phot['pixel_area'])*1e12
        digest = durable_asdf(file,dict(wcs=wcs,origin=origin,**found))
    return dict(product,status='verified',path=file.name,sha256=digest,conversion_microjy=conversion,
                cloud=identity['cloud'],etag=identity['etag'])


def q_acquire(row, key, stage):
    bands = []
    for band,choices in q_plan(row).items():
        rows = []
        lookup = defaultdict(set)
        for margin,visit,sca,utc in choices:
            lookup[sca].add(visit)
        known = {sca:catalog_products(visits,band,sca) for sca,visits in lookup.items()}
        for margin,visit,sca,utc in choices:
            if visit not in known[sca]:
                rows.append(dict(visit=visit,detector=sca,status='no_level2_catalog_row'))
                continue
            product,uri = known[sca][visit]
            entry = dict(visit=visit,detector=sca,filter=band,utc=utc,product=product,datauri=uri)
            rows.append(q_product(entry,row,key,stage))
            if rows[-1]['status']=='verified':
                break
        bands.append(dict(filter=band,attempts=rows,status=rows[-1]['status'] if rows else 'no_nominal_overlap'))
    return bands


def catalogs_online(record):
    lock,_,digest = confirmation_lock()
    result = read_json(OUT/'independent_confirmation.json')
    if result['freeze_sha256'] != digest:
        raise ValueError('Catalog queries refer to a different frozen candidate list')
    root = OUT/'catalog-receipts'
    root.mkdir(exist_ok=True)
    stage = WORK/'q-staging'
    stage.mkdir(exist_ok=True)
    if result['results']:
        response = requests.get(ECL,timeout=(12,60))
        response.raise_for_status()
        atomic_bytes(root/'ogle-iv-ecl-ident.dat',response.content)
        ecl_ids,ecl_coordinates = parse_catalog(response.content)
        if len(ecl_ids)<63252:
            raise ValueError('Published OGLE-IV eclipsing-binary list is incomplete')
    original = {(r['detector'],r['source']):r for r in lock['candidates']}
    decisions = {}
    for row in result['results']:
        key = f'{row["detector"]}-{row["source"]}'
        sky = dict(row,ra_deg=row['sky_deg'][0],dec_deg=row['sky_deg'][1])
        matches = catalog_query(sky,root/key,ecl_ids,ecl_coordinates)
        status = 'KNOWN_VARIABLE_RECOVERY' if matches['known'] else 'NOVEL_CONFIRMED_DISCOVERY'
        if row['status']!='pixel_confirmed':
            status = 'UNCONFIRMED'
        bands = []
        raw = original[(row['detector'],row['source'])]
        if status=='NOVEL_CONFIRMED_DISCOVERY' or (status=='UNCONFIRMED' and raw['z']>7.):
            require_budget(stage,8*256*1024)
            bands = q_acquire(sky,key,stage)
        decisions[key] = dict(catalogs=matches,qualification=status,sky=sky,band_receipts=bands)
        record('online_catalog_vetting','succeeded',source=key,disposition=status)
    write_json(stage/'catalog_decisions.json',dict(freeze_sha256=digest,decisions=decisions))


def q_magnitude(file, receipt, sky):
    if sha(file)!=receipt['sha256']:
        raise ValueError('Dataset Q stamp checksum changed')
    with asdf.open(file,lazy_load=True) as item:
        frame = frame_for(item,0)
        center = np.asarray(item['wcs'].invert(*sky,with_bounding_box=False))-item['origin']
    _,background,scatter = sigma_clipped_stats(frame[0],mask=frame[3])
    catalog,positions = sources(frame[0]-background,frame[3],scatter)
    distance = np.linalg.norm(positions-center,axis=1)
    stars = positions[(distance>=8.4)&(np.min(np.c_[positions,50-positions],axis=1)>=8.)]
    fit = smooth_local_psf(frame,stars)
    close = positions[(distance>.9)&(distance<=12.)]
    measurement = corrected_aperture(frame,np.vstack([center,close]),fit,refit_center=False)
    conversion = receipt['conversion_microjy']
    flux,error = conversion*measurement['rate'],conversion*measurement['formal']
    if not np.isfinite([flux,error]).all() or error<=0:
        raise ValueError('Dataset Q aperture has invalid photometric uncertainty')
    detected = flux>3*error
    return dict(filter=receipt['filter'],status='measured' if detected else 'nondetection',
                product=receipt['product'],flux_microjy=flux,error_microjy=error,
                ab_magnitude=float(23.9-2.5*np.log10(flux)) if detected else None,
                ab_magnitude_error=float(2.5/np.log(10)*error/flux) if detected else None)


def lmc_consistency(item):
    """Report conditional luminosity diagnostics without assigning a variability class."""
    matched = item['catalogs']['gaia_dr3']
    if not matched:
        return dict(astrometry='no_gaia_dr3_match',period_luminosity=[])
    nearest = min(matched,key=lambda r:r['separation_arcsec'])
    distance_modulus = 18.477
    expected_parallax = 1000./10**((distance_modulus+5.)/5.)
    if nearest.get('parallax') and nearest.get('parallax_error') and float(nearest['parallax_error'])>0.:
        parallax_z = (float(nearest['parallax'])-expected_parallax)/float(nearest['parallax_error'])
        kinematics = 'foreground_parallax_tension' if parallax_z>=5. else 'parallax_inconclusive'
    else:
        parallax_z,kinematics = None,'incomplete_gaia_parallax'
    controls = [[float(row['pmra']),float(row['pmdec'])] for row in item['catalogs']['gaia_local_motion']
                if row['source_id']!=nearest['source_id']]
    proper_motion = dict(status='insufficient_local_motion_data',controls=len(controls))
    if len(controls)>=20 and all(nearest.get(k) for k in ('pmra','pmdec','pmra_error','pmdec_error')):
        motion = np.array([float(nearest['pmra']),float(nearest['pmdec'])])
        error = np.array([float(nearest['pmra_error']),float(nearest['pmdec_error'])])
        center = np.median(controls,axis=0)
        scatter = 1.4826*np.median(np.abs(controls-center),axis=0)
        norm = float(np.linalg.norm((motion-center)/np.hypot(scatter,error)))
        proper_motion = dict(status='compatible_with_local_gaia_motion' if norm<=3. else 'local_motion_tension',
                             controls=len(controls),difference_se=norm,reference_center_mas_per_year=center.tolist())
    comparisons = []
    period = item['sky'].get('period_hours')
    if period and period<=7.2 and nearest.get('phot_g_mean_mag'):
        # Same conditional Galactic delta Scuti relations as the two-lead audit.
        for mode,slope,offset,scatter in (('fundamental',-3.047,1.532,.210),('overtone',-1.969,.659,.263)):
            expected_g = distance_modulus+slope*np.log10(period/2.4)+offset
            comparisons.append(dict(hypothesis=f'delta_scuti_{mode}',
                                    g_observed_minus_lmc_unextincted=float(nearest['phot_g_mean_mag'])-float(expected_g),
                                    reference_scatter_mag=scatter))
    return dict(astrometry=kinematics,gaia_source_id=nearest['source_id'],
                lmc_parallax_reference_mas=expected_parallax,parallax_difference_se=parallax_z,
                proper_motion=proper_motion,period_luminosity=comparisons)


def catalogs_fit(record):
    _,_,digest = confirmation_lock()
    stage = WORK/'q-staging'
    decisions = read_json(stage/'catalog_decisions.json')
    if decisions['freeze_sha256']!=digest:
        raise ValueError('Dataset Q acquisition differs from the confirmation freeze')
    catalog_neighbors = {}
    for key,item in decisions['decisions'].items():
        angular = []
        for row in item['catalogs']['gaia_scene']:
            ra,dec = float(row['ra']),float(row['dec'])
            ra += float(row.get('pmra') or 0.)*10.9/(3600000*np.cos(np.radians(dec)))
            dec += float(row.get('pmdec') or 0.)*10.9/3600000
            if separation(item['sky'],ra,dec)<=2.5:
                angular.append([ra,dec])
        catalog_neighbors[key] = angular
    if any(catalog_neighbors.values()):
        from roman_lmc_17det_confirm import confirm_analyze
        confirm_analyze(record,catalog_neighbors)
    independent = read_json(OUT/'independent_confirmation.json')
    confirmed = {f'{row["detector"]}-{row["source"]}' for row in independent['results'] if row['status']=='pixel_confirmed'}
    results = {}
    for key,item in decisions['decisions'].items():
        if key not in confirmed:
            item['qualification'] = 'UNCONFIRMED'
        elif item['catalogs']['known']:
            item['qualification'] = 'KNOWN_VARIABLE_RECOVERY'
        elif not item['band_receipts']:
            item['qualification'] = 'CONFIRMED_SIGNAL_DATASET_Q_PENDING'
        else:
            item['qualification'] = 'NOVEL_CONFIRMED_DISCOVERY'
        measured = {}
        for band in item['band_receipts']:
            if band['status']=='verified':
                receipt = next(row for row in band['attempts'] if row['status']=='verified')
                measured[band['filter']] = q_magnitude(stage/receipt['path'],receipt,item['sky']['sky_deg'])
            else:
                measured[band['filter']] = dict(status=band['status'])
        available = {band:row['ab_magnitude'] for band,row in measured.items() if row['status']=='measured'}
        colors = {f'{a}-{b}':available[a]-available[b] for a,b in combinations(available,2)}
        results[key] = dict(**item, q_photometry=measured, q_ab_colors=colors, lmc_consistency=lmc_consistency(item))
        record('offline_dataset_q_photometry','succeeded',source=key,bands=len(available))
    write_json(OUT/'catalog_vetting.json',dict(freeze_sha256=digest,results=results))
