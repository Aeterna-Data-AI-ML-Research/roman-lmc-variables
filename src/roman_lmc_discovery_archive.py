"""Check Dataset Q detector coverage before staging source 1272 pixels."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import re
import shutil
import signal

import asdf
from astroquery.mast import MastMissions, conf
import numpy as np
from roman_datamodels import datamodels

from expanded_sample import stop, write_json
from kepler_overlap_cutouts import apertures, nominal_margins, patch_margin, read_header, stream_level2
from progress import checkpoint_transaction, progress_run
from real_photometry import resource_log
from roman_dense_cutouts import REFERENCE_VISIT, durable_asdf, existing_products, prepare_visit, sha
from roman_pilot import DownloadError, cloud_download

BANDS = ('F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213')
PAIR = np.array([[80.0887488638, -69.2138438187], [80.0883876982, -69.2138742443]])
MARGIN = 125


def catalog_products(visits, band, detector):
    conf.timeout = 30
    client = MastMissions(mission='roman_wfi')
    result = client.query_criteria(program=1006, dataset_category='detector',
                                   visit_id=list(visits), optical_element=band, detector=detector,
                                   limit=2 * len(visits) + 5)
    pattern = re.compile(r'r(\d{19})_0001_' + detector.lower() + '_' + band.lower() + r'_cal\.asdf')
    products = {}
    expected = {f'r{visit}_0001_{detector.lower()}_{band.lower()}' for visit in visits}
    datasets = sorted(expected.intersection(str(row[client.get_dataset_kwd()]) for row in result))
    if not datasets:
        return products
    for row in client.get_product_list(datasets):
        name = str(row['filename'])
        match = pattern.fullmatch(name)
        if match and match[1] in visits:
            products[match[1]] = (name, str(row['uri']))
    return products


def screen(metadata, siaf, output, record):
    source = metadata / 'visits_Q.csv'
    coverage = output/'q_1272_coverage.json'
    inputs = dict(visit_list_sha256=sha(source),siaf_sha256=sha(siaf))
    headers = output/'q-headers'
    if coverage.is_file():
        previous = json.loads(coverage.read_text())
        if (all(previous.get(k)==v for k,v in inputs.items())
                and all(b['status']=='verified_overlap' for b in previous['bands'].values())
                and all((headers/row['product']).is_file() and sha(headers/row['product'])==row['header_sha256']
                        for b in previous['bands'].values() for row in b['verified'])):
            record('reuse_q_detector_coverage','succeeded',**inputs)
            return
    detectors = apertures(siaf)
    names = tuple(detectors)
    scale = np.array([3600 * np.cos(np.deg2rad(PAIR[0, 1])), 3600])
    selections = defaultdict(list)
    with source.open(encoding='utf-8-sig') as stream:
        rows = [row for row in csv.DictReader(stream) if row['car_execution'] == 'CAR-138'
                and row['visit_id'].startswith('01006') and row['exposure_type'] == 'WFI_IMAGE']
    if not rows:
        raise ValueError('Official Dataset Q list has no matching visits')
    for row in rows:
        distances = nominal_margins(row, detectors, (PAIR - PAIR[0]) * scale,
                                    sky_origin=PAIR[0], sky_scale=scale).min(axis=1)
        for i in np.flatnonzero(distances >= -15):
            for band in BANDS:
                if band + '×' in row['filters']:
                    selections[band].append((float(distances[i]), names[i], row['visit_id']))
    report = {}
    headers.mkdir(exist_ok=True)
    for band in BANDS:
        candidates = sorted(selections[band], reverse=True)
        verified, failed = [], []
        # Check independent dither positions before retaining any pixel arrays.
        best = candidates[:8]
        for detector in sorted({row[1] for row in best}):
            visits = {visit for _, name, visit in best if name == detector}
            try:
                exact = catalog_products(visits, band, detector)
            except Exception as exc:
                failed.append(dict(detector=detector, error=type(exc).__name__, status='archive_query_failed'))
                record('q_catalog_query', 'failed', filter=band, detector=detector, error=type(exc).__name__)
                continue
            for nominal, name, visit in best:
                if detector != name:
                    continue
                if visit not in exact:
                    failed.append(dict(visit=visit, detector=name, status='no_level2_catalog_row'))
                    continue
                product, uri = exact[visit]
                try:
                    wcs = read_header(product, headers)
                    margin = float(np.min(patch_margin(wcs, PAIR.T)))
                    if np.isfinite(margin) and margin >= MARGIN:
                        verified.append(dict(visit=visit, detector=name, filter=band, product=product,
                                             uri=uri, margin_px=margin, nominal_margin_arcsec=nominal,
                                             header_sha256=sha(headers / product)))
                    else:
                        failed.append(dict(visit=visit, uri=uri, status='insufficient_stamp_margin'))
                except (OSError, ValueError, DownloadError) as exc:
                    failed.append(dict(visit=visit, uri=uri, error=type(exc).__name__,
                                       http_status=getattr(exc, 'status', None)))
        status = ('verified_overlap' if verified else 'no_nominal_overlap' if not best
                  else 'coverage_incomplete' if failed else 'uncovered')
        report[band] = dict(status=status, nominal_candidates=len(candidates), probed_candidates=len(best),
                            verified=sorted(verified, key=lambda row: -row['margin_px']), failures=failed)
        record('q_detector_coverage', 'succeeded', filter=band, result=report[band])
    write_json(coverage, dict(inputs,position_deg=PAIR.tolist(),official_visits=len(rows),bands=report))


def acquire(output, record, *, retry_fits=False):
    coverage = json.loads((output / 'q_1272_coverage.json').read_text())
    position=np.asarray(coverage['position_deg'],dtype=float)
    cutouts = output / ('q-1272-retry' if retry_fits else 'q-1272')
    manifest = output / ('q_1272_retry_manifest.json' if retry_fits else 'q_1272_manifest.json')
    cached_manifest=json.loads(manifest.read_text()) if manifest.is_file() else {}
    sed_file=output/'q_1272_sed.json'
    previous_sed=json.loads(sed_file.read_text()) if sed_file.is_file() else {}
    primary = {}
    if retry_fits:
        primary={band:previous_sed.get('attempts',{}).get(band,[row])[0]
                 for band,row in previous_sed['bands'].items()}
    cutouts.mkdir(exist_ok=True)
    rows = {}
    for band, entry in coverage['bands'].items():
        choices=entry['verified']
        if retry_fits:
            if primary[band]['status']=='measured':
                continue
            first=primary[band].get('product')
            first_detector=next((row['detector'] for row in choices if row['product']==first),None)
            choices=sorted([row for row in choices if row['product']!=first],
                           key=lambda row: (row['detector']==first_detector,-row['margin_px']))[:2]
        if not entry['verified']:
            rows[band] = dict(status=entry['status'])
            continue
        saved = cutouts / f'{band}.asdf'
        for row in choices:
            try:
                if shutil.disk_usage(output).free < 1024**3:
                    raise OSError('Insufficient project staging space')
                if saved.is_file():
                    with asdf.open(saved) as file:
                        provenance = dict(file['provenance'])
                    if provenance['product'] not in {x['product'] for x in choices}:
                        raise ValueError('Cached Dataset Q product is outside the verified coverage list')
                    cached = dict(provenance, cutout_sha256=sha(saved,retries=5))
                    prior=cached_manifest.get(band,{})
                    independently_seen=previous_sed.get('attempts',{}).get(band,[])
                    fallback=next((entry.get('cutout_sha256') for entry in independently_seen
                                   if entry.get('product')==cached['product']),None)
                    expected=prior.get('cutout_sha256',fallback)
                    if expected not in (None,cached['cutout_sha256']):
                        raise ValueError('Cached Dataset Q cutout checksum mismatch')
                    rows[band] = cached
                    break
                url, cloud = cloud_download(row['product'])
                with io.BytesIO() as buffer:
                    stream_level2(url, buffer)
                    import hashlib
                    buffer.seek(0)
                    parent_sha = hashlib.file_digest(buffer, 'sha256').hexdigest()
                    buffer.seek(0)
                    with datamodels.open(buffer) as model:
                        meta = model.meta
                        if not isinstance(model,datamodels.ImageModel):
                            raise ValueError('Dataset Q product is not a Roman ImageModel')
                        if (meta.observation.visit_id, meta.instrument.detector, meta.instrument.optical_element
                                ) != (row['visit'], row['detector'], band):
                            raise ValueError('Dataset Q product does not match its selection')
                        wcs = meta.wcs
                        center = np.asarray(wcs.invert(*position[0]))
                        x, y = np.rint(center).astype(int)
                        half = 120
                        region = np.s_[y-half:y+half+1, x-half:x+half+1]
                        pixels = {label: np.array(getattr(model, label)[region]) for label in ('data', 'err', 'dq')}
                        if any(array.shape != (241, 241) for array in pixels.values()):
                            raise ValueError('Dataset Q local PSF patch is incomplete')
                        phot = meta.photometry
                        provenance = dict(row, parent_sha256=parent_sha, cloud_object=cloud, status='verified',
                                          bounds=[int(x-half), int(y-half)],
                                          scene_positions_deg=position.tolist(),
                                          utc=meta.exposure.start_time.to_datetime(timezone=timezone.utc).isoformat(),
                                          pixelarea_steradians=float(phot.pixel_area),
                                          conversion_megajanskys=float(phot.conversion_megajanskys),
                                          conversion_uncertainty=float(phot.conversion_megajanskys_uncertainty),
                                          pipeline_version=str(meta.calibration_software_version))
                        digest = durable_asdf(saved, dict(wcs=wcs, provenance=provenance, **pixels))
                        if sha(saved,retries=5) != digest:
                            raise ValueError('Dataset Q cutout read-back checksum mismatch')
                        rows[band] = dict(provenance, cutout_sha256=digest)
                break
            except (DownloadError, OSError, ValueError) as exc:
                record('q_pixel_attempt', 'succeeded', filter=band, uri=row['uri'], outcome='retryable_failure',
                       error=type(exc).__name__, http_status=getattr(exc, 'status', None))
        rows.setdefault(band, dict(status='transfer_or_array_verification_failed'))
        record('q_pixel_retention', 'succeeded', filter=band, result=rows[band])
        write_json(manifest, rows)


def independent_patch(output, record, acquire_pixels):
    from lmc_transit_readiness import common_bounds

    data = Path('/data')
    dense = data/'roman-dense-lmc'
    manifest = dense/'manifest.json'
    prior = json.loads(manifest.read_text())
    archive = existing_products(data)
    origin = [2610, 1120]
    catalog = output/'fresh_patch_plan.json'
    with datamodels.open(data/archive[REFERENCE_VISIT]['path']) as reference_model:
        reference = reference_model.meta.wcs
        if not acquire_pixels:
            eligible = []
            for row in prior['visits']:
                with asdf.open(dense/row['cutout'],lazy_load=True) as product:
                    candidate = common_bounds(np.array(origin),reference,[product['wcs']],
                                              [{'shape':[4088,4088]}])
                if candidate is not None:
                    eligible.append(row)
            count = 48
            for start in range(len(eligible)-count+1):
                rows = eligible[start:start+count]
                times = np.array([datetime.fromisoformat(row['utc']).timestamp() for row in rows])
                if np.diff(times).max()<=300:
                    break
            else:
                raise ValueError('No independent patch sequence with 48 covered visits and gaps ≤5 min')
            summary = dict(parent_manifest_sha256=sha(manifest),origin=origin,side=1024, available_visits=len(eligible),
                           visits=rows,max_gap_seconds=float(np.diff(times).max()),span_hours=float(np.ptp(times)/3600),
                           stage_free_gib=shutil.disk_usage(output).free/1024**3,minimum_free_gib=6,
                           retained_budget_gib=.75)
            write_json(catalog,summary)
            record('fresh_patch_header_and_storage_screen','succeeded',result={k:v for k,v in summary.items() if k!='visits'})
            return
        plan = json.loads(catalog.read_text())
        if plan['parent_manifest_sha256']!=sha(manifest) or plan['origin']!=origin:
            raise ValueError('Locked independent-patch inputs changed')
        retained = output/'fresh-patch'
        retained.mkdir(exist_ok=True)
        with checkpoint_transaction(output/'progress.sqlite3') as db:
            prior_hashes=dict(db.execute('''SELECT json_extract(details,'$.visit'),
                  json_extract(details,'$.cutout_sha256') FROM events WHERE stage='fresh_patch_readback'
                  AND status='succeeded' ORDER BY id'''))

        def fetch(row):
            if shutil.disk_usage(output).free < 6*1024**3:
                raise OSError('Less than 6 GiB available on project staging volume')
            saved = prepare_visit(row,data,archive,reference,retained,output,{'fresh':origin})
            if sha(retained/saved['cutout'],retries=5) != saved['cutout_sha256']:
                raise ValueError('Independent patch cutout read-back mismatch')
            if prior_hashes.get(saved['visit'],saved['cutout_sha256'])!=saved['cutout_sha256']:
                raise ValueError('Independent patch cutout differs from its durable checkpoint')
            return saved

        rows = []
        with ThreadPoolExecutor(max_workers=2) as pool:
            for offset in range(0,len(plan['visits']),2):
                for saved in pool.map(fetch,plan['visits'][offset:offset+2]):
                    rows.append(saved)
                    record('fresh_patch_readback','succeeded',**saved)
                    print(f"Retained and verified {len(rows)}/{len(plan['visits'])} independent cutouts",flush=True)
        write_json(retained/'manifest.json',dict(visits=rows,reference_visit=REFERENCE_VISIT,
                   index_sha256=prior['index_sha256'],patches={'fresh':origin}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('coverage', 'acquire', 'q-retry', 'fresh-plan', 'fresh-acquire'))
    args = parser.parse_args()
    output = Path('/output')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(output / 'progress.sqlite3', 'lmc_q_' + args.stage) as record:
        with resource_log(output / f'q_{args.stage}_resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'coverage':
                screen(Path('/metadata'), Path('/siaf.xml'), output, record)
            elif args.stage in ('acquire','q-retry'):
                acquire(output, record, retry_fits=args.stage=='q-retry')
            else:
                independent_patch(output,record,args.stage=='fresh-acquire')
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
