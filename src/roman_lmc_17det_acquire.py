"""Acquire only sealed Roman WFI detector data with S3 identity and disk checks."""

from concurrent.futures import FIRST_EXCEPTION, ThreadPoolExecutor, wait
import json
from pathlib import Path
import os
import re
from tempfile import TemporaryDirectory
from urllib.parse import urljoin, urlsplit

import numpy as np
import requests
from astroquery.mast import MastMissions, conf

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_17det_core import DETECTORS, QUAL, STAGING_CAP_BYTES, tree_bytes
from roman_lmc_discovery_pixels import save_npz
from roman_lmc_microstamps import RemoteObject, YAML_END, atomic_bytes, header_tree
from roman_lmc_microstamps_transport import read_stamps
from roman_pilot import MAST_DOWNLOAD

WORK = Path('/night')
SEARCH_COUNT = 438
HEADER_READ = 131072
HEADER_PREFIX = 65536
HEADER_INCREMENT = 8192
HALF = 16
CHECKPOINT_READ_RETRIES = 8


def stage_directory(detector):
    if detector not in DETECTORS:
        raise ValueError(f'Invalid science detector {detector}')
    root = WORK / 'staging'
    root.mkdir(exist_ok=True)
    if {p.name for p in root.iterdir()} - {detector}:
        raise ValueError('A different detector still occupies staging')
    stage = root / detector
    stage.mkdir(exist_ok=True)
    if stage.is_symlink():
        raise ValueError('Detector staging cannot be a symlink')
    return stage


def require_budget(stage, upcoming=0):
    usage = tree_bytes(stage)
    if usage + upcoming > STAGING_CAP_BYTES:
        raise ValueError(f'{stage.name} stage would exceed the 1 GiB cap')
    return usage


def batch(pool, operation, rows):
    futures = [pool.submit(operation, row) for row in rows]
    done, pending = wait(futures, return_when=FIRST_EXCEPTION)
    if any(future.exception() is not None for future in done):
        for future in pending:
            future.cancel()
        for future in done:
            future.result()
    return [future.result() for future in futures]


def remote_object(session, product, pinned_cloud=None):
    if pinned_cloud is None:
        with session.get(MAST_DOWNLOAD, params={'product_name': product}, headers={'Range': 'bytes=0-0'},
                         allow_redirects=False, stream=True, timeout=(12, 40)) as response:
            redirect = response.headers.get('Location')
            if not response.is_redirect or redirect is None:
                raise RuntimeError(f'MAST retrieve-product returned HTTP {response.status_code} with no S3 redirect for {product}')
            url, cloud = signed_object(urljoin(response.url, redirect))
    else:
        url, cloud = signed_object(f'https://{pinned_cloud}')
        if cloud.rsplit('/',1)[-1] != product or '/roman/public/1018/L2/' not in cloud:
            raise ValueError('Pinned S3 object has an unexpected Dataset M product path')

    def check_length(response, *args, **kwargs):
        if response.status_code == 206:
            span = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', response.headers.get('Content-Range', ''))
            if span is None or response.headers.get('Content-Length') != str(int(span[2])-int(span[1])+1):
                raise ValueError(f'{product} returned inconsistent S3 Content-Length')

    session.hooks['response'].append(check_length)
    return RemoteObject(session, url), product, cloud


def signed_object(url):
    parsed = urlsplit(url)
    if parsed.scheme != 'https' or not (parsed.hostname or '').endswith('.amazonaws.com'):
        raise ValueError('MAST did not return an HTTPS AWS cloud download URL')
    if parsed.port == 443:
        url = parsed._replace(netloc=parsed.hostname).geturl()
    return url, f'{parsed.hostname}{parsed.path}'


def open_named_product(session, product, visit, detector, optical_filter, pinned_cloud=None):
    remote, product, cloud = remote_object(session, product, pinned_cloud)
    try:
        payload = remote.read(0, HEADER_PREFIX)
        while YAML_END.search(payload) is None and len(payload)<HEADER_READ:
            payload += remote.read(len(payload), HEADER_INCREMENT)
        prefix, wcs, identity = header_tree(payload)
    except requests.RequestException as error:
        raise RuntimeError(f'{product} header transport failed ({type(error).__name__})') from None
    if identity != (visit, detector, optical_filter):
        raise ValueError(f'{product} ASDF observation identity changed: {identity}')
    return remote, wcs, prefix, dict(visit=visit, product=product, cloud=cloud, bytes=remote.size,
                                     etag=remote.etag)


def opened_product(session, visit, detector, pinned_cloud=None):
    product = f'r{visit}_0001_{detector.lower()}_f146_cal.asdf'
    return open_named_product(session,product,visit,detector,'F146',pinned_cloud)


def acquisition_checkpoint(path, meta):
    # Docker's external bind mount can take several seconds to expose a rename.
    return dict(meta, path=path.name, sha256=sha(path, retries=CHECKPOINT_READ_RETRIES))


def verified_checkpoint(path, receipt_path, visit):
    if not receipt_path.is_file() and not path.is_file():
        return None
    if not receipt_path.is_file() or not path.is_file():
        raise ValueError(f'Incomplete acquisition checkpoint for {path.name}')
    receipt = json.loads(receipt_path.read_text())
    if (receipt['path'] != path.name or receipt['visit'] != visit
            or sha(path, retries=CHECKPOINT_READ_RETRIES) != receipt['sha256']):
        raise ValueError(f'Acquisition checkpoint changed for {path.name}')
    return receipt


def qualification_product(detector):
    conf.timeout = 40
    mast = MastMissions(mission='roman_wfi')
    products = mast.query_criteria(program=1018, program_category='COM', dataset_category='detector',
                                   visit_id=QUAL, optical_element='F146', detector=detector, limit=10)
    expected = f'r{QUAL}_0001_{detector.lower()}_f146'
    ids = sorted({str(row[mast.get_dataset_kwd()]) for row in products})
    if expected not in ids:
        raise ValueError(f'MAST did not list the exact qualification dataset {expected}: {ids}')
    records = mast.get_product_list([expected])
    exact = [(str(row['filename']), str(row['uri'])) for row in records if str(row['filename']) == expected+'_cal.asdf']
    if len(set(exact)) != 1:
        raise ValueError(f'MAST returned no unique Level 2 qualification product for {expected}')
    return dict(product=exact[0][0], datauri=exact[0][1], datasets=ids)


def qual_acquire(detector, visits, record):
    stage = stage_directory(detector)
    headers = stage / 'headers'
    headers.mkdir(exist_ok=True)
    full = stage / 'qualification.asdf'
    full_receipt = stage / 'qualification_exposure_receipt.json'
    aggregate = stage / 'qualification_receipts.json'
    if aggregate.is_file():
        verified = json.loads(aggregate.read_text())
        if sha(full) != verified['full']['sha256'] or [r['visit'] for r in verified['headers']] != visits:
            raise ValueError('Completed qualification differs from the current search freeze')
        for row in verified['headers']:
            if sha(headers / row['path']) != row['sha256']:
                raise ValueError(f'{row["visit"]} cached qualification header changed')
        record('qualification_inputs_verified', 'succeeded', detector=detector,
               headers=len(visits), staged_bytes=require_budget(stage), reused=True)
        return
    archive_product = qualification_product(detector)
    record('qualification_mast_product', 'succeeded', detector=detector, **archive_product)
    qualification = verified_checkpoint(full, full_receipt, QUAL)
    if qualification is None:
        qualification = download_qualification(full, detector, archive_product['product'])
        write_json(full_receipt, qualification)
    record('qualification_exposure', 'succeeded', detector=detector, **qualification)

    def get_header(visit):
        destination = headers / f'{visit}.asdf'
        receipt_file = headers / f'{visit}.json'
        checkpoint = verified_checkpoint(destination, receipt_file, visit)
        if checkpoint is not None:
            return checkpoint
        with requests.Session() as session:
            _, _, prefix, receipt = opened_product(session, visit, detector)
        atomic_bytes(destination, prefix)
        checkpoint = acquisition_checkpoint(destination, receipt)
        write_json(receipt_file, checkpoint)
        return checkpoint

    receipts = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for start in range(0, len(visits), 32):
            require_budget(stage, 32 * 384 * 1024)
            receipts.extend(batch(pool, get_header, visits[start:start+32]))
            record('search_headers', 'succeeded', detector=detector, verified=len(receipts),
                   staged_bytes=require_budget(stage))
    write_json(stage / 'qualification_receipts.json', dict(full=qualification, headers=receipts))
    record('qualification_inputs_verified', 'succeeded', detector=detector,
           headers=len(receipts), staged_bytes=require_budget(stage))


def download_qualification(full, detector, product):
    with requests.Session() as session:
        remote, _, _, identity = opened_product(session, QUAL, detector)
        if identity['product'] != product:
            raise ValueError('Cloud lookup product differs from the cataloged qualification product')
        require_budget(full.parent, remote.size)
        with TemporaryDirectory(dir=full.parent, prefix='.qualification-') as scratch:
            temporary = Path(scratch) / full.name
            with temporary.open('wb') as file:
                for offset in range(0, remote.size, 8 * 1024**2):
                    try:
                        file.write(remote.read(offset, min(8 * 1024**2, remote.size-offset)))
                    except requests.RequestException as error:
                        raise RuntimeError(f'{product} range transport failed ({type(error).__name__})') from None
                file.flush()
                os.fsync(file.fileno())
            if temporary.stat().st_size != remote.size:
                raise ValueError('Qualification download differs from S3 extent')
            temporary.replace(full)
    return acquisition_checkpoint(full, identity)


def det_acquire(detector, visits, record):
    stage = stage_directory(detector)
    cohort = json.loads((stage / 'cohort_freeze.json').read_text())
    qualification = stage / 'qualification_receipts.json'
    if cohort['qualification_receipts_sha256'] != sha(qualification) or cohort['visits'] != visits:
        raise ValueError('Cohort freeze differs from the verified qualification files or search clock')
    sealed = json.loads(qualification.read_text())
    stars = [*cohort['targets'], *cohort['psf_stars']]
    if not stars:
        write_json(stage/'search_receipts.json',dict(cohort_sha256=sha(stage/'cohort_freeze.json'),
                   packs=[],staged_bytes=require_budget(stage)))
        record('native_search_packs','succeeded',detector=detector,packs=0,reason='empty_qualification_cohort')
        return
    sky = [np.asarray(row['sky_deg']) for row in stars]
    breaks = np.cumsum([len(scene) for scene in sky])[:-1]
    world = np.concatenate(sky)
    if [row['visit'] for row in sealed['headers']] != visits:
        raise ValueError('Qualification headers do not match the search clock')
    packs = stage / 'packs'
    packs.mkdir(exist_ok=True)
    receipts = []

    def acquire(row):
        saved = stage / 'headers' / row['path']
        if sha(saved) != row['sha256']:
            raise ValueError(f'{row["visit"]} calibrated WCS header digest changed')
        path = packs / f'{row["visit"]}.npz'
        receipt_file = packs / f'{row["visit"]}.json'
        checkpoint = verified_checkpoint(path, receipt_file, row['visit'])
        if checkpoint is not None:
            if (checkpoint['etag'],checkpoint['bytes'],checkpoint['cloud']) != (row['etag'],row['bytes'],row['cloud']):
                raise ValueError(f'{row["visit"]} staged pack belongs to a different S3 object')
            return checkpoint
        public = '/roman/public/1018/L2/' in row['cloud']
        with requests.Session() as session:
            remote, wcs, prefix, identity = opened_product(
                session, row['visit'], detector, row['cloud'] if public else None)
            if (row['etag'], row['bytes'], row['cloud'], saved.read_bytes()) != (
                    identity['etag'], identity['bytes'], identity['cloud'], prefix):
                raise ValueError(f'{row["visit"]} pinned S3 object or WCS changed')
            scene = np.asarray(wcs.invert(*world.T, with_bounding_box=False)).T
            if not np.isfinite(scene).all():
                raise ValueError(f'{row["visit"]} produced a nonfinite inverse WCS')
            target = np.array([coords[0] for coords in np.split(scene, breaks)])
            if not ((target >= 650) & (target <= 3450)).all():
                raise ValueError(f'{row["visit"]} WCS drift exceeds the sealed footprint')
            origins = np.rint(target).astype(int) - HALF
            bounds = [(*p, *(p+2*HALF+1)) for p in origins]
            data = read_stamps(prefix, remote.read, remote.size, bounds, read_ahead=1024**2)
        save_npz(path, origins=origins, projected_scene=scene, **data)
        checkpoint = acquisition_checkpoint(path, dict(identity, transferred=remote.transferred))
        write_json(receipt_file, checkpoint)
        return checkpoint

    with ThreadPoolExecutor(max_workers=6) as pool:
        for i in range(0, SEARCH_COUNT, 16):
            # Reserve enough room for a full uncompressed batch plus ample ZIP metadata.
            require_budget(stage, 16*len(stars)*33**2*12 + 1024**2)
            signed = [row['visit'] for row in sealed['headers'][i:i+16] if '/roman/public/1018/L2/' not in row['cloud']]
            if signed:
                record('pinned_mast_signed_route', 'started', detector=detector, visits=signed)
            receipts.extend(batch(pool, acquire, sealed['headers'][i:i+16]))
            record('native_search_packs', 'succeeded', detector=detector, packs=len(receipts),
                   staged_bytes=require_budget(stage))
    write_json(stage / 'search_receipts.json', dict(cohort_sha256=sha(stage / 'cohort_freeze.json'),
                                                   packs=receipts, staged_bytes=require_budget(stage)))
