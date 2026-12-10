"""Verify a denser WFI14/F146 archive sample on the existing outer M13 patch."""

import argparse
import hashlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import json
import sys
import tarfile
from io import BytesIO
from pathlib import Path
import signal
from tempfile import gettempdir
from threading import Lock
from time import sleep
from urllib.request import urlopen

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import publish, stop, write_json
from m13_known_variables import digest
from m13_sample import EPOCH, fetch
from m13_sparse_patch import patch_bounds
from progress import progress_run
from real_photometry import resource_log
from roman_pilot import cloud_download, copy_product

VISIT = '0105502001001012001'
ORIGIN = np.array([3104, 224])
REFERENCE = f'{VISIT}_0035'
SAMPLES = tuple(range(4, 82, 7))
SPREAD_VISITS = tuple(f'01055020010010{number:02d}001' for number in (8, 9, 10, 11, 13, 14, 15))
SPREAD_SAMPLES = (12, 32, 54, 78)


def selection(spread):
    directory = 'm13-cadence-spread' if spread else 'm13-cadence-probe'
    for visit in SPREAD_VISITS if spread else (VISIT,):
        for exposure in SPREAD_SAMPLES if spread else SAMPLES:
            uid = f'{visit}_{exposure:04d}'
            yield {'visit': visit, 'exposure': exposure, 'uid': uid, 'epoch': EPOCH,
                   'detector': 'WFI14', 'path': f'{directory}/r{uid}_wfi14_f146_cal.asdf'}


def read_archive_product(name):
    url, cloud_object = cloud_download(name)
    with urlopen(url, timeout=60) as response:
        size = int(response.headers['Content-Length'])
        if not 0 < size < 300_000_000:
            raise ValueError('Unexpected archive product size')
        payload = response.read()
    if len(payload) != size or not payload.startswith(b'#ASDF'):
        raise ValueError('Unexpected archive product header or incomplete transfer')
    return payload, cloud_object


def stream_products(data, record):
    """Stream up to three parallel archive reads into the host scratch directory."""
    missing = [row for row in selection(True) if not (data/row['path']).is_file()]
    record('plan_archive_stream', 'succeeded', requested=len(missing), exposures=[r['uid'] for r in missing])
    failed = []
    with (tarfile.open(fileobj=sys.stdout.buffer, mode='w|', bufsize=1024*1024) as archive,
          ThreadPoolExecutor(max_workers=3) as pool):
        archive.copybufsize = 1024*1024
        for start in range(0, len(missing), 3):
            jobs = {}
            for row in missing[start:start+3]:
                name = Path(row['path']).name
                record('stream_product', 'started', exposure=row['uid'])
                jobs[pool.submit(read_archive_product, name)] = (row['uid'], name)
            for job in as_completed(jobs):
                uid, name = jobs.pop(job)
                try:
                    payload, cloud_object = job.result()
                    entry = tarfile.TarInfo(name)
                    entry.size = len(payload)
                    archive.addfile(entry, BytesIO(payload))
                except Exception as error:
                    # Do not persist signed archive URLs in SQLite.
                    record('stream_product', 'failed', exposure=uid, error_type=type(error).__name__)
                    failed.append(uid)
                else:
                    record('stream_product', 'succeeded', exposure=uid, bytes=entry.size,
                           sha256=hashlib.sha256(payload).hexdigest(), cloud_object=cloud_object)
                    del payload
    if failed:
        raise RuntimeError(f'Could not stream {len(failed)} selected archive products')


def verify_footprint(path, ref):
    with datamodels.open(path) as model:
        bounds = patch_bounds(ORIGIN, ref, [model.meta.wcs], [model.data.shape[::-1]])
    if bounds is None:
        raise ValueError('Original outer patch does not fit on the detector')
    return list(bounds[0])


def download_or_verify(data, row, lock, ref):
    path = data / row['path']
    if path.exists() or row['original']:
        item = fetch(data, row, lock)
        with lock:
            bounds = verify_footprint(path, ref)
        return {**item, 'patch_bounds': bounds}
    scratch = Path(gettempdir()) / 'cadence-products'
    scratch.mkdir(exist_ok=True)
    staged = scratch / path.name
    url, cloud_object = cloud_download(path.name)
    copy_product(url, staged)
    # External mounts can delay visibility of a completed file. Verify the
    # footprint on the staged file and publish only after both checks pass.
    for delay in (0.25, 0.5, 1., 2., 4.):
        try:
            item = fetch(scratch, {**row, 'path': staged.name, 'original': True}, lock)
            with lock:
                bounds = verify_footprint(staged, ref)
                publish(staged, path)
            staged.unlink(missing_ok=True)
            return {**item, 'path': row['path'], 'file': path.name, 'original': False,
                    'cloud_object': cloud_object, 'patch_bounds': bounds}
        except FileNotFoundError:
            sleep(delay)
    raise FileNotFoundError(f'Could not reopen staged exposure {row["uid"]}')


def run(data, out, record, verify_only, spread):
    manifest = data/'m13-f146/manifest.json'
    originals = json.loads(manifest.read_text())
    reference = next(row for row in originals if row['uid'] == REFERENCE)
    used = {row['uid'] for row in originals}
    rows = [{**row, 'original': verify_only} for row in selection(spread)]
    if used & {row['uid'] for row in rows}:
        raise ValueError('The archive selection must exclude all original exposures')
    if not verify_only:
        (data / ('m13-cadence-spread' if spread else 'm13-cadence-probe')).mkdir(exist_ok=True)
    record('select_probe', 'succeeded', reference=REFERENCE, original_manifest_sha256=digest(manifest),
           exposures=[r['uid'] for r in rows], verify_only=verify_only)
    with datamodels.open(data/reference['path']) as model:
        ref = model.meta.wcs
    lock = Lock()
    measured = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {}
        for row in rows:
            record('archive_product', 'started', exposure=row['uid'])
            jobs[pool.submit(download_or_verify, data, row, lock, ref)] = row
        for job in as_completed(jobs):
            row = jobs[job]
            try:
                item = job.result()
            except Exception as error:
                record('archive_product', 'failed', exposure=row['uid'], error=str(error)[:300])
            else:
                measured.append(item)
                record('archive_product', 'succeeded', **item)
                print(f'{len(measured)}/{len(rows)} denser M13 exposures verified', flush=True)
    measured.sort(key=lambda row: row['utc'])
    result = {'reference': REFERENCE, 'origin_xy': ORIGIN.tolist(), 'requested': len(rows),
              'verified': len(measured), 'exposures': measured}
    if len(measured) > 1:
        times = [datetime.fromisoformat(r['utc']).timestamp() for r in measured]
        result['median_cadence_minutes'] = float(np.median(np.diff(times))/60)
        result['span_minutes'] = (times[-1]-times[0])/60
        result['total_file_bytes'] = sum((data/r['path']).stat().st_size for r in measured)
    write_json(out/'archive_probe.json', result)
    if len(measured) != len(rows):
        raise RuntimeError('Some requested exposures failed download or footprint verification')
    record('write_cadence_probe', 'succeeded', exposures=len(measured),
           median_cadence_minutes=result['median_cadence_minutes'], span_minutes=result['span_minutes'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--verify-only', action='store_true')
    parser.add_argument('--spread', action='store_true', help='Four exposures from each of the seven other visits')
    parser.add_argument('--stream', action='store_true', help='Stream the spread sample as a tar archive on stdout')
    args = parser.parse_args()
    if args.stream and (not args.spread or args.verify_only):
        parser.error('--stream requires --spread and cannot be combined with --verify-only')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'm13_denser_archive_probe') as record:
        with resource_log(args.output/'resources.csv', working_set_guard=True) as metrics:
            if args.stream:
                stream_products(args.data, record)
            else:
                run(args.data, args.output, record, args.verify_only, args.spread)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
