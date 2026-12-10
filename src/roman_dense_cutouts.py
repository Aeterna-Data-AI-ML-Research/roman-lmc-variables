"""Stage native-pixel cutouts from a contiguous Roman LMC commissioning sequence."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import signal
from tempfile import TemporaryFile, mkstemp
import time
from urllib.request import urlopen

import asdf
import numpy as np
from roman_datamodels import datamodels

from expanded_photometry import REFERENCE_VISIT
from expanded_sample import filename, stop, write_json
from lmc_transit_readiness import common_bounds
from progress import progress_run
from real_photometry import resource_log
from roman_pilot import DownloadError, PRODUCTS, cloud_download, stream_product


PATCHES = {'development': (224, 2304), 'holdout': (1088, 512)}
COUNT = 120


def sha(path, *, retries=0):
    for attempt in range(retries + 1):
        try:
            with path.open('rb') as handle:
                return hashlib.file_digest(handle, 'sha256').hexdigest()
        except FileNotFoundError:
            if attempt == retries:
                raise
            time.sleep(.2 * 2**attempt)


def existing_products(archive):
    rows = []
    for name in ('lmc-sample', 'lmc-holdout'):
        rows.extend(json.loads((archive / name / 'manifest.json').read_text()))
    return {row['visit']: row for row in rows}


def durable_asdf(path, tree):
    descriptor, name = mkstemp(dir=path.parent, prefix='.cutout-', suffix='.part')
    staging = Path(name)
    try:
        with os.fdopen(descriptor, 'w+b') as stream, asdf.AsdfFile(tree) as output:
            output.write_to(stream)
            stream.flush()
            os.fsync(stream.fileno())
            stream.seek(0)
            value = hashlib.file_digest(stream, 'sha256').hexdigest()
        staging.replace(path)
        return value
    finally:
        staging.unlink(missing_ok=True)


def select_sequence(work, count):
    index = work / 'visits_M.csv'
    if not index.is_file():
        url = json.loads(PRODUCTS.read_text())['visit_list']
        with urlopen(url, timeout=30) as response:
            raw = response.read(2_000_000)
        index.write_bytes(raw)
    else:
        raw = index.read_bytes()
    candidates = [{'visit': r['visit_id'], 'utc': r['start_utc'], 'block': 2}
                  for r in csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))
                  if r['visit_id'].startswith('01018') and r['filters'] == 'F146×1'
                  and r['exposure_type'] == 'WFI_IMAGE']
    candidates.sort(key=lambda r: r['utc'])
    clock = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in candidates])
    breaks = np.flatnonzero(np.diff(clock) > 6*3600)
    if len(breaks) != 1 or len(candidates) - breaks[0] - 1 < count:
        raise ValueError('Official index does not contain the expected later LMC block')
    start = int(breaks[0]) + 1
    center = (clock[start] + clock[-1])/2
    options = [(int(np.ceil(np.max(np.diff(clock[i:i+count])))),
                abs((clock[i]+clock[i+count-1])/2-center), i)
               for i in range(start, len(clock)-count+1)]
    largest_gap, _, sequence = min(options)
    if largest_gap > 300:
        raise ValueError(f'No contiguous {count}-visit interval has gaps of five minutes or less')
    return candidates[sequence:sequence+count], hashlib.sha256(raw).hexdigest()


def optional_meta(item, key):
    try:
        return item[key]
    except (KeyError, TypeError, AttributeError):
        return None


def extract_product(stream, row, reference, output, source, patch_origins=PATCHES):
    stream.seek(0)
    checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
    stream.seek(0)
    if row.get('raw_sha256', checksum) != checksum:
        raise ValueError('Level 2 source checksum differs from the locked manifest')
    with datamodels.open(stream) as model:
        if not isinstance(model, datamodels.ImageModel):
            raise ValueError('Expected an ImageModel')
        instrument = model.meta.instrument
        if (instrument.detector, instrument.optical_element, model.meta.observation.visit_id) != (
                'WFI09', 'F146', row['visit']):
            raise ValueError('Product metadata does not match the authorized selection')
        if model.data.shape != model.err.shape or model.data.shape != model.dq.shape:
            raise ValueError('Level 2 data, uncertainty, and quality arrays differ in shape')
        patches = {}
        wcs = model.meta.wcs
        for name, origin in patch_origins.items():
            bounds = common_bounds(np.array(origin), reference, [wcs], [{'shape': list(model.data.shape)}])
            if bounds is None:
                raise ValueError(f'Common {name} field runs outside detector coverage')
            left, bottom, right, top = bounds[0]
            region = np.s_[bottom:top, left:right]
            image = np.array(model.data[region], dtype=np.float32)
            error = np.array(model.err[region], dtype=np.float32)
            dq = np.array(model.dq[region], dtype=np.uint32)
            good = (dq == 0) & np.isfinite(image) & np.isfinite(error) & (error > 0)
            if not np.any(good):
                raise ValueError(f'No usable pixels in {name} cutout')
            patches[name] = {'bounds': list(bounds[0]), 'data': image, 'err': error, 'dq': dq}
        version = optional_meta(model.meta, 'calibration_software_version')
        if version is None:
            version = optional_meta(model.meta, 'calibration_software')
        refs = optional_meta(model.meta, 'ref_file')
        crds = optional_meta(refs, 'crds')
        result = {**{k:row[k] for k in ('visit','utc','block')},
                  'product': filename(row['visit']), 'detector': 'WFI09', 'filter': 'F146',
                  'exposure_seconds': float(model.meta.exposure.effective_exposure_time),
                  'raw_sha256': checksum, 'source': source,
                  'pipeline_version': str(version) if version is not None else None,
                  'crds_context': str(optional_meta(crds, 'context')) if crds is not None else None}
        result['cutout'] = f'{row["visit"]}.asdf'
        tree = {'format': 'roman-native-cutout-v1', 'provenance': result.copy(), 'wcs': wcs,
                'patches': patches}
        result['cutout_sha256'] = durable_asdf(output / result['cutout'], tree)
    return result


def prepare_visit(row, archive, archive_rows, reference, output, work, patch_origins=PATCHES):
    saved = output / f'{row["visit"]}.asdf'
    if saved.is_file():
        with asdf.open(saved, lazy_load=True) as item:
            result = dict(item['provenance'])
            if (result['visit'] != row['visit'] or result['utc'] != row['utc']
                    or result['raw_sha256'] != row.get('raw_sha256',result['raw_sha256'])
                    or set(item['patches']) != set(patch_origins)):
                raise ValueError('Existing cutout disagrees with the planned visit')
        return {**result, 'cutout_sha256': sha(saved)}
    cached = archive_rows.get(row['visit'])
    if cached is not None and (archive / cached['path']).is_file():
        with (archive / cached['path']).open('rb') as stream:
            return extract_product(stream, row, reference, output, 'cached_level2', patch_origins)
    for attempt in range(4):
        step = 'resolve archive URL'
        try:
            url, source = cloud_download(filename(row['visit']))
            step = 'stream exposure to temporary buffer'
            # Keep the file open through checksum and ASDF reads. Docker Desktop
            # can make a completed file briefly unavailable by path on this drive.
            with TemporaryFile(dir=work, prefix='roman-full-') as stream:
                stream_product(url, stream)
                step = 'validate exposure and publish cutout'
                return extract_product(stream, row, reference, output, source, patch_origins)
        except (DownloadError, OSError, ValueError) as exc:
            detail = str(exc) if isinstance(exc, (DownloadError, ValueError)) else type(exc).__name__
            if attempt == 3:
                raise RuntimeError(f'{row["visit"]}: {step}: {detail}') from None
            print(f'{row["visit"]}: retry {attempt+1}/3 ({step}: {detail})', flush=True)
            time.sleep(2 ** (attempt + 1))


def acquire(archive, output, work, record, count, *, locked_manifest=None, patch_origins=PATCHES,
            download_buffer=None):
    if shutil.disk_usage(work).free < 6 * 1024**3:
        raise RuntimeError('Less than 6 GiB available for staged Roman exposures and cutouts')
    if locked_manifest is None:
        rows, index_sha = select_sequence(work, count)
    else:
        selection = json.loads(locked_manifest.read_text())
        if selection['reference_visit'] != REFERENCE_VISIT or len(selection['visits']) < count:
            raise ValueError('Parent manifest cannot supply the locked visit sequence')
        rows, index_sha = selection['visits'][:count], selection['index_sha256']
    archive_rows = existing_products(archive)
    record('freeze_dense_sequence', 'succeeded', count=count, first=rows[0]['visit'],
           last=rows[-1]['visit'], index_sha256=index_sha, patches=patch_origins)
    write_json(work / 'selection.json', rows)
    output.mkdir(parents=True, exist_ok=True)
    with datamodels.open(archive / archive_rows[REFERENCE_VISIT]['path']) as model:
        reference = model.meta.wcs
    completed = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        for offset in range(0, len(rows), 4):
            block = rows[offset:offset+4]
            pending = {pool.submit(prepare_visit, row, archive, archive_rows, reference, output,
                                   download_buffer or work,
                                   patch_origins): row
                       for row in block}
            failures = []
            for future in as_completed(pending):
                try:
                    result = future.result()
                except (RuntimeError, ValueError, OSError) as error:
                    visit = pending[future]['visit']
                    record('verify_and_retain_cutout', 'failed', visit=visit, error_type=type(error).__name__)
                    failures.append(error)
                else:
                    completed[result['visit']] = result
                    record('verify_and_retain_cutout', 'succeeded', **result)
                    print(f'{len(completed)}/{count} Roman visits verified', flush=True)
            if failures:
                raise RuntimeError(f'{len(failures)} Roman visit(s) failed in the current group') from failures[0]
    manifest = {'visits': [completed[row['visit']] for row in rows], 'reference_visit': REFERENCE_VISIT,
                'index_sha256': index_sha, 'patches': patch_origins}
    write_json(output / 'manifest.json', manifest)
    record('publish_dense_roman_manifest', 'succeeded', visits=len(completed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=Path('/archive'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--work', type=Path, default=Path('/scratch'))
    parser.add_argument('--count', type=int, default=COUNT)
    parser.add_argument('--locked-manifest',type=Path)
    parser.add_argument('--fresh-origin',type=int,nargs=2,metavar=('X','Y'))
    parser.add_argument('--download-buffer',type=Path,help='Existing directory for temporary full-frame downloads')
    args = parser.parse_args()
    if not 4 <= args.count <= COUNT:
        parser.error('--count must be between 4 and 120')
    if args.fresh_origin is not None and (args.locked_manifest is None or min(args.fresh_origin) < 0):
        parser.error('--fresh-origin needs a parent manifest and nonnegative detector coordinates')
    if args.download_buffer is not None and not args.download_buffer.is_dir():
        parser.error('--download-buffer must be a mounted directory')
    patch_origins = {'precision_fresh':args.fresh_origin} if args.fresh_origin is not None else PATCHES
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.work / 'acquisition.sqlite3', 'roman_dense_cutouts') as record:
        with resource_log(args.work / 'acquisition_resources.csv', working_set_guard=True) as metrics:
            acquire(args.archive, args.data, args.work, record, args.count,
                    locked_manifest=args.locked_manifest,patch_origins=patch_origins,
                    download_buffer=args.download_buffer)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
