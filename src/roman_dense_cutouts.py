"""Stage native-pixel cutouts from a contiguous Roman LMC commissioning sequence."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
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


def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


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


def extract_product(stream, row, reference, output, source):
    stream.seek(0)
    checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
    stream.seek(0)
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
        for name, origin in PATCHES.items():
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
        result = {**row, 'product': filename(row['visit']), 'detector': 'WFI09', 'filter': 'F146',
                  'exposure_seconds': float(model.meta.exposure.effective_exposure_time),
                  'raw_sha256': checksum, 'source': source,
                  'pipeline_version': str(version) if version is not None else None,
                  'crds_context': str(optional_meta(crds, 'context')) if crds is not None else None}
        result['cutout'] = f'{row["visit"]}.asdf'
        tree = {'format': 'roman-native-cutout-v1', 'provenance': result.copy(), 'wcs': wcs,
                'patches': patches}
        result['cutout_sha256'] = durable_asdf(output / result['cutout'], tree)
    return result


def prepare_visit(row, archive, archive_rows, reference, output, work):
    saved = output / f'{row["visit"]}.asdf'
    if saved.is_file():
        with asdf.open(saved, lazy_load=True) as item:
            result = dict(item['provenance'])
            if result['visit'] != row['visit'] or result['utc'] != row['utc'] or set(item['patches']) != set(PATCHES):
                raise ValueError('Existing cutout disagrees with the planned visit')
        return {**result, 'cutout_sha256': sha(saved)}
    cached = archive_rows.get(row['visit'])
    if cached is not None and (archive / cached['path']).is_file():
        with (archive / cached['path']).open('rb') as stream:
            return extract_product(stream, row, reference, output, 'cached_level2')
    for attempt in range(4):
        step = 'resolve archive URL'
        try:
            url, source = cloud_download(filename(row['visit']))
            step = 'stream exposure to workspace scratch'
            # Keep the file open through checksum and ASDF reads. Docker Desktop
            # can make a completed file briefly unavailable by path on this drive.
            with TemporaryFile(dir=work, prefix='roman-full-') as stream:
                stream_product(url, stream)
                step = 'validate exposure and publish cutout'
                return extract_product(stream, row, reference, output, source)
        except (DownloadError, OSError, ValueError) as exc:
            detail = str(exc) if isinstance(exc, (DownloadError, ValueError)) else type(exc).__name__
            if attempt == 3:
                raise RuntimeError(f'{row["visit"]}: {step}: {detail}') from None
            print(f'{row["visit"]}: retry {attempt+1}/3 ({step}: {detail})', flush=True)
            time.sleep(2 ** (attempt + 1))


def acquire(archive, output, work, record, count):
    if shutil.disk_usage(work).free < 6 * 1024**3:
        raise RuntimeError('Less than 6 GiB available for staged Roman exposures and cutouts')
    rows, index_sha = select_sequence(work, count)
    archive_rows = existing_products(archive)
    record('freeze_dense_sequence', 'succeeded', count=count, first=rows[0]['visit'],
           last=rows[-1]['visit'], index_sha256=index_sha, patches=PATCHES)
    write_json(work / 'selection.json', rows)
    output.mkdir(parents=True, exist_ok=True)
    with datamodels.open(archive / archive_rows[REFERENCE_VISIT]['path']) as model:
        reference = model.meta.wcs
    completed = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for offset in range(0, len(rows), 4):
            block = rows[offset:offset+4]
            for result in pool.map(lambda row: prepare_visit(row, archive, archive_rows, reference, output, work),
                                   block):
                completed.append(result)
                record('verify_and_retain_cutout', 'succeeded', **result)
                print(f'{len(completed)}/{count} Roman visits verified', flush=True)
    manifest = {'visits': completed, 'reference_visit': REFERENCE_VISIT,
                'index_sha256': index_sha, 'patches': PATCHES}
    write_json(output / 'manifest.json', manifest)
    record('publish_dense_roman_manifest', 'succeeded', visits=len(completed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=Path('/archive'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--work', type=Path, default=Path('/scratch'))
    parser.add_argument('--count', type=int, default=COUNT)
    args = parser.parse_args()
    if not 4 <= args.count <= COUNT:
        parser.error('--count must be between 4 and 120')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.work / 'acquisition.sqlite3', 'roman_dense_cutouts') as record:
        with resource_log(args.work / 'acquisition_resources.csv', working_set_guard=True) as metrics:
            acquire(args.archive, args.data, args.work, record, args.count)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
