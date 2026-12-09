"""Select and retrieve 15 additional Roman WFI09 exposures per observing block."""

import argparse
import csv
import io
import json
import os
import shutil
import signal
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from urllib.request import urlopen

import numpy as np

from progress import progress_run
from real_photometry import resource_log
from roman_pilot import PRODUCTS, DownloadError, cloud_download, copy_product, inspect


NEW_PER_BLOCK = 15
DOWNLOAD_WORKERS = 3


def write_json(path, data):
    with TemporaryDirectory(dir=path.parent, prefix='.manifest-') as directory:
        staged = Path(directory) / path.name
        staged.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
        staged.replace(path)


def filename(visit):
    return f'r{visit}_0001_wfi09_f146_cal.asdf'


def select_visits(config):
    with urlopen(config['visit_list'], timeout=25) as response:
        rows = list(csv.DictReader(io.TextIOWrapper(response)))
    rows = [row for row in rows if row['visit_id'].startswith('01018')
            and row['filters'] == 'F146×1' and row['exposure_type'] == 'WFI_IMAGE']
    rows.sort(key=lambda row: row['start_utc'])
    blocks = [[]]
    for row in rows:
        stamp = datetime.fromisoformat(row['start_utc']).timestamp()
        if blocks[-1] and stamp - blocks[-1][-1][0] > 6 * 3600:
            blocks.append([])
        blocks[-1].append((stamp, row))
    if len(blocks) != 2 or any(len(block) < NEW_PER_BLOCK for block in blocks):
        raise ValueError('Expected two substantially separated F146 observing blocks')

    rng = np.random.default_rng(1018)
    result = []
    pilots = set(config['visits'])
    for number, block in enumerate(blocks, start=1):
        available = [(time, row) for time, row in block if row['visit_id'] not in pilots]
        times = np.array([time for time, _ in available])
        slots = np.linspace(times[0], times[-1], NEW_PER_BLOCK)
        # Keep endpoints. Perturb interior slots within a fraction of their spacing to avoid
        # deliberately constructing a second nearly uniform cadence from the dense visit list.
        slots[1:-1] += rng.uniform(-0.28, 0.28, len(slots) - 2) * (slots[1] - slots[0])
        indexes = [int(np.argmin(np.abs(times - slot))) for slot in slots]
        if len(set(indexes)) != NEW_PER_BLOCK:
            raise ValueError('One visit was selected for more than one slot')
        for row in [available[i][1] for i in indexes] + [row for _, row in block if row['visit_id'] in pilots]:
            visit = row['visit_id']
            original = visit in pilots
            result.append({'visit': visit, 'utc': row['start_utc'], 'block': number, 'original': original,
                           'path': filename(visit) if original else f'lmc-sample/{filename(visit)}'})
    if sum(row['original'] for row in result) != len(pilots) or len(result) != 33:
        raise ValueError('Selection must contain 30 new and exactly three original visits')
    return sorted(result, key=lambda row: row['utc'])


def download_visit(data, row, validation_lock, *, detector='WFI09', optical_filter='F146',
                   verifier=inspect):
    path = data / row['path']
    if path.exists():
        with validation_lock:
            return verifier(path, detector, optical_filter, row['visit'])
    if row['original']:
        raise FileNotFoundError(f'Original product is missing: {path.name}')

    for attempt in range(3):
        try:
            # The external Docker mount can lose handles on long-lived transient files.
            # Transfer and validate on the container filesystem first, then publish under lock.
            with TemporaryDirectory(prefix='roman-download-') as directory:
                staged = Path(directory) / path.name
                url, object_path = cloud_download(path.name)
                copy_product(url, staged)
                with validation_lock:
                    result = verifier(staged, detector, optical_filter, row['visit'])
                    publish(staged, path)
                return {'cloud_object': object_path, 'attempt': attempt + 1, **result}
        except DownloadError as exc:
            if attempt == 2 or exc.status == 404:
                raise
            print(f'{path.name}: HTTP {exc.status}; refreshing the MAST S3 link', file=sys.stderr)
        except (OSError, ValueError) as exc:
            if attempt == 2:
                raise RuntimeError(f'{path.name}: transfer or validation failed ({type(exc).__name__})') from None
            print(f'{path.name}: retrying {type(exc).__name__}', file=sys.stderr)
        time.sleep(1 + attempt)


def publish(staged, path):
    with NamedTemporaryFile(dir=path.parent, prefix='.roman-', suffix='.part', delete=False) as stream:
        local = Path(stream.name)
        try:
            with staged.open('rb') as original:
                shutil.copyfileobj(original, stream, length=1024 * 1024)
            stream.flush()
            os.fsync(stream.fileno())
            local.replace(path)
        finally:
            local.unlink(missing_ok=True)


def get_samples(data, output, record):
    target = data / 'lmc-sample'
    target.mkdir(parents=True, exist_ok=True)
    selection_path = target / 'selection.json'
    record('select_visits', 'started')
    config = json.loads(PRODUCTS.read_text())
    if selection_path.exists():
        selection = json.loads(selection_path.read_text())
    else:
        selection = select_visits(config)
        write_json(selection_path, selection)
    if (len(selection) != 33 or len({row['visit'] for row in selection}) != 33
            or {row['visit'] for row in selection if row['original']} != set(config['visits'])
            or any(sum(row['block'] == b and not row['original'] for row in selection) != 15 for b in (1, 2))):
        raise ValueError('Selection does not describe the authorized 30 additional WFI09 visits')
    record('select_visits', 'succeeded', visits=selection)
    validation_lock = threading.Lock()
    manifest = []
    failed = False
    with ThreadPoolExecutor(max_workers=DOWNLOAD_WORKERS) as executor:
        work = {}
        for row in selection:
            record('product', 'started', visit=row['visit'], block=row['block'], path=row['path'])
            work[executor.submit(download_visit, data, row, validation_lock)] = row
        for future in as_completed(work):
            row = work[future]
            try:
                result = future.result()
            except Exception as exc:
                print(f'{row["visit"]}: {type(exc).__name__}: {exc}', file=sys.stderr)
                record('product', 'failed', visit=row['visit'], message=str(exc)[:350])
                failed = True
            else:
                details = {**row, **result}
                manifest.append(details)
                record('product', 'succeeded', **details)
                print(f'{len(manifest)}/33 verified, visit {row["visit"]}', flush=True)

    manifest.sort(key=lambda row: row['utc'])
    write_json(output / 'downloaded.json', manifest)
    if failed:
        raise RuntimeError(f'The sample is incomplete: {len(manifest)}/33 files verified')
    write_json(target / 'manifest.json', manifest)
    record('write_manifest', 'succeeded', products=len(manifest), additional=30)


def stop(*_):
    raise InterruptedError('Sample processing was stopped')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', 'download_30') as record:
        record('resource_monitor', 'started')
        with resource_log(args.output / 'download_resources.csv') as resources:
            get_samples(args.data, args.output, record)
        record('resource_monitor', 'succeeded', **resources)


if __name__ == '__main__':
    main()
