"""Select and verify six unused WFI09/F146 visits from each LMC block."""

import argparse
import csv
import io
import json
import signal
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from expanded_sample import download_visit, filename, stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_pilot import PRODUCTS


PER_BLOCK = 6


def select(config, previous):
    with urlopen(config['visit_list'], timeout=30) as response:
        candidates = [r for r in csv.DictReader(io.TextIOWrapper(response))
                      if r['visit_id'].startswith('01018') and r['filters'] == 'F146×1'
                      and r['exposure_type'] == 'WFI_IMAGE']
    by_time = sorted((datetime.fromisoformat(r['start_utc']).timestamp(), r['visit_id'], r['start_utc'])
                     for r in candidates)
    breaks = np.flatnonzero(np.diff([t for t, *_ in by_time]) > 6*3600) + 1
    if len(breaks) != 1:
        raise ValueError('Expected two separated LMC blocks in the official dataset M visit list')
    used = {row['visit'] for row in previous}
    rows = []
    for block, visits in enumerate((by_time[:breaks[0]], by_time[breaks[0]:]), 1):
        archived = np.array([datetime.fromisoformat(r['utc']).timestamp()
                             for r in previous if r['block'] == block])
        edges = np.linspace(visits[0][0], visits[-1][0], PER_BLOCK+1)
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            available = [item for item in visits if lo <= item[0] < hi and item[1] not in used]
            def spacing(item):
                return float(np.min(np.abs(item[0]-archived)))
            time, visit, utc = max(available, key=lambda row: (spacing(row), -abs(row[0]-(lo+hi)/2)))
            rows.append({'visit': visit, 'utc': utc, 'block': block, 'original': False,
                         'nearest_archived_seconds': spacing((time, visit, utc)),
                         'path': f'lmc-holdout/{filename(visit)}'})
    return rows


def validate_selection(rows, previous):
    used = {r['visit'] for r in previous}
    if (len(used) != 33 or len(rows) != 2*PER_BLOCK or len({r['visit'] for r in rows}) != len(rows)
            or any(r['visit'] in used or r['original'] or r['path'] != f'lmc-holdout/{filename(r["visit"])}'
                   for r in rows)
            or any(sum(row['block'] == b for row in rows) != PER_BLOCK for b in (1, 2))):
        raise ValueError('Expected six unused visits in each block, separate from the original 33')


def run(data, output, record):
    target = data/'lmc-holdout'
    target.mkdir(parents=True, exist_ok=True)
    previous = json.loads((data/'lmc-sample/manifest.json').read_text())
    selection = output/'selection.json'
    config = json.loads(PRODUCTS.read_text())
    record('select_visits', 'started', archive_size=len(previous), visit_list=config['visit_list'])
    rows = json.loads(selection.read_text()) if selection.exists() else select(config, previous)
    validate_selection(rows, previous)
    write_json(selection, rows)
    record('select_visits', 'succeeded', visits=rows)
    lock = threading.Lock()
    results = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        work = {}
        for row in rows:
            record('product', 'started', visit=row['visit'], block=row['block'])
            work[pool.submit(download_visit, data, row, lock)] = row
        for future in as_completed(work):
            row = work[future]
            try:
                item = {**row, **future.result()}
            except Exception as error:
                record('product', 'failed', visit=row['visit'], error=str(error)[:350])
                print(f'{row["visit"]}: {error}', flush=True)
            else:
                results.append(item)
                record('product', 'succeeded', **item)
                print(f'{len(results)}/{len(rows)} verified, {row["visit"]}', flush=True)
    results.sort(key=lambda row: row['utc'])
    write_json(output/'downloaded.json', results)
    if len(results) != len(rows):
        raise RuntimeError(f'Only {len(results)}/{len(rows)} selected products verified')
    write_json(target/'manifest.json', results)
    record('publish_manifest', 'succeeded', visits=len(results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output/'progress.sqlite3', 'download_lmc_holdout') as record:
        with resource_log(args.output/'download_resources.csv', working_set_guard=True) as metrics:
            run(args.data, args.output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
