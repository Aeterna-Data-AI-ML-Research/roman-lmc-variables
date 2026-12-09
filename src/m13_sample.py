"""Select and download 12 Level 2 detector files from one M13 epoch."""

import argparse
import csv
import io
import json
import signal
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import timezone
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from roman_datamodels import datamodels

from expanded_sample import download_visit, stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_pilot import inspect


VISIT_LIST = 'https://roman-docs.stsci.edu/files/278176941/278176951/1/1796739031734/visits_L.csv'
EPOCH = 'CAR-912.2'
N_EXPOSURES = 12
M13 = (250.423475, 36.461319)


def plan(output, detector):
    cache = output/'visits_L.csv'
    if not cache.exists():
        with urlopen(VISIT_LIST, timeout=30) as response:
            content = response.read()
        cache.write_bytes(content)
    rows = sorted((r for r in csv.DictReader(io.StringIO(cache.read_text()))
                   if r['car_execution'] == EPOCH and r['visit_id'].startswith('01055')
                   and r['exposure_type'] == 'WFI_IMAGE' and r['filters'] == 'F146×91'),
                  key=lambda r:r['start_utc'])
    if len(rows)!=8:
        raise ValueError('Unexpected listing of the undithered M13 sequence')
    eligible = [(row,exposure) for row in rows for exposure in range(3,92)]
    chosen = []
    for index in np.round(np.linspace(0,len(eligible)-1,N_EXPOSURES)).astype(int):
        row,exposure = eligible[index]
        visit = row['visit_id']
        basename = f'r{visit}_{exposure:04d}_{detector.lower()}_f146_cal.asdf'
        chosen.append({'visit':visit,'exposure':exposure,'uid':f'{visit}_{exposure:04d}',
                       'epoch':EPOCH,'detector':detector,'original':False,
                       'path':f'm13-f146/{basename}'})
    return chosen


def check_manifest(rows, detector):
    keys = {row['uid'] for row in rows}
    if len(rows)!=N_EXPOSURES or len(keys)!=N_EXPOSURES or any(
            row['epoch']!=EPOCH or row['detector']!=detector or not row['visit'].startswith('01055')
            or row['path']!=f'm13-f146/r{row["visit"]}_{row["exposure"]:04d}_{detector.lower()}_f146_cal.asdf'
            for row in rows):
        raise ValueError('Require exactly 12 unique F146 exposures on one M13 detector and epoch')


def fetch(data,row,lock):
    def verify(path,detector,optical_filter,visit):
        result=inspect(path,detector,optical_filter,visit)
        with datamodels.open(path) as model:
            obs, exp = model.meta.observation,model.meta.exposure
            if obs.program != 1055 or int(obs.exposure)!=row['exposure']:
                raise ValueError(f'Unexpected observation metadata for {row["uid"]}')
            time = exp.start_time.to_datetime(timezone=timezone.utc)
            if time.year!=2026 or time.month!=11 or time.day not in (4,5):
                raise ValueError(f'Exposure lies outside the selected epoch for {row["uid"]}')
            x,y = map(float,model.meta.wcs.invert(*M13))
            height,width = result['shape']
            if not (256 <= x <= width-256 and 256 <= y <= height-256):
                raise ValueError(f'The M13 field is not fully on the selected detector for {row["uid"]}')
            result.update(utc=time.isoformat(),m13_xy=[x,y],effective_exposure=float(exp.effective_exposure_time))
        return result
    result=download_visit(data,row,lock,detector=row['detector'],verifier=verify)
    return {**row,**result}


def run(data,output,detector,record):
    destination = data/'m13-f146'
    destination.mkdir(parents=True,exist_ok=True)
    selection = output/'selection.json'
    chosen = json.loads(selection.read_text()) if selection.exists() else plan(output,detector)
    check_manifest(chosen,detector)
    write_json(selection,chosen)
    record('select_m13_exposures','succeeded',epoch=EPOCH,detector=detector,files=chosen,visit_list=VISIT_LIST)
    lock = threading.Lock()
    results = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        pending = {}
        for row in chosen:
            record('product','started',exposure=row['uid'])
            pending[pool.submit(fetch,data,row,lock)] = row
        for future in as_completed(pending):
            row = pending[future]
            try:
                item = future.result()
            except Exception as error:
                record('product','failed',exposure=row['uid'],error=str(error)[:300])
                print(f'{row["uid"]} failed: {error}',flush=True)
            else:
                results.append(item)
                record('product','succeeded',**item)
                print(f'{len(results)}/12 M13 exposures verified',flush=True)
    results.sort(key=lambda row:row['utc'])
    write_json(output/'downloaded.json',results)
    check_manifest(results,detector)
    write_json(destination/'manifest.json',results)
    record('publish_m13_manifest','succeeded',exposures=len(results),detector=detector,epoch=EPOCH)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/data'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--detector',required=True)
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','download_m13_f146') as record:
        with resource_log(args.output/'download_resources.csv',working_set_guard=True) as metrics:
            run(args.data,args.output,args.detector,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
