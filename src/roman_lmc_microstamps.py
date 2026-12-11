"""Freeze, verify, acquire, and analyze Roman LMC target-centered native micro-stamps."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import csv
import io
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import time

import asdf
import numpy as np
import requests

from expanded_sample import write_json, filename
from kepler_overlap_cutouts import YAML_END
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived, dataset_clock, read_patch, select_leads
from roman_lmc_repeat_controls import read_repeats
from roman_pilot import DownloadError, cloud_download
from validate_source import csv_output

SIZE = 4088
HALF = 25
PRIMARY = ('wfi09-fresh',2986)
QUARANTINE = {('wfi09-development',j) for j in (959,3428,3712,6804)}


def atomic_bytes(path, data):
    with TemporaryDirectory(dir=path.parent,prefix='.micro-') as directory:
        stage = Path(directory)/path.name
        stage.write_bytes(data)
        stage.replace(path)


def frozen_path(analysis):
    return analysis/'micro-freeze.json'


def source_key(row):
    return f'{row["patch"]}-{row["source"]}'


def freeze(work,analysis,archive,record):
    path = frozen_path(analysis)
    if path.exists():
        prior,digest = load_frozen(analysis)
        record('microstamp_ephemeris_freeze','succeeded',freeze_sha256=digest,
               visits=len(prior['holdout_visits']),points=len(prior['points']),primary=prior['source_2986'])
        return dict(freeze_sha256=digest,already_frozen=True)
    repeats,_ = read_repeats(archive)
    leads = [r for r in repeats if (r['patch'],r['source']) not in QUARANTINE]
    main = next(r for r in leads if (r['patch'],r['source'])==PRIMARY)
    p,t = main['discovery_period_hours'],main['discovery_baseline_hours']
    records = select_leads(archive)
    points = []
    for patch in sorted({r['patch'] for r in leads}):
        context = read_patch(work,archive,patch,[r for r in records if r['patch']==patch])
        v = context['v']; group = [r for r in leads if r['patch']==patch]
        for r in group:
            ids = context['scene'][r['source']]
            points.append(dict(patch=patch,source=r['source'],role='target',
                               sky_deg=v['sky'][:,ids].T.tolist(),scene=list(map(int,ids))))
        # Use the frozen discovery ensemble, favoring references near the target group.
        # The third patch uses six references and each of the others uses seven.
        anchors = v['xy'][[r['source'] for r in group]]
        refs = sorted(context['calibrators'],key=lambda j:float(np.min(np.linalg.norm(anchors-v['xy'][j],axis=1))))
        refs = refs[:6 if patch=='wfi09-holdout' else 7]
        for j in refs:
            ids = context['scene'][int(j)]
            points.append(dict(patch=patch,source=int(j),role='reference',sky_deg=v['sky'][:,ids].T.tolist(),
                               scene=list(map(int,ids))))
    parent = archive/'confirmation'
    exact_index = archived(parent/'late_block_nominal_visits.csv')
    with exact_index.open() as handle:
        inherited = [r for r in csv.DictReader(handle) if r['patch']=='wfi09-development' and r['already_local']=='False']
    clock = dataset_clock(Path('/metadata'))
    visits = [dict(visit=r['visit'],segment=int(r['segment']),utc=clock[r['visit']]['start_utc'],
                   product=filename(r['visit'])) for r in inherited]
    result = dict(created_utc=datetime.now(timezone.utc).isoformat(),stamps_side=2*HALF+1,
                  holdout_visits=visits,points=points,source_report_sha256=sha(parent/'independent_report.json'),
                  previous_coverage_sha256=sha(exact_index),source_2986=dict(patch=PRIMARY[0],source=PRIMARY[1],
                  discovery_period_hours=p,discovery_baseline_hours=t,prior_diagnostic_p=main['periodic']['lobe_p_value'],
                  frequency_lobe_cycles_per_hour=[1/p-1/(2*t),1/p+1/(2*t)],
                  selection='New exact-WCS visits in the two longest official segments. Both segments are fit jointly.',
                  frequency_model='One common frequency and independent intercept, sine and cosine per segment',
                  per_segment_min_usable=18,per_segment_min_cycles=2,per_segment_min_phase_bins=6,
                  global_lobe_p_ceiling=.01,individual_optimized_frequency_p_ceiling=.05,
                  alias_guard_minutes=[22.8,25.2],
                  shape_comparison='Fit a phase-folded box with the common frequency on each qualifying segment for morphology review after the frozen sine test.'),
                  survivor_rule='Uncorrelated lead passing all full leave-one-visit-out folds. Source 2986 remains the predeclared primary.')
    write_json(path,result)
    digest = sha(path,retries=5)
    record('microstamp_ephemeris_freeze','succeeded',freeze_sha256=digest,visits=len(visits),points=len(points),primary=result['source_2986'])
    return dict(freeze_sha256=digest,visits=len(visits),points=len(points),primary=result['source_2986'])


def load_frozen(analysis):
    path = frozen_path(analysis)
    return json.loads(path.read_text()),sha(path)


class TransportError(ValueError):
    pass


class RemoteObject:
    def __init__(self,session,url):
        self.session,self.url = session,url
        self.etag,self.size,self.transferred = None,None,0

    def read(self,start,length):
        last = start+length-1
        span = f'-{length}' if self.size is not None and last+1==self.size else f'{start}-{last}'
        headers = {'Range':f'bytes={span}','Accept-Encoding':'identity'}
        if self.etag:
            headers['If-Match'] = self.etag
        with self.session.get(self.url,headers=headers,timeout=(12,55),stream=True) as r:
            if r.status_code!=206:
                code = re.search(rb'<Code>([A-Za-z]+)</Code>',r.raw.read(4096))
                reason = code.group(1).decode() if code else 'no S3 error code'
                raise TransportError(f'HTTP {r.status_code} ({reason}) for range start={start} length={length}')
            m = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''))
            if not m or tuple(map(int,m.groups()[:2]))!=(start,last):
                raise TransportError('Mismatched S3 Content-Range')
            etag = r.headers.get('ETag')
            extent = int(m.group(3))
            if not etag or self.etag not in (None,etag) or self.size not in (None,extent):
                raise TransportError('S3 object identity changed between range requests')
            self.etag,self.size = etag,extent
            payload = r.raw.read(length+1)
            if len(payload)!=length:
                raise TransportError('Truncated S3 range')
            self.transferred += len(payload)
            return payload


def header_tree(payload):
    end = YAML_END.search(payload)
    if not payload.startswith(b'#ASDF') or end is None:
        raise ValueError('ASDF YAML metadata is incomplete')
    prefix = payload[:end.end()]
    with asdf.open(io.BytesIO(prefix),lazy_load=True) as item:
        meta = item['roman']['meta']
        return prefix,meta['wcs'],(str(meta['observation']['visit_id']),str(meta['instrument']['detector']),
                                 str(meta['instrument']['optical_element']))


def covered(wcs, points):
    by_point = np.array([r['sky_deg'][0] for r in points]).T
    xy = np.asarray(wcs.invert(*by_point,with_bounding_box=False)).T
    result = {}
    for row,p in zip(points,xy,strict=True):
        if not np.isfinite(p).all():
            continue
        margin = float(np.min(np.r_[p,SIZE-1-p]))
        if margin>=HALF+2:
            result[source_key(row)] = dict(center=p.tolist(),margin_px=margin)
    return result


def verify_header(row, points, folder):
    path = folder/f'{row["visit"]}.asdf'
    checkpoint = folder/f'{row["visit"]}.json'
    if path.is_file() and checkpoint.is_file():
        result = json.loads(checkpoint.read_text())
        if sha(path)==result['header_sha256']:
            return result
    url,cloud = cloud_download(row['product'])
    with requests.Session() as session:
        remote = RemoteObject(session,url)
        raw = remote.read(0,131072)
        prefix,wcs,meta = header_tree(raw)
    if meta!=(row['visit'],'WFI09','F146'):
        raise ValueError('Unexpected visit, detector, or filter in calibrated product header')
    atomic_bytes(path,prefix)
    result = dict(row,cloud=cloud,etag=remote.etag,size=remote.size,header_sha256=sha(path,retries=5),
                  contained=covered(wcs,points),header_bytes=remote.transferred,status='verified')
    write_json(checkpoint,result)
    return result


def transport_failure(exc):
    if isinstance(exc,requests.RequestException):
        return type(exc).__name__
    return str(exc).split('https://')[0][:200]


def verify_many(rows, points, folder, record):
    def work(row):
        for delay in (0,1,3):
            if delay:
                time.sleep(delay)
            try:
                return verify_header(row,points,folder)
            except (OSError,ValueError,DownloadError) as exc:
                reason = transport_failure(exc)
        return dict(row,status='unavailable',error=reason)
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = []
        for result in pool.map(work,rows):
            results.append(result)
            record('microstamp_header_wcs','succeeded',visit=result['visit'],availability=result['status'],
                   covered=len(result.get('contained',{})),reason=result.get('error'))
    return results


def coverage(analysis, record):
    plan,digest = load_frozen(analysis)
    folder = analysis/'micro-headers'
    folder.mkdir(exist_ok=True)
    rows = sorted(plan['holdout_visits'],key=lambda r:(r['segment']>=2,r['utc']))
    results = verify_many(rows,plan['points'],folder,record)
    output = []
    for point in plan['points']:
        key = source_key(point)
        available = [r for r in results if key in r.get('contained',{})]
        segments = Counter(r['segment'] for r in available)
        output.append(dict(patch=point['patch'],source=point['source'],role=point['role'],visits=len(available),
                           first_segment=segments[0],second_segment=segments[1],
                           min_margin_px=min((r['contained'][key]['margin_px'] for r in available),default=None)))
    csv_output(analysis/'micro_exact_coverage.csv',output)
    return dict(freeze_sha256=digest,verified=sum(r['status']=='verified' for r in results),
                requested=len(results),points=output,headers=results)


def run(work,analysis,archive,record,*,stage,all_segments=False,acquire_limit=None):
    if stage=='plan':
        return freeze(work,analysis,archive,record)
    if stage=='headers':
        return coverage(analysis,record)
    if stage=='secondary-plan':
        from roman_lmc_microstamps_secondary import freeze_secondary
        return freeze_secondary(analysis,record)
    from roman_lmc_microstamps_science import acquire, fit
    if stage=='acquire':
        return acquire(work,analysis,archive,record,all_segments=all_segments,limit=acquire_limit)
    return fit(work,analysis,archive,record)
