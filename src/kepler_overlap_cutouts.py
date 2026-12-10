"""Find a common Kepler/NGC 6811 patch and retain verified native pixels."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import timezone
import hashlib
import io
import json
from pathlib import Path
import re
import time
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from xml.etree import ElementTree

import asdf
import numpy as np
from roman_datamodels import datamodels

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import durable_asdf, sha
from roman_pilot import DownloadError, cloud_download

PATCH_HALF = 300
SIZE = 4088
YAML_END = re.compile(rb'^\.\.\.\r?\n', re.MULTILINE)
SKY_ORIGIN = np.array([294.3205, 46.3884])
SKY_SCALE = 3600 * np.array([np.cos(np.deg2rad(SKY_ORIGIN[1])), 1.])


def visit_list(directory):
    result = {}
    for label, program in (('E', 1087), ('N', 1043)):
        with (directory / f'visits_{label}.csv').open(encoding='utf-8-sig', newline='') as stream:
            visits = [dict(row, count=int(row['filters'].split('×')[1]), dataset=label)
                      for row in csv.DictReader(stream) if int(row['visit_id'][:5]) == program
                      and row['exposure_type'] == 'WFI_IMAGE' and row['filters'].startswith('F146×')]
        result[label] = sorted(visits, key=lambda row: row['start_utc'])
    return result


def basename(visit, detector, exposure):
    return f'r{visit}_{exposure:04d}_{detector.lower()}_f146_cal.asdf'


def read_header(name, output):
    path = output / name
    try:
        payload = path.read_bytes()
    except FileNotFoundError:
        url, _ = cloud_download(name)
        with urlopen(Request(url, headers={'Range': 'bytes=0-131071'}), timeout=25) as response:
            prefix = response.read(131072)
        end = YAML_END.search(prefix)
        if end is None or not prefix.startswith(b'#ASDF'):
            raise ValueError(f'Incomplete ASDF metadata for {name}')
        payload = prefix[:end.end()]
        staging = path.with_suffix('.part')
        staging.write_bytes(payload)
        staging.replace(path)
    with asdf.open(io.BytesIO(payload), lazy_load=True) as item:
        return item['roman']['meta']['wcs']


def probe(item, output):
    row, detector = item
    for exposure in (1, 2):
        name = basename(row['visit_id'], detector, exposure)
        for attempt in range(2):
            try:
                return row, detector, read_header(name, output), None
            except DownloadError as error:
                failure = f'HTTP {error.status}'
                if error.status in (400, 404):
                    break
            except (OSError, ValueError) as error:
                failure = type(error).__name__
            if attempt == 0:
                time.sleep(1)
    return row, detector, None, failure


def patch_margin(wcs, sky):
    x, y = np.asarray(wcs.invert(*sky, with_bounding_box=False))
    return np.minimum.reduce((x, y, SIZE - 1 - x, SIZE - 1 - y))


def apertures(path):
    rows = {entry.findtext('AperName'): entry for entry in ElementTree.parse(path).getroot()}

    def value(entry, key):
        return float(entry.findtext(key))

    center = np.array([value(rows['WFI_CEN'], key) for key in ('V2Ref', 'V3Ref')])
    result = {}
    for name, entry in rows.items():
        if not re.fullmatch(r'WFI\d{2}_FULL', name):
            continue
        x, y = [np.array([value(entry, f'{axis}IdlVert{i}') for i in range(1, 5)]) for axis in ('X', 'Y')]
        x *= value(entry, 'VIdlParity')
        angle = np.deg2rad(value(entry, 'V3IdlYAngle'))
        reference = np.array([value(entry, key) for key in ('V2Ref', 'V3Ref')])
        result[name[:5]] = np.column_stack((x * np.cos(angle) + y * np.sin(angle),
                                               -x * np.sin(angle) + y * np.cos(angle))) + reference - center
    if len(result) != 18:
        raise ValueError('Expected 18 detector apertures')
    return result


def nominal_margins(row, detectors, grid, *, sky_origin=SKY_ORIGIN, sky_scale=SKY_SCALE):
    angle = np.deg2rad(float(row['pa_v3']))
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    ra_dec = np.array([float(row['wfi_cen_ra']), float(row['wfi_cen_dec'])])
    offset = (ra_dec - sky_origin) * sky_scale
    margins = []
    for corners in detectors.values():
        polygon = corners @ rotation + offset
        edge = np.roll(polygon, -1, axis=0) - polygon
        delta = grid[None, :, :] - polygon[:, None, :]
        cross = edge[:, 0, None] * delta[:, :, 1] - edge[:, 1, None] * delta[:, :, 0]
        turn = edge[0, 0] * edge[1, 1] - edge[0, 1] * edge[1, 0]
        margins.append((np.sign(turn) * cross / np.linalg.norm(edge, axis=1)[:, None]).min(axis=0))
    return np.array(margins)


def plan(metadata, siaf_path, cutouts, record):
    visits = visit_list(metadata)
    detectors = apertures(siaf_path)
    near = [row for row in visits['E'] if np.linalg.norm((np.array([
        float(row['wfi_cen_ra']), float(row['wfi_cen_dec'])]) - SKY_ORIGIN) * SKY_SCALE) < 4400]
    axis = np.arange(-1650., 1651., 22.)
    grid = np.column_stack([v.ravel() for v in np.meshgrid(axis, axis)])
    margins = {row['visit_id']: nominal_margins(row, detectors, grid) for row in near + visits['N']}
    near_count = sum((margins[row['visit_id']].max(axis=0) >= 54.) * row['count'] for row in near)
    n_count = sum((margins[row['visit_id']].max(axis=0) >= 54.) * row['count'] for row in visits['N'])
    candidates = np.flatnonzero((near_count > 0) & (n_count > 0))
    if not len(candidates):
        raise ValueError('No nominal overlap between Kepler tiling and NGC 6811')
    best_n = n_count[candidates].max()
    candidates = candidates[n_count[candidates] == best_n]
    best_e = near_count[candidates].max()
    candidates = candidates[near_count[candidates] == best_e]
    ranked = np.array([np.where(values.max(axis=0) >= 54., values.max(axis=0), np.inf)
                       for values in margins.values()]).min(axis=0)
    winner = int(candidates[np.argmax(ranked[candidates])])
    sky = (SKY_ORIGIN + grid[winner] / SKY_SCALE).tolist()
    eligible = [row for row in near + visits['N'] if margins[row['visit_id']][:, winner].max() >= 54.]
    jobs = [(row, tuple(detectors)[int(margins[row['visit_id']][:, winner].argmax())]) for row in eligible]
    headers = cutouts / 'headers'
    headers.mkdir(exist_ok=True)
    selection = []
    unverified = []
    with ThreadPoolExecutor(max_workers=6) as workers:
        for row, detector, wcs, failure in workers.map(lambda item: probe(item, headers), jobs):
            visit = row['visit_id']
            margin = float(patch_margin(wcs, sky)) if wcs is not None else None
            if margin is None or not np.isfinite(margin) or margin <= PATCH_HALF:
                unverified.append(dict(visit=visit, detector=detector, failure=failure or 'WCS excludes the patch'))
                record('probe_candidate_visit', 'failed', **unverified[-1])
                continue
            record('probe_candidate_visit', 'succeeded', visit=visit, detector=detector, margin=margin)
            for exposure in range(1, row['count'] + 1):
                selection.append({'dataset': row['dataset'], 'visit': visit, 'detector': detector, 'exposure': exposure,
                                  'product': basename(visit, detector, exposure), 'execution': row['car_execution']})
    if {r['dataset'] for r in selection} != {'E', 'N'}:
        raise ValueError('Actual WCS did not verify overlapping tiles from both programs')
    result = {'sky_deg': sky, 'half_patch_pixels': PATCH_HALF, 'requested': selection,
              'screened_tiles': [row['visit_id'] for row in near],
              'footprints_verified': len(jobs) - len(unverified), 'unverified_visit_footprints': unverified,
              'siaf_sha256': sha(siaf_path)}
    record('freeze_overlap_patch', 'succeeded', sky_deg=sky, requested=dict(Counter(r['dataset'] for r in selection)),
           tiles=int(near_count[winner]), verified_footprints=result['footprints_verified'])
    write_json(cutouts / 'selection.json', result)
    return result


def stream_level2(url, output):
    limit = 300_000_000
    try:
        # Some archive objects are reachable on the ranged route even when a
        # full request fails. This range explicitly covers the entire object.
        with urlopen(Request(url, headers={'Range': 'bytes=0-'}), timeout=45) as response:
            size = int(response.headers['Content-Length'])
            if not 0 < size <= limit:
                raise ValueError('Unexpected full ASDF size')
            while block := response.read(1024 * 1024):
                output.write(block)
                if output.tell() > size:
                    raise OSError('Response exceeds its advertised size')
            if output.tell() != size or not output.getbuffer()[:5] == b'#ASDF':
                raise OSError('Incomplete or invalid Level 2 transfer')
    except HTTPError as error:
        # S3 error text can contain signed-request parameters.
        raise DownloadError(error.code, 'archive response') from None


def retain(row, sky, output):
    path = output / row['product']
    if path.is_file():
        with asdf.open(path, lazy_load=True) as item:
            previous = dict(item['provenance'])
        if any(previous[k] != v for k, v in row.items()) or previous['sky_deg'] != sky:
            raise ValueError('Saved cutout does not match the locked position or product')
        return dict(previous, cutout_sha256=sha(path))
    for attempt in range(3):
        try:
            url, cloud_object = cloud_download(row['product'])
            with io.BytesIO() as scratch:
                stream_level2(url, scratch)
                scratch.seek(0)
                raw_sha = hashlib.file_digest(scratch, 'sha256').hexdigest()
                scratch.seek(0)
                with datamodels.open(scratch) as model:
                    meta = model.meta
                    if (not isinstance(model, datamodels.ImageModel)
                            or (meta.observation.visit_id, meta.instrument.detector, meta.instrument.optical_element,
                                int(meta.observation.exposure)) != (row['visit'], row['detector'], 'F146', row['exposure'])):
                        raise ValueError('Archive product does not match the selection')
                    wcs = meta.wcs
                    center = np.asarray(wcs.invert(*sky))
                    if not np.isfinite(center).all():
                        raise ValueError('Actual detector WCS does not cover the selected patch')
                    x, y = np.rint(center).astype(int)
                    if min(x, y, model.data.shape[0] - y, model.data.shape[1] - x) <= PATCH_HALF:
                        raise ValueError('Actual detector WCS does not cover the selected patch')
                    left, bottom = x - PATCH_HALF, y - PATCH_HALF
                    region = np.s_[bottom:y + PATCH_HALF, left:x + PATCH_HALF]
                    pixels = {key: np.array(getattr(model, key)[region]) for key in ('data', 'err', 'dq')}
                    good = (pixels['dq'] == 0) & np.isfinite(pixels['data']) & np.isfinite(pixels['err']) & (pixels['err'] > 0)
                    if not good.any():
                        raise ValueError('Patch contains no valid science pixels')
                    result = dict(row, sky_deg=sky, bounds=[int(left), int(bottom)], raw_sha256=raw_sha,
                                  cloud_object=cloud_object, valid_pixels=int(good.sum()),
                                  utc=meta.exposure.start_time.to_datetime(timezone=timezone.utc).isoformat(),
                                  exposure_seconds=float(meta.exposure.effective_exposure_time))
                    digest = durable_asdf(path, dict(provenance=result, wcs=wcs, **pixels))
                return dict(result, cutout_sha256=digest)
        except (OSError, DownloadError) as error:
            if attempt == 2 or isinstance(error, DownloadError) and error.status in (400, 404):
                detail = f'HTTP {error.status}' if isinstance(error, DownloadError) else type(error).__name__
                raise RuntimeError(detail) from None
            time.sleep(2 ** attempt)


def acquire(selection, output, record, *, workers_count=2):
    rows = selection['requested']
    verified, failed = [], []
    with ThreadPoolExecutor(max_workers=workers_count) as workers:
        for start in range(0, len(rows), 6):
            pending = {workers.submit(retain, row, selection['sky_deg'], output): row
                       for row in rows[start:start + 6]}
            for future in as_completed(pending):
                row = pending[future]
                try:
                    result = future.result()
                except (OSError, ValueError, RuntimeError) as error:
                    failed.append(dict(row, error=str(error)))
                    record('retain_native_cutout', 'failed', product=row['product'], error=str(error)[:250])
                else:
                    verified.append(result)
                    record('retain_native_cutout', 'succeeded', product=row['product'], utc=result['utc'],
                           digest=result['cutout_sha256'])
            manifest = dict(selection, verified=sorted(verified, key=lambda r: r['utc']),
                            failed=failed, complete=start + 6 >= len(rows))
            write_json(output / 'manifest.json', manifest)
            print(f'{len(verified)} verified, {len(failed)} unavailable, {len(rows)} planned', flush=True)
    expected = set(selection.get('dataset_labels', ('E', 'N')))
    if {r['dataset'] for r in verified} != expected:
        raise RuntimeError('The verified cutouts do not cover all selected programs')
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', type=Path, default=Path('/metadata'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--logs', type=Path, default=Path('/logs'))
    parser.add_argument('--siaf', type=Path, default=Path('/siaf.xml'))
    args = parser.parse_args()
    with progress_run(args.logs / 'progress.sqlite3', 'kepler_overlap_cutouts') as record:
        with resource_log(args.logs / 'acquisition_resources.csv', working_set_guard=True) as metrics:
            path = args.data / 'selection.json'
            selection = json.loads(path.read_text()) if path.exists() else plan(args.metadata, args.siaf, args.data, record)
            acquire(selection, args.data, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
