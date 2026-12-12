"""Apply the sealed detector cohort and route discoveries without changing the scorer."""

from itertools import combinations
import shutil

import numpy as np

from roman_dense_cutouts import sha
from roman_lmc_discovery_pixels import SATURATION
from roman_lmc_discovery_publish import copy_verified
from roman_visit_precision import aperture_geometry

QUAL = '0101802001001001001'
DETECTORS = tuple(f'WFI{i:02}' for i in range(1, 19) if i != 9)
MIN_FREE_BYTES = 5 * 1024**3
STAGING_CAP_BYTES = 1024**3
PURGED_LIMIT_BYTES = 50 * 1024**2
MAX_ERROR = .0045
MAX_CROWDING = .12
EXCLUSION_ARCSEC = 6.


def core_quality(frame, xy):
    geometry = aperture_geometry(frame[0].shape, xy, 3.)
    if geometry is None:
        raise ValueError('WCS-centered aperture unexpectedly falls outside its native stamp')
    region, _, _, radius, area = geometry
    dq = frame[2][region]
    saturated = np.any((dq[radius <= 3.] & SATURATION) != 0)
    clean = not frame[3][region][radius <= 1.75].any()
    flagged = area[frame[3][region]].sum() / area.sum()
    return bool(clean and not saturated and flagged <= .1), bool(saturated)


def select_targets(catalog, positions):
    """Freeze targets from the single qualification image and the search WCS only."""
    positions = np.asarray(positions)
    if positions.shape != (438, len(catalog), 2) or not np.isfinite(positions).all():
        raise ValueError('Invalid search WCS trajectory for the qualification catalog')
    if len({row['source'] for row in catalog}) != len(catalog):
        raise ValueError('Qualification source identifiers must be unique')
    eligible = []
    for i, row in enumerate(catalog):
        xy = np.asarray(row['xy'])
        if (not np.isfinite(xy).all() or not np.isfinite(row['qualification_error'])
                or not np.isfinite(row['crowding']) or not np.isfinite(row['nearest_previous_arcsec'])):
            raise ValueError('Nonfinite qualification catalog input')
        if (np.all((xy >= 700.) & (xy <= 3400.))
                and np.all((positions[:, i] >= 650.) & (positions[:, i] <= 3450.))
                and row['clean_core'] and 0 < row['qualification_error'] <= MAX_ERROR
                and 0 <= row['crowding'] <= MAX_CROWDING
                and row['nearest_previous_arcsec'] > EXCLUSION_ARCSEC):
            eligible.append(i)
    by_y = sorted(eligible, key=lambda i: (catalog[i]['xy'][1], catalog[i]['source']))
    if len(by_y) > 40:
        start = min(
            range(len(by_y) - 39),
            key=lambda k: catalog[by_y[k + 39]]['xy'][1] - catalog[by_y[k]]['xy'][1],
        )
        by_y = by_y[start:start + 40]
    ranked = sorted(by_y, key=lambda i: (catalog[i]['qualification_error'], catalog[i]['source']))
    return [dict(catalog[i], role='primary' if j < 30 else 'reserve') for j, i in enumerate(ranked)], len(eligible)


def tree_bytes(path):
    sizes = [entry.stat() for entry in path.rglob('*') if entry.is_file()]
    return sum(max(info.st_size, info.st_blocks*512) for info in sizes)


def archive_and_purge(staging_root, detector, archive, staging_digests, retained, record):
    """Verify the entire stage and the retained subset before deleting the stage."""
    if detector not in DETECTORS:
        raise ValueError('Unknown detector staging directory')
    stage = staging_root / detector
    if stage.is_symlink() or {p.name for p in staging_root.iterdir()} != {detector}:
        raise ValueError('Expected one detector in staging')
    entries = list(stage.rglob('*'))
    if any(path.is_symlink() for path in entries):
        raise ValueError('Symbolic links are forbidden in detector staging')
    files = {p.relative_to(stage).as_posix(): p for p in entries if p.is_file()}
    if set(files) != set(staging_digests) or not set(retained).issubset(files):
        raise ValueError('Detector staging manifest differs from the files on disk')
    size = tree_bytes(stage)
    if size > STAGING_CAP_BYTES:
        raise ValueError(f'{detector} exceeded the 1 GiB staging cap')
    for name, path in files.items():
        if sha(path) != staging_digests[name]:
            raise ValueError(f'Staging checksum failed for {path}')
    saved = {name: copy_verified(files[name], archive / name) for name in sorted(retained)}
    if any(saved[name] != staging_digests[name] or sha(archive / name) != saved[name] for name in saved):
        raise ValueError('Detector archive read-back differs from the staging digest')
    record('detector_archive_verified', 'succeeded', detector=detector, bytes_before=size, sha256=saved)
    shutil.rmtree(stage)
    remaining = tree_bytes(staging_root)
    if remaining >= PURGED_LIMIT_BYTES:
        raise ValueError(f'Staging still has {remaining} bytes after detector cleanup')
    record('detector_staging_purged', 'succeeded', detector=detector, bytes_after=remaining)


def route_candidate(blind, harmonic, thresholds):
    """Preserve the sealed veto result and route separately significant periodic signals."""
    reasons = frozenset(filter(None, blind['reasons'].split('|')))
    if reasons - {'deep', 'secondary', 'odd_even', 'harmonic', 'single_visit'}:
        raise ValueError(f'Unknown frozen physical veto: {sorted(reasons)}')
    raw_alert = blind['z'] >= thresholds[0]
    if raw_alert and not reasons:
        return dict(track='TRANSIT_ECLIPSE_CANDIDATE', route='frozen_blind_vetted',
                    confirmation=dict(period=blind['period'], epoch=blind['epoch'],
                                      duration_minutes=blind['duration_minutes']))
    box_veto = raw_alert and bool(reasons & {'deep', 'secondary', 'odd_even', 'harmonic'})
    if harmonic is not None:
        frequency = harmonic['frequency']
        if not np.isfinite([harmonic['statistic'], harmonic['null_999'], frequency]).all() or not 0.05 <= frequency <= 3.:
            raise ValueError('Invalid standalone periodic scan')
        periodic = not 22.8 <= 60. / frequency <= 25.2 and harmonic['statistic'] > harmonic['null_999']
    else:
        periodic = False
    if box_veto or periodic:
        return dict(track='PERIODIC_OR_EB_CANDIDATE',
                    route='physical_veto' if box_veto else 'periodic_scan',
                    reasons=sorted(reasons), blind_period=blind['period'], model=harmonic)
    return dict(track='QUIET_OR_REJECTED', reasons=sorted(reasons))


def verify_visit_groups(groups):
    for names in combinations(groups, 2):
        first, second = names
        overlap = sorted(set(groups[first]) & set(groups[second]))
        if overlap:
            raise ValueError(f'Visit IDs shared by {first} and {second}: {overlap}')
