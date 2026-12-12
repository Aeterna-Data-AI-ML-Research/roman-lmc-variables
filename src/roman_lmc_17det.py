"""Audit the storage-bounded Dataset M detector sweep before any archive pixel transfer."""

import argparse
from collections import Counter
from contextlib import closing
import csv
import inspect
import json
import os
from pathlib import Path
import shutil
import signal
import sqlite3
from time import monotonic

import asdf
import numpy as np

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_17det_core import (
    DETECTORS, QUAL, archive_and_purge, route_candidate, select_targets, verify_visit_groups,
)
from roman_lmc_confirmation import archived, dataset_clock
from roman_lmc_followup_scoring import SOURCE_FILES, VETO, templates
from roman_lmc_microstamps import header_tree
from roman_lmc_microstamps_transport import read_stamps
from roman_lmc_night_errors import error_arms, neighbor_pairs, scaled_mad
from roman_lmc_night_transits import EXPOSURE, peak, prepare
from roman_lmc_night_validation import recenter_whitened
from roman_lmc_offline_refinement import archive_results
from roman_lmc_studentized_holdout import DISCOVERY, DISCOVERY_SHA

WORK, OUT = Path('/night'), Path('/reported')
METADATA, ORIGINAL, LEADS = map(Path, ('/metadata', '/original', '/lead-archive'))
CALIBRATION, FOLLOWUP = map(Path, ('/calibration', '/followup'))
THRESHOLDS = (4.249188376907321, 2.1944520190333328)
ORIGINAL_IMAGE = 'sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502'
DRY_RUN_SECONDS = 60
NULL_TRIALS = 256


def storage_preflight(name='host_storage.json'):
    report = json.loads((WORK / name).read_text())
    if (report['ready'] is not True or report['free_gib'] < 5.
            or Path(report['staging']).name != WORK.joinpath('host_run_id').read_text().strip()):
        raise ValueError('The host storage preflight failed or belongs to another run')
    report['docker_bind_reported_free_gib'] = shutil.disk_usage(WORK).free / 1024**3
    print(json.dumps(report, indent=2), flush=True)
    return report


def visit_freeze():
    file = METADATA / 'visits_M.csv'
    with file.open(encoding='utf-8-sig') as stream:
        official_rows = list(csv.DictReader(stream))
    if (len(official_rows) != 795 or len({r['visit_id'] for r in official_rows}) != 795
            or any(not r['visit_id'].startswith('01018') or r['filters'] != 'F146×1'
                   or r['exposure_type'] != 'WFI_IMAGE' for r in official_rows)):
        raise ValueError('Expected 795 unique official Dataset M PID 1018 F146 visits')
    clock = dataset_clock(METADATA)
    search = [r['visit'] for r in json.loads(archived(ORIGINAL / 'holdout_freeze.json').read_text())['visits']]
    prior = json.loads(archived(LEADS / 'lead_m_products.json').read_text())
    late = [r['visit'] for r in prior if r['block'] == 2 and r['visit'] != QUAL]
    early = [r['visit'] for r in prior if r['block'] == 1]
    if [r['visit'] for r in prior if r['visit'] == QUAL and r['block'] == 2] != [QUAL]:
        raise ValueError('The approved removal must identify exactly one late visit')
    groups = dict(qualification=[QUAL], search=search,
                  confirmation_late=sorted(late, key=lambda visit: clock[visit]['epoch']),
                  confirmation_early=sorted(early, key=lambda visit: clock[visit]['epoch']))
    verify_visit_groups(groups)
    counts = {name: len(values) for name, values in groups.items()}
    if (list(counts.values()) != [1, 438, 140, 216] or set().union(*map(set, groups.values())) != clock.keys()
            or any(clock[v]['block'] != 2 for v in [QUAL, *search, *late])
            or any(clock[v]['block'] != 1 for v in early)):
        raise ValueError(f'Dataset M visit counts or archive epochs differ from the approved split: {counts}')
    return dict(official_sha256=sha(file), prior_late_included_qualification=True,
                counts=counts, visits=groups)


def verify_frozen_pipeline():
    followup = json.loads(archived(FOLLOWUP / 'followup_freeze.json').read_text())
    calibration = json.loads(archived(CALIBRATION / 'bright_error_calibration.json').read_text())
    observed = {name: sha(Path(__file__).with_name(name)) for name in SOURCE_FILES}
    if observed != followup['code'] or followup['vet'] != VETO:
        raise ValueError('Frozen WFI09 source fingerprints or physical vetoes changed')
    if (tuple(followup['thresholds']) != THRESHOLDS
            or tuple(calibration['thresholds']['studentized']) != THRESHOLDS):
        raise ValueError('Frozen studentized thresholds differ between the two archives')
    return dict(thresholds=list(THRESHOLDS), code_sha256=observed, frame_gain=False, physical_vetoes=VETO,
                exposure_hours=EXPOSURE)


def range_parity():
    if sha(DISCOVERY, retries=5) != DISCOVERY_SHA:
        raise ValueError('Full cached Level 2 qualification image failed SHA-256')
    centers = np.random.default_rng(0).integers(700, 3401, size=(10, 2))
    bounds = [(int(x)-16, int(y)-16, int(x)+17, int(y)+17) for x, y in centers]
    with DISCOVERY.open('rb') as stream:
        def read_at(offset, length):
            stream.seek(offset)
            chunk = stream.read(length)
            if len(chunk) != length:
                raise ValueError(f'Local ASDF random-access read incomplete at offset {offset}')
            return chunk

        prefix, _, identity = header_tree(read_at(0, 131072))
        if identity != (QUAL, 'WFI09', 'F146'):
            raise ValueError(f'Unexpected cached full Level 2 product: {identity}')
        decoded = read_stamps(prefix, read_at, DISCOVERY.stat().st_size, bounds)
    with asdf.open(DISCOVERY, lazy_load=True) as item:
        for layer, stamps in decoded.items():
            native = item['roman'][layer]
            for k, (x0, y0, x1, y1) in enumerate(bounds):
                reference = np.asarray(native[y0:y1, x0:x1])
                if (reference.shape != (33, 33) or stamps[k].dtype != reference.dtype
                        or reference.tobytes() != stamps[k].tobytes()):
                    raise ValueError(f'ASDF range parity failed for {layer} at center {centers[k].tolist()}')
    return dict(product=DISCOVERY.name, sha256=DISCOVERY_SHA, centers=centers.tolist(),
                stamps=10, shape=[33, 33], layers=list(decoded), comparisons=30)


def cached_curves(search_visits):
    stars = json.loads(archived(CALIBRATION / 'error_cohorts.json').read_text())
    chosen = [j for j, star in enumerate(stars) if star['role'] == 'bright_test']
    with np.load(archived(CALIBRATION / 'error_components.npz')) as pack:
        time, segments, rates, masks, ids = (pack[k] for k in ('time', 'segments', 'measurements', 'keep', 'visits'))
    if len(chosen) != 8 or set(ids.tolist()) != set(search_visits) or len(ids) != len(search_visits):
        raise ValueError('Preflight needs the eight archived bright curves on the sealed 438-visit clock')
    return time, segments, rates[chosen, :2], masks[chosen], [stars[j]['source'] for j in chosen]


def frozen_scores(time, segments, rates, masks, shifts=None):
    scores = []
    for curve, keep in zip(rates, masks, strict=True):
        t, b = time[keep], segments[keep]
        flux, err = curve[:, keep]
        components = templates(t)[0]
        noise = error_arms(t, b, np.array([flux, err]), (1., 0.), components)[2][0]
        whitened, error, basis = prepare(b, flux, noise, components)
        if shifts is None:
            scores.append(peak(whitened[None, :], basis)[0][0])
            continue
        null = np.empty((len(shifts), len(b)))
        for k, group in enumerate(np.unique(segments)):
            slots = np.flatnonzero(b == group)
            if len(slots):
                offsets = np.floor(shifts[:, k] * len(slots)).astype(int)
                null[:, slots] = whitened[slots[(np.arange(len(slots)) + offsets[:, None]) % len(slots)]]
        null = recenter_whitened(null, error, b)
        pairs = neighbor_pairs(t, b)
        difference = np.diff(null * error, axis=1)[:, pairs] / np.hypot(error[:-1], error[1:])[pairs]
        scatter = scaled_mad(difference)
        if np.any(~np.isfinite(scatter) | (scatter <= 0)):
            raise ValueError('Invalid point-to-point scale after synchronized null shifts')
        scores.append(peak(null / scatter[:, None], basis)[0])
    result = np.asarray(scores)
    if not np.isfinite(result).all():
        raise ValueError('Nonfinite frozen transit score')
    return result


def score_audit(visits):
    time, segments, rates, masks, sources = cached_curves(visits)
    rng = np.random.default_rng(0)
    order = rng.permutation(len(rates))
    original = frozen_scores(time, segments, rates, masks)
    permuted = frozen_scores(time, segments, rates[order], masks[order])
    np.testing.assert_allclose(permuted, original[order], atol=1e-4, rtol=0.)
    shifts = np.random.default_rng(0).random((NULL_TRIALS, len(np.unique(segments))))
    null = frozen_scores(time, segments, rates, masks, shifts)
    # Audit row associations for the synchronized trial matrix too.
    shifted_permuted = frozen_scores(time, segments, rates[order], masks[order], shifts)
    np.testing.assert_allclose(shifted_permuted, null[order], atol=1e-4, rtol=0.)
    alerts = null >= THRESHOLDS[0]
    return dict(sources=sources, shifts=NULL_TRIALS, row_permutation_max_error=float(np.max(abs(permuted-original[order]))),
                shifted_row_permutation_max_error=float(np.max(abs(shifted_permuted-null[order]))),
                unmodified_scores=original.tolist(), unmodified_alerts=int(np.sum(original >= THRESHOLDS[0])),
                median_shift_alert_fraction=float(np.median(alerts.mean(axis=0))),
                median_star_shift_alert_fraction=float(np.median(alerts.mean(axis=1))),
                mean_shift_alert_fraction=float(alerts.mean()), alerts_by_star=alerts.sum(axis=1).tolist(),
                shifted_alert_histogram=dict(Counter(map(int, alerts.sum(axis=0)))))


def preflight(record):
    start = monotonic()
    for core in (select_targets, archive_and_purge, route_candidate):
        code = inspect.getsource(core)
        if not 20 <= len(code.splitlines()) <= 40:
            raise ValueError(f'Core-loop audit length failed for {core.__name__}')
        print(code, flush=True)
    report = dict(detectors=list(DETECTORS), storage=storage_preflight(),
                  runtime_image=os.environ.get('ROMAN_17DET_RUNTIME_IMAGE', ORIGINAL_IMAGE))
    record('storage_preflight', 'succeeded', **report['storage'])
    split = visit_freeze()
    write_json(WORK / 'visit_freeze.json', split)
    record('disjoint_visit_freeze', 'succeeded', **split['counts'])
    report['frozen_pipeline'] = verify_frozen_pipeline()
    record('frozen_pipeline', 'succeeded', **report['frozen_pipeline'])
    report['range_parity'] = range_parity()
    record('native_asdf_range_parity', 'succeeded', **report['range_parity'])
    report['scorer_audit'] = score_audit(split['visits']['search'])
    report['elapsed_seconds'] = monotonic() - start
    write_json(WORK / 'preflight_report.json', report)
    if (report['scorer_audit']['median_shift_alert_fraction'] > .01
            or report['scorer_audit']['median_star_shift_alert_fraction'] > .01):
        record('negative_control', 'failed', **report['scorer_audit'])
        raise ValueError('Synchronized circular-shift negative control exceeded the 1% median alert gate')
    record('negative_control', 'succeeded', **report['scorer_audit'])
    if report['elapsed_seconds'] > DRY_RUN_SECONDS:
        raise TimeoutError(f'Offline preflight took {report["elapsed_seconds"]:.1f} seconds; limit is 60 seconds')
    write_json(WORK / 'preflight_pass.json', {name: sha(WORK / name)
                                             for name in ('preflight_report.json', 'visit_freeze.json')})
    return report


def verify_preflight_archive(archive=OUT):
    lines = (archive / 'SHA256SUMS').read_text().splitlines()
    expected = {}
    for line in lines:
        checksum, name = line.split('  ', 1)
        if Path(name).name != name or name in expected:
            raise ValueError(f'Invalid preflight manifest path: {name}')
        expected[name] = checksum
    actual = {p.name for p in archive.iterdir() if p.is_file() and not p.name.startswith('.')}
    separate_archive = {'REPORT.md', 'summary.json', 'confirmation_freeze.json', 'independent_confirmation.json',
                        'catalog_vetting.json', 'run.sqlite3', 'RUN_SHA256SUMS'}
    if actual - separate_archive != set(expected) | {'SHA256SUMS'}:
        raise ValueError('Preflight archive contents differ from SHA256SUMS')
    for name, checksum in expected.items():
        if sha(archive / name) != checksum:
            raise ValueError(f'Preflight archive checksum failed for {name}')
    with closing(sqlite3.connect(f'file:{archive}/progress.sqlite3?mode=ro&immutable=1', uri=True)) as db:
        if db.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
            raise ValueError('Preflight archive SQLite integrity check failed')
        outcomes = db.execute('SELECT status FROM runs ORDER BY id').fetchall()
    if 'visit_freeze.json' in expected:
        sealed = json.loads((archive / 'visit_freeze.json').read_text())
        verify_visit_groups(sealed['visits'])
        if sealed != visit_freeze():
            raise ValueError('Archived visit cohorts differ from the approved official split')
    approved = 'preflight_pass.json' in expected
    if approved != (outcomes == [('succeeded',)]):
        raise ValueError('Preflight SQLite status and authorization marker disagree')
    if approved:
        marker = json.loads((archive / 'preflight_pass.json').read_text())
        if marker != {name: expected[name] for name in ('preflight_report.json', 'visit_freeze.json')}:
            raise ValueError('Authorization marker differs from the archived evidence')
    print(json.dumps(dict(files_verified=len(expected), sqlite_integrity='ok',
                          preflight_authorizes_pilot=approved), indent=2))
    return approved


def checked_runtime():
    image = os.environ.get('ROMAN_17DET_RUNTIME_IMAGE', ORIGINAL_IMAGE)
    if image == ORIGINAL_IMAGE:
        return dict(image=image)
    archive = Path('/runtime-preflight')
    if not verify_preflight_archive(archive):
        raise ValueError('Replacement Docker image needs a successful offline preflight')
    report = json.loads((archive/'preflight_report.json').read_text())
    original = json.loads((OUT/'preflight_report.json').read_text())
    fields = ('detectors', 'frozen_pipeline', 'range_parity', 'scorer_audit')
    if (report.get('runtime_image') != image
            or sha(archive/'visit_freeze.json') != sha(OUT/'visit_freeze.json')
            or any(report[field] != original[field] for field in fields[:-1])):
        raise ValueError('Replacement Docker preflight differs from the original science contract')
    scorer = report[fields[-1]]
    original_scorer = original[fields[-1]]
    tolerant = {'unmodified_scores', 'row_permutation_max_error', 'shifted_row_permutation_max_error'}
    if any(scorer[field] != original_scorer[field] for field in scorer if field not in tolerant):
        raise ValueError('Replacement Docker preflight changed archived alert outcomes')
    np.testing.assert_allclose(scorer['unmodified_scores'], original_scorer['unmodified_scores'], atol=1e-8, rtol=0.)
    return dict(image=image, original_image=ORIGINAL_IMAGE,
                revalidation=os.environ['ROMAN_17DET_REVALIDATION'],
                revalidation_archive_sha256=sha(archive/'SHA256SUMS'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('preflight', 'verify-preflight', 'verify', 'report', 'qual-acquire', 'qual-plan',
                                         'det-acquire', 'det-analyze', 'confirm-acquire', 'confirm-analyze', 'catalogs-and-q'))
    parser.add_argument('detector', choices=(*DETECTORS,'fetch','fit'), nargs='?')
    args = parser.parse_args()
    runtime = checked_runtime() if args.stage != 'preflight' else None
    if args.stage in ('verify-preflight', 'verify'):
        if not verify_preflight_archive():
            raise SystemExit('Offline archive is intact, but preflight did not authorize the pilot')
        if args.stage == 'verify':
            from roman_lmc_17det_report import verify_status
            split = json.loads((OUT / 'visit_freeze.json').read_text())
            verify_status(split['visits'])
        return
    signal.signal(signal.SIGTERM, stop)
    if args.stage == 'report':
        from roman_lmc_17det_report import seal_status, write_status
        if not verify_preflight_archive():
            raise ValueError('Detector reporting requires a verified preflight')
        split = json.loads((OUT / 'visit_freeze.json').read_text())
        with progress_run(WORK / 'progress.sqlite3', 'roman_lmc_17det_report') as record:
            write_status(split['visits'], record)
        seal_status()
        return
    if args.stage in ('confirm-acquire','confirm-analyze','catalogs-and-q'):
        from roman_lmc_17det_catalogs import catalogs_fit, catalogs_online
        from roman_lmc_17det_confirm import confirm_acquire, confirm_analyze
        from roman_lmc_17det_report import finish_confirmation, seal_status
        stages = {('confirm-acquire',None):confirm_acquire, ('confirm-analyze',None):confirm_analyze,
                  ('catalogs-and-q','fetch'):catalogs_online, ('catalogs-and-q','fit'):catalogs_fit}
        action = stages[args.stage,args.detector]
        if not verify_preflight_archive():
            raise ValueError('Independent confirmation requires verified preflight and discovery stages')
        stem = args.stage if args.detector is None else f'{args.stage}-{args.detector}'
        with progress_run(WORK/'progress.sqlite3',f'roman_lmc_17det_{stem}') as record:
            with resource_log(WORK/f'{stem}_resources.csv',working_set_guard=True) as metrics:
                if args.stage=='confirm-acquire' or args.detector=='fetch':
                    record('storage_preflight','succeeded',**storage_preflight(f'host_storage_{stem}.json'))
                record(stem,'started')
                action(record)
                if args.detector=='fit':
                    finish_confirmation(record)
                record(stem,'succeeded')
            record('resource_monitor','succeeded',**metrics)
        if args.detector=='fit':
            seal_status()
        return
    if args.stage in ('qual-acquire', 'qual-plan', 'det-acquire', 'det-analyze'):
        from functools import partial
        from roman_lmc_17det_acquire import det_acquire, qual_acquire
        from roman_lmc_17det_analyze import det_analyze
        from roman_lmc_17det_qualification import qual_plan
        if args.detector not in DETECTORS or not verify_preflight_archive():
            raise ValueError('Acquisition requires a valid detector and an authorized preflight')
        stem = f'{args.stage}_{args.detector}'
        visits = json.loads((OUT / 'visit_freeze.json').read_text())['visits']['search']
        operation = {'qual-acquire': qual_acquire, 'qual-plan': qual_plan, 'det-acquire': det_acquire,
                     'det-analyze': partial(det_analyze, thresholds=THRESHOLDS)}[args.stage]
        freeze_path = Path('/vetting-freeze.json')
        holdout = None
        if freeze_path.is_file():
            from roman_lmc_detector_holdout import verify_holdout_freeze
            holdout = verify_holdout_freeze(freeze_path,args.detector,visits)
            verify_frozen_pipeline()
            if args.stage=='det-analyze':
                operation = partial(operation,holdout=holdout)
        with progress_run(WORK / 'progress.sqlite3', f'roman_lmc_17det_{stem}') as record:
            with resource_log(WORK / f'{stem}_resources.csv', working_set_guard=True) as metrics:
                record(args.stage, 'started', detector=args.detector)
                record('verified_docker_runtime', 'succeeded', **runtime)
                if holdout is not None:
                    record('verified_holdout_freeze','succeeded',detector=args.detector,sha256=sha(freeze_path))
                if args.stage in ('qual-acquire', 'det-acquire'):
                    record('storage_preflight', 'succeeded', **storage_preflight(f'host_storage_{stem}.json'))
                if holdout is None:
                    operation(args.detector, visits, record)
                else:
                    def record_holdout(stage, status, **details):
                        record('holdout_'+stage,status,**details)
                    operation(args.detector, visits, record_holdout)
                    if args.stage == 'qual-plan':
                        from roman_lmc_detector_holdout import verify_field_disjoint
                        verify_field_disjoint(args.detector,record)
                record(args.stage, 'succeeded', detector=args.detector)
            record('resource_monitor', 'succeeded', **metrics)
        return
    try:
        with progress_run(WORK / 'progress.sqlite3', f'roman_lmc_17det_{args.stage}') as record:
            with resource_log(WORK / f'{args.stage}_resources.csv', working_set_guard=True) as metrics:
                record(args.stage, 'started')
                preflight(record)
                record(args.stage, 'succeeded')
            record('resource_monitor', 'succeeded', **metrics)
    finally:
        archive_results(WORK, OUT)


if __name__ == '__main__':
    main()
