"""Verify detector archives and report the frozen acquisition and recovery gates."""

import csv
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import sqlite3
from contextlib import closing
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import beta

from expanded_sample import write_json
from roman_dense_cutouts import sha
from roman_lmc_17det_core import DETECTORS, PURGED_LIMIT_BYTES, STAGING_CAP_BYTES, tree_bytes, verify_visit_groups
from roman_lmc_discovery_publish import copy_verified

WORK, OUT = Path('/night'), Path('/reported')
COLUMNS = (
    'detector','eligible_pool','scored_stars','median_qual_err','median_studentized_ptp','median_depth_err_pp',
    'covered_1pct_recovery','all_trial_1pct_recovery','known_ephemeris_recovery',
    'raw_alerts_pre_veto','track1_vetted_alerts','track2_routed_candidates',
)


def read_json(path):
    def reject(value):
        raise ValueError(f'Nonfinite JSON metric {value} in {path}')
    return json.loads(path.read_text(), parse_constant=reject)


def file_digests(root, names):
    """Read archive hashes concurrently while the numerical scorer stays single-threaded."""
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(names, pool.map(sha, (root/name for name in names)), strict=True))


def archived_detectors(ledger, visit_groups):
    source = f'file:{ledger}?mode=ro&immutable=1'
    manifests, purged = {}, {}
    with closing(sqlite3.connect(source, uri=True)) as db:
        if db.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
            raise ValueError('Sweep SQLite integrity check failed')
        for (details,) in db.execute("SELECT details FROM events WHERE stage='detector_archive_verified' "
                                     "AND status='succeeded' ORDER BY id"):
            checkpoint = json.loads(details)
            manifests[checkpoint['detector']] = checkpoint
        for (details,) in db.execute("SELECT details FROM events WHERE stage='detector_staging_purged' "
                                     "AND status='succeeded' ORDER BY id"):
            checkpoint = json.loads(details)
            purged[checkpoint['detector']] = checkpoint['bytes_after']
    verify_visit_groups(visit_groups)
    reports, stats = [], []
    expected = set(visit_groups['search'])
    for detector in DETECTORS:
        if detector not in manifests:
            continue
        folder = OUT/'detectors'/detector
        checkpoint = manifests[detector]
        if checkpoint['bytes_before']>STAGING_CAP_BYTES or purged.get(detector,PURGED_LIMIT_BYTES)>=PURGED_LIMIT_BYTES:
            raise ValueError(f'{detector} has no valid staging purge checkpoint')
        paths = {p.relative_to(folder).as_posix() for p in folder.rglob('*')
                 if p.is_file() and not p.name.startswith('.')}
        if paths != checkpoint['sha256'].keys():
            raise ValueError(f'{detector} archive has missing or extra files')
        for name, digest in file_digests(folder, sorted(paths)).items():
            if checkpoint['sha256'][name] != digest:
                raise ValueError(f'{detector} archive checksum differs for {name}')
        report = read_json(folder/'results'/'detector_summary.json')
        rows = read_json(folder/'results'/'candidate_dispositions.json')
        freeze = read_json(folder/'cohort_freeze.json')
        cohort = {r['source'] for r in freeze['targets']}
        with (folder/'results'/'unmodified_light_curves.csv').open() as stream:
            curves = list(csv.DictReader(stream))
        stored = {(int(r['source']),r['visit']) for r in curves}
        if len(stored)!=len(curves) or stored != {(source,visit) for source in cohort for visit in expected}:
            raise ValueError(f'{detector} light curves differ from the frozen source and search visit grid')
        if len(rows) != report['scored_stars'] or report['detector'] != detector:
            raise ValueError(f'{detector} candidate disposition counts differ')
        reports.append(report)
        stats.extend(rows)
    return reports, stats


def pooled(reports, rows):
    if not rows:
        raise ValueError('No verified detector results are available')
    numerators, denominators, all_trials, oracle = np.array([
        [r['covered_recovered'],r['covered'],r['total_trials'],r['exact_recovered']] for r in rows
    ]).T
    rng = np.random.default_rng(1018)
    stars = rng.integers(0,len(rows),size=(4096,len(rows)))
    recovery = numerators[stars].sum(axis=1)/denominators[stars].sum(axis=1)
    alerts = sum(r['track']=='TRANSIT_ECLIPSE_CANDIDATE' for r in rows)
    upper = float(beta.ppf(.95,alerts+1,len(rows)-alerts)) if alerts<len(rows) else 1.
    values = dict(detector='Pooled', eligible_pool=sum(r['eligible_pool'] for r in reports), scored_stars=len(rows),
                  median_qual_err=float(np.median([r['qualification_error'] for r in rows])),
                  median_studentized_ptp=float(np.median([r['point_to_point'] for r in rows])),
                  median_depth_err_pp=100*float(np.median([r['median_formal_depth_error'] for r in rows])),
                  covered_1pct_recovery=float(numerators.sum()/denominators.sum()),
                  all_trial_1pct_recovery=float(numerators.sum()/all_trials.sum()),
                  known_ephemeris_recovery=float(oracle.sum()/denominators.sum()),
                  raw_alerts_pre_veto=sum(r['raw_alert'] for r in rows), track1_vetted_alerts=alerts,
                  track2_routed_candidates=sum(r['track']=='PERIODIC_OR_EB_CANDIDATE' for r in rows),
                  recovery_star_cluster_bootstrap_95=np.quantile(recovery,[.025,.975]).tolist(),
                  track1_one_sided_95_clopper_pearson_upper=upper)
    return values


def write_status(visit_groups, record):
    """Seal the discovery-pass results before any independent confirmation pixels."""
    reports, rows = archived_detectors(WORK/'progress.sqlite3', visit_groups)
    combined = pooled(reports, rows)
    completed = [r['detector'] for r in reports]
    candidates = [dict(row,detector=report['detector']) for report in reports
                  for row in read_json(OUT/'detectors'/report['detector']/'results'/'candidate_dispositions.json')
                  if row['track'] in ('TRANSIT_ECLIPSE_CANDIDATE','PERIODIC_OR_EB_CANDIDATE')]
    summary = dict(completed_detectors=completed, detectors=reports, pooled=combined,
                   sweep_complete=tuple(completed)==DETECTORS, independent_confirmation='pending',
                   discovery_candidates=len(candidates))
    write_json(OUT/'summary.json',summary)
    confirmed_gate = summary['sweep_complete']
    if confirmed_gate:
        write_json(OUT/'confirmation_freeze.json',dict(candidates=candidates,
                   visit_groups={k:visit_groups[k] for k in ('confirmation_late','confirmation_early')},
                   familywise_alpha=.05/max(len(candidates),1),block_minutes=[30,60,120]))
    with TemporaryDirectory(dir=OUT) as scratch:
        report = Path(scratch)/'REPORT.md'
        headers = '| ' + ' | '.join(COLUMNS) + ' |'
        divider = '| ' + ' | '.join('---' for _ in COLUMNS) + ' |'
        table = ['| ' + ' | '.join(f'{r[k]:.5g}' if isinstance(r[k],float) else str(r[k]) for k in COLUMNS) + ' |'
                 for r in [*reports,combined]]
        text = ['# Roman Dataset M discovery sweep','',f'{len(reports)} of 17 detectors verified. '
                'This table uses the standalone frozen WCS aperture search.', '',headers,divider,*table,'',
                'The pooled recovery interval resamples stars. The exact alert bound counts each unmodified star once. '
                'Candidate flags remain pending independent confirmation and catalog vetting.']
        report.write_text('\n'.join(text)+'\n')
        report.replace(OUT/'REPORT.md')
    record('standalone_sweep_report','succeeded',detectors=len(reports),candidates=len(candidates))


def seal_status():
    """Archive the full live ledger and a manifest after the reporting transaction closes."""
    with TemporaryDirectory(dir=OUT) as scratch:
        temporary = Path(scratch)
        ledger = temporary/'run.sqlite3'
        with (closing(sqlite3.connect(f'file:{WORK}/progress.sqlite3?mode=ro',uri=True)) as src,
              closing(sqlite3.connect(ledger)) as dst):
            src.backup(dst)
            if dst.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
                raise ValueError('Full sweep SQLite snapshot failed verification')
        ledger.replace(OUT/'run.sqlite3')
    names = sorted(p.relative_to(OUT).as_posix() for p in OUT.rglob('*')
                   if p.is_file() and not p.name.startswith('.') and p.name!='RUN_SHA256SUMS')
    evidence = file_digests(OUT, names)
    with TemporaryDirectory(dir=OUT) as scratch:
        file = Path(scratch)/'RUN_SHA256SUMS'
        file.write_text(''.join(f'{value}  {name}\n' for name,value in sorted(evidence.items())))
        file.replace(OUT/'RUN_SHA256SUMS')


def verify_status(visit_groups):
    expected = {}
    for line in (OUT/'RUN_SHA256SUMS').read_text().splitlines():
        checksum,name = line.split('  ',1)
        entry = Path(name)
        if entry.is_absolute() or '..' in entry.parts or name in expected:
            raise ValueError(f'Invalid sweep manifest entry {name}')
        expected[name] = checksum
    actual = {p.relative_to(OUT).as_posix() for p in OUT.rglob('*')
              if p.is_file() and not p.name.startswith('.') and p.name!='RUN_SHA256SUMS'}
    if set(expected)!=actual or file_digests(OUT, sorted(actual))!=expected:
        raise ValueError('Sweep archive manifest read-back failed')
    reports,rows = archived_detectors(OUT/'run.sqlite3',visit_groups)
    summary = read_json(OUT/'summary.json')
    if summary['detectors'] != reports or summary['pooled'] != pooled(reports,rows):
        raise ValueError('Reported metrics differ from the archived detector rows')
    staging = WORK/'staging'
    if staging.exists() and tree_bytes(staging)>=PURGED_LIMIT_BYTES:
        raise ValueError('Detector staging still exceeds the 50 MiB purge limit')
    if summary['independent_confirmation']=='complete':
        verification = read_json(OUT/'holdout-native'/'acquisition.json')
        held = {r['visit'] for r in verification['products']}
        allowed = set(visit_groups['confirmation_late']) | set(visit_groups['confirmation_early'])
        if not held.issubset(allowed) or held & set(visit_groups['search']):
            raise ValueError('Archived confirmation acquired pixels outside the sealed holdout clock')
        read_json(OUT/'independent_confirmation.json')
        read_json(OUT/'catalog_vetting.json')
        if any((WORK/name).exists() for name in ('confirmation-staging','q-staging')):
            raise ValueError('Temporary confirmation or Dataset Q staging is still present')
    print(json.dumps(dict(files_verified=len(expected), sqlite_integrity='ok',
                          detectors=len(reports), sweep_complete=summary['sweep_complete'],
                          independent_confirmation=summary['independent_confirmation']),indent=2))


def finish_confirmation(record):
    confirmation = read_json(OUT/'independent_confirmation.json')
    vetting = read_json(OUT/'catalog_vetting.json')
    if confirmation['freeze_sha256']!=vetting['freeze_sha256']:
        raise ValueError('Confirmation and catalog archives have different frozen candidates')
    dispositions = vetting['results']
    summary = read_json(OUT/'summary.json')
    summary['independent_confirmation'] = 'complete'
    summary['known_variable_recoveries'] = sum(r['qualification']=='KNOWN_VARIABLE_RECOVERY' for r in dispositions.values())
    summary['novel_confirmed_discoveries'] = sum(r['qualification']=='NOVEL_CONFIRMED_DISCOVERY' for r in dispositions.values())
    for staging, destination in (('confirmation-staging','holdout-native'),('q-staging','dataset-q')):
        root = WORK/staging
        archive = OUT/destination
        saved = {p.relative_to(root).as_posix():copy_verified(p,archive/p.relative_to(root))
                 for p in root.rglob('*') if p.is_file() and not p.name.startswith('.')}
        if not saved or any(sha(archive/name)!=digest for name,digest in saved.items()):
            raise ValueError(f'{staging} archive did not verify before cleanup')
        record('confirmation_archive_verified','succeeded',stage_name=staging,sha256=saved)
        shutil.rmtree(root)
    report = (OUT/'REPORT.md').read_text().split('\n## Independent confirmation',1)[0]
    rows = ['','## Independent confirmation','',
            '| Source | Disposition | Period (h) | Block p values | Neighbor leakage | Q bands |',
            '| --- | --- | ---: | --- | ---: | --- |']
    for row in confirmation['results']:
        key = f'{row["detector"]}-{row["source"]}'
        result = dispositions[key]
        p_values = ', '.join(f'{test["p_one_sided"]:.4g}' for test in row.get('block_sign_tests',())) or 'n/a'
        leakage = row.get('neighbor_leakage_fraction')
        leakage_label = f'{100*leakage:.2f}%' if leakage is not None else 'n/a'
        period = f'{row["period_hours"]:.4f}' if 'period_hours' in row else 'n/a'
        bands = ', '.join(k for k,v in result['q_photometry'].items() if v['status']=='measured') or 'n/a'
        rows.append(f'| {key} | {result["qualification"]} | {period} | {p_values} | {leakage_label} | {bands} |')
    rows.extend(['','Full centroid, field-control, catalog astrometry, AB magnitude, and color records are in the JSON archive.'])
    with TemporaryDirectory(dir=OUT) as scratch:
        temporary = Path(scratch)/'REPORT.md'
        temporary.write_text(report.rstrip()+'\n'+'\n'.join(rows)+'\n')
        temporary.replace(OUT/'REPORT.md')
    write_json(OUT/'summary.json',summary)
