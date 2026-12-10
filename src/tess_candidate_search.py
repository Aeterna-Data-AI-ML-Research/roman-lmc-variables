"""Run the frozen catalog-aware TESS search on a new target-only cohort."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import json
from pathlib import Path
import signal
import sqlite3

import tess_disposition as disposition
from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


BASE = disposition.BASE
NATIVE = disposition.NATIVE
VET = disposition.vet
PREVIOUS = (*disposition.DEVELOPMENT, 'tess-disposition')
PER_SECTOR = 75


def old_targets(archive, previous_searches):
    used = VET.cohort_ids([archive / name for name in PREVIOUS])
    for name in previous_searches:
        used.update(row['tic'] for row in read_targets(archive / name, used, PER_SECTOR))
    return used


def ledger(output, row_stage, batch_stage):
    with sqlite3.connect(f'file:{output / "progress.sqlite3"}?mode=ro', uri=True) as db:
        events = db.execute('SELECT stage,details FROM events WHERE stage IN (?,?) ORDER BY id',
                            (row_stage, batch_stage)).fetchall()
    records = {}
    for stage, raw in events:
        details = json.loads(raw)
        rows = details['rows'] if stage == batch_stage else [details]
        for row in rows:
            if row['tic'] in records and records[row['tic']] != row:
                raise ValueError(f"Conflicting checkpoint for TIC {row['tic']}")
            records[row['tic']] = row
    return records


def acquire(archive, data, output, record, per_sector, previous_searches):
    used = old_targets(archive, previous_searches)
    record('exclude_previous_cohorts', 'succeeded', targets=len(used), cohorts=[*PREVIOUS, *previous_searches])
    manifest = data / 'manifest.json'
    verified = ledger(output, 'verify_candidate_fits', 'verify_candidate_batch')
    if manifest.exists():
        rows = read_targets(data, used, per_sector)
        if (any(verified.get(row['tic']) != row for row in rows)
                or any(not (data / row['product']).is_file() for row in rows)):
            raise ValueError('Existing manifest does not match the verified acquisition ledger')
        record('resume_verified_manifest', 'succeeded', stars=len(rows),
               manifest_sha256=VET.cohort_digest(data))
        return
    rows = list(verified.values())
    prior_counts = Counter(r['sector'] for r in rows)
    if (set(verified) & used or any(s not in BASE.SECTORS or n > per_sector for s, n in prior_counts.items())
            or any(r['cohort'] != 'candidate' or not (data / r['product']).is_file() for r in rows)):
        raise ValueError('Partial acquisition ledger does not match the requested cohort or files')
    used.update(verified)
    for sector in BASE.SECTORS:
        accepted = prior_counts[sector]
        if accepted == per_sector:
            continue
        items = (entry for entry in BASE.get_index(sector, output) if entry[0] not in used)
        with ThreadPoolExecutor(max_workers=12) as pool:
            while accepted < per_sector:
                batch = list(islice(items, min(20, per_sector - accepted)))
                if not batch:
                    raise RuntimeError(f'Sector {sector} yielded only {accepted} eligible stars')
                accepted_batch = []
                for row in pool.map(lambda entry: BASE.fetch_curve(data, sector, entry), batch):
                    if 'status' in row:
                        record('skip_archive_product', 'succeeded', tic=row['tic'], sector=sector,
                               disposition=row['status'], reason=row['reason'])
                        continue
                    row['cohort'] = 'candidate'
                    rows.append(row)
                    accepted += 1
                    used.add(row['tic'])
                    accepted_batch.append(row)
                if accepted_batch:
                    record('verify_candidate_batch', 'succeeded', rows=accepted_batch, sector=sector)
                    if accepted % 100 < len(accepted_batch):
                        print(f'Sector {sector}: {accepted}/{per_sector} verified stars', flush=True)
        record('complete_sector', 'succeeded', sector=sector, stars=accepted)
        print(f'Sector {sector}: {accepted} eligible stars', flush=True)
    serialized = (json.dumps(rows, indent=2, allow_nan=False) + '\n').encode()
    BASE.cache_product(manifest, serialized)
    record('publish_search_manifest', 'succeeded', stars=len(rows),
           manifest_sha256=BASE.digest(serialized))


def read_targets(data, exclude, per_sector):
    rows = json.loads((data / 'manifest.json').read_text())
    counts = Counter(r['sector'] for r in rows if r['cohort'] == 'candidate')
    ids = {r['tic'] for r in rows}
    if (counts != {s: per_sector for s in BASE.SECTORS} or len(rows) != sum(counts.values())
            or len(ids) != len(rows) or ids & exclude):
        raise ValueError('The candidate manifest is not the required disjoint, balanced cohort')
    return rows


def verify_release(archive, catalog, calibration, gate):
    frozen = disposition.verify_frozen(calibration, catalog)
    previous = json.loads(gate.read_text())
    if (previous['model_hashes'] != disposition.model_hashes()
            or previous['catalog_hashes'] != disposition.checksums(catalog)
            or previous['calibration_sha256'] != NATIVE.file_sha(calibration)
            or previous['manifest_sha256'] != VET.cohort_digest(archive / 'tess-disposition')):
        raise ValueError('The original holdout release does not match the frozen model or data')
    tested = previous['trials']
    if (tested != 300 or not previous['passes_gate']
            or previous['recovered'] / tested < NATIVE.TARGET_RECOVERY
            or NATIVE.exact_upper(previous['unmodified_alerts'], tested) >= NATIVE.TARGET_ALERT_UPPER):
        raise ValueError('The original 300-star holdout did not pass both release conditions')
    return frozen


def search(archive, data, catalog, calibration, gate, output, record, per_sector, previous_searches):
    frozen = verify_release(archive, catalog, calibration, gate)
    targets = read_targets(data, old_targets(archive, previous_searches), per_sector)
    catalog_index = disposition.load_catalog(catalog)
    provenance = {'manifest_sha256': VET.cohort_digest(data), 'gate_sha256': NATIVE.file_sha(gate),
                  'calibration_sha256': NATIVE.file_sha(calibration),
                  'model_hashes': disposition.model_hashes(), 'catalog_hashes': disposition.checksums(catalog),
                  'runner_sha256': NATIVE.file_sha(Path(__file__))}
    with sqlite3.connect(f'file:{output / "progress.sqlite3"}?mode=ro', uri=True) as db:
        prior_releases = db.execute("SELECT details FROM events WHERE stage='verify_frozen_release'").fetchall()
    if any(json.loads(raw) != {'stars': len(targets), **provenance} for (raw,) in prior_releases):
        raise ValueError('Previous scores were produced by a different manifest, runner or release')
    done = ledger(output, 'score_fresh_candidate_target', 'score_candidate_batch')
    if set(done) - {star['tic'] for star in targets} or (done and not prior_releases):
        raise ValueError('Partial score ledger does not match the requested cohort')
    record('verify_frozen_release', 'succeeded', stars=len(targets), **provenance)

    def score(star):
        t, flux, error, mag, coverage, channels, crowd = VET.read_channels(data, star)
        result = disposition.evaluate_one(t - t[0], flux, error, channels, crowd, frozen['parity'],
                                          float(t[0]), catalog_index.get(star['tic'], ()))
        kind, reasons = disposition.classify(result, frozen['prior_rule'], frozen['chosen']['rule'])
        fit = result['fit']
        summary = {'tic': star['tic'], 'sector': star['sector'], 'tess_mag': mag,
                   'disposition': kind, 'period_days': fit['period_days'],
                   'epoch_btjd': float(t[0] + fit['epoch_offset_days']), 'duration_hours': fit['duration_hours'],
                   'fractional_depth': fit['native_depth'], 'snr': fit['snr'], 'supported_events': fit['events'],
                   'coverage_fraction': coverage, 'span_days': float(t[-1] - t[0]), 'reasons': reasons}
        return {**summary, **result}

    remaining = iter(star for star in targets if star['tic'] not in done)
    with ThreadPoolExecutor(max_workers=2) as pool:
        while batch := list(islice(remaining, 20)):
            scored = list(pool.map(score, batch))
            record('score_candidate_batch', 'succeeded', rows=scored)
            done.update((row['tic'], row) for row in scored)
            print(f'{len(done)}/{len(targets)} candidate targets scored', flush=True)
    rows = [done[star['tic']] for star in targets]
    counts = Counter(row['disposition'] for row in rows)
    output_report = {'searched': len(rows), 'counts': dict(counts),
                     'unresolved_signals': [r for r in rows if r['disposition'] == 'unresolved_alert'],
                     'known_planets': [r for r in rows if r['disposition'] == 'known_planet'],
                     'rejected_alerts': [r for r in rows if r['disposition'] in ('cataloged_false_signal', 'vetoed')],
                     **provenance}
    write_json(output / 'candidate_scores.json', rows)
    csv_output(output / 'candidate_scores.csv', [
        {k: '; '.join(v) if k == 'reasons' else v for k, v in row.items()
         if k not in ('fit', 'diagnostics', 'match')} for row in rows
    ])
    write_json(output / 'candidate_search.json', output_report)
    record('complete_candidate_search', 'succeeded', stars=len(rows), counts=dict(counts), **provenance)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('acquire','search'))
    parser.add_argument('--archive', type=Path, default=Path('/archive'))
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--catalog', type=Path, default=Path('/catalog'))
    parser.add_argument('--calibration', type=Path, default=Path('/calibration/disposition_calibration.json'))
    parser.add_argument('--gate', type=Path, default=Path('/gate/tess_benchmark.json'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--per-sector', type=int, default=PER_SECTOR)
    parser.add_argument('--previous-search', action='append', default=[])
    args = parser.parse_args()
    if args.per_sector < 1:
        parser.error('--per-sector must be positive')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', f'tess_candidate_search_{args.stage}') as record:
        with resource_log(args.output / 'resources.csv', working_set_guard=True) as metrics:
            if args.stage == 'acquire':
                acquire(args.archive, args.data, args.output, record, args.per_sector, args.previous_search)
            else:
                search(args.archive, args.data, args.catalog, args.calibration, args.gate, args.output,
                       record, args.per_sector, args.previous_search)
        record('resource_monitor','succeeded', **metrics)


if __name__ == '__main__':
    main()
