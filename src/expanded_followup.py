"""Locally refit the highest-ranked blend from the 33-exposure screen."""

import argparse
import csv
import json
import signal
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from crowded_psf import fit_crowded_scene
from expanded_photometry import (SIZE, common_catalog, fit_block_models, locate_patch, read_frame,
                                 sources, to_epoch)
from expanded_sample import stop
from progress import progress_run
from real_photometry import footprints, resource_log


def load_archive(output):
    report = json.loads((output / 'run.json').read_text())
    with (output / 'variability.csv').open(newline='') as stream:
        target = next((row for row in csv.DictReader(stream)
                       if row['status'] in ('neighbor_not_measurable', 'neighbor_coincident')), None)
    if target is None:
        raise ValueError('The run has no source held for blend review')
    with (output / 'photometry.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    return report, target, rows


def run(data, output, record):
    report, target, rows = load_archive(output)
    manifest = report['visits']
    source_id, neighbor_id = int(target['source_id']), int(target['neighbor_id'])
    record('select_target', 'succeeded', source_id=source_id, neighbor_id=neighbor_id)
    refidx, ref, origin, models, bounds = locate_patch(data, manifest, record)
    frame = read_frame(data / manifest[refidx]['path'], bounds[refidx])
    _, all_reference = sources(frame[0], frame[3], frame[4])
    all_reference += bounds[refidx][:2]
    interior = np.all((all_reference >= origin + 22) & (all_reference < origin + SIZE - 22), axis=1)
    positions = all_reference[interior]
    if len(positions) != report['sources']:
        raise ValueError('Rebuilt reference catalog differs from the archived run')
    psfs, representatives = fit_block_models(data, manifest, bounds, models, ref, positions, record)
    neighbors = common_catalog(all_reference, positions, representatives)
    record('neighbor_catalog', 'succeeded', neighbors=len(neighbors))
    measurements = []
    for block in (1, 2):
        source_rows = [r for r in rows if int(r['source_id']) == source_id and int(r['block']) == block
                       and r['usable'] == 'True']
        source_rows.sort(key=lambda row: float(row['scaled_flux']))
        for state, pair in (('low', source_rows[:2]), ('high', source_rows[-2:])):
            for source in pair:
                visit = source['visit']
                record('local_blend_fit', 'started', visit=visit, state=state)
                m = next(i for i, row in enumerate(manifest) if row['visit'] == visit)
                epoch = [r for r in rows if r['visit'] == visit]
                by_id = {int(r['source_id']): r for r in epoch}
                saved_xy = {k: np.array([float(r['detector_x']), float(r['detector_y'])])
                            for k, r in by_id.items()}
                x, y = np.round(saved_xy[source_id]).astype(int)
                window = (x - 24, y - 24, x + 25, y + 25)
                image, error, dq, mask, _ = read_frame(data / manifest[m]['path'], window)
                offset = np.asarray(report['epoch_diagnostics'][m]['offset_xy'])
                extras = to_epoch(ref, models[m], neighbors) + offset
                extras = np.vstack(([xy for k, xy in saved_xy.items() if k not in (source_id, neighbor_id)], extras))
                extras -= window[:2]
                keep = np.all((extras >= -8) & (extras < 57), axis=1)
                xy = np.array([saved_xy[source_id], saved_xy[neighbor_id]]) - window[:2]
                dq_core = footprints(dq, xy)
                # Use the original relative calibration, recovering the epoch scale from the saved table.
                scale = float(source['flux']) / float(source['scaled_flux'])
                for shift in (0.0, -0.08, 0.08):
                    shifted = xy.copy()
                    shifted[0] += [shift, -shift]
                    result, _ = fit_crowded_scene(image, error, mask, psfs[block], shifted, extras[keep])
                    if not (np.all(result['flags'] == 0) and np.all(np.isfinite(result['reduced_chi2']))):
                        raise ValueError(f'Local fit failed to measure both sources in visit {visit}')
                    row = {'visit': visit, 'block': block, 'state': state, 'target_shift_px': shift,
                           'target_flux': float(result['flux_fit'][0] / scale),
                           'neighbor_flux': float(result['flux_fit'][1] / scale),
                           'target_chi2': float(result['reduced_chi2'][0]),
                           'neighbor_chi2': float(result['reduced_chi2'][1]),
                           'target_dq_core': int(dq_core[0]), 'neighbor_dq_core': int(dq_core[1])}
                    measurements.append(row)
                record('local_blend_fit', 'succeeded', visit=visit, state=state, fits=measurements[-3:])

    lines = []
    for block in (1, 2):
        rows_by_block = [r for r in measurements if r['block'] == block and r['target_shift_px'] == 0]
        means = {state: [float(np.mean([r[key] for r in rows_by_block if r['state'] == state]))
                         for key in ('target_flux', 'neighbor_flux')] for state in ('low', 'high')}
        differences = np.asarray(means['high']) - means['low']
        lines.append(f'| {block} | {differences[0]:+.2f} | {differences[1]:+.2f} | '
                     f'{np.median([r["neighbor_chi2"] for r in rows_by_block]):.2f} |')
    text = (f'# Blend follow-up for source {source_id}\n\n'
            f'The 33-visit screen selected this source for blend review at q={float(target["fdr_q"]):.3g}. '
            f'Its nearest catalog neighbor is source {neighbor_id}, '
            f'{float(target["separation_px"]):.2f} detector pixels away. '
            'Refits used two high and two low measurements per block, selected from the original light curve, '
            'with a nominal position and ±0.08-pixel target position tests.\n\n'
            '| Block | Target high minus low flux | Neighbor high minus low flux | Median neighbor reduced χ² |\n'
            '| --- | ---: | ---: | ---: |\n' + '\n'.join(lines) + '\n\n'
            'The selected high and low visits make the flux differences descriptive. '
            'They are not a new significance test. The source remains a blend-review target under the '
            'original screen. See the per-fit residuals and DQ flags in `blend_followup.csv`.\n')
    with TemporaryDirectory(dir=output, prefix='.blend-followup-') as temp:
        temp = Path(temp)
        with (temp / 'blend_followup.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(measurements[0]))
            writer.writeheader()
            writer.writerows(measurements)
        (temp / 'BLEND_FOLLOWUP.md').write_text(text)
        for name in ('blend_followup.csv', 'BLEND_FOLLOWUP.md'):
            (temp / name).replace(output / name)
    record('write_followup', 'succeeded', source_id=source_id, visits=8, fits=len(measurements))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, stop)
    with progress_run(args.output / 'progress.sqlite3', 'lmc_blend_followup') as record:
        with resource_log(args.output / 'followup_working_set.csv', working_set_guard=True) as resource:
            run(args.data, args.output, record)
        record('resource_monitor', 'succeeded', **resource)


if __name__ == '__main__':
    main()
