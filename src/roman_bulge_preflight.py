"""Check survey availability and record the frozen validation prerequisites."""
import argparse
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astroquery.mast import MastMissions, conf
import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_repeat_field import coverage, sample
from roman_repeated_transits import sha

PROGRAM = 1420
TRIALS = 65_536
SEED = 153071
CADENCE_MINUTES = 12.1


def archive_check(output, record):
    conf.timeout = 30
    client = MastMissions(mission='roman_wfi')
    summary = {}
    for program, label in ((1054, 'commissioning_control'), (PROGRAM, 'science_survey')):
        options = dict(program=program, dataset_category='detector', optical_element='F146')
        if program == 1054:
            options['program_category'] = 'COM'
        rows = client.query_criteria(limit=100, **options)
        buffer = StringIO()
        rows.write(buffer, format='ascii.ecsv')
        name = label + '.ecsv'
        with TemporaryDirectory(dir=output) as tmp:
            staged = Path(tmp)/name
            staged.write_text(buffer.getvalue())
            staged.replace(output/name)
        result = dict(program=program, filters=options, rows=len(rows), capped=len(rows)==100, table=name)
        summary[label] = result
        record('check_f146_detector_product_metadata', 'succeeded', **result)
    if not summary['commissioning_control']['rows']:
        raise ValueError('The known commissioning control returned no products')
    write_json(output/'bulge_archive.json', summary)


def projected_coverage():
    draws = sample(TRIALS, SEED)
    random = np.random.default_rng(SEED+1)
    times = np.arange(0., 14., CADENCE_MINUTES/1440) + 33/86400
    uniform = random.random(len(times))
    results = []
    for days in (3, 5, 7, 14):
        for removed in (0., .10, .20):
            clock = times[(times < days) & (uniform >= removed)]
            counts = {key: [0,0] for key in ('all','under_60_minutes','60_minutes_or_longer')}
            for i in range(0, TRIALS, 2048):
                for key, row in coverage(clock, tuple(x[i:i+2048] for x in draws)).items():
                    counts[key][0] += row['trials']
                    counts[key][1] += row['three_events']
            results.append(dict(days=days, random_loss_probability=removed, retained_visits=len(clock),
                                coverage={k: dict(draws=n, three_events=c) for k,(n,c) in counts.items()}))
    return results


def validate(output, record):
    path = Path('/freeze.json')
    freeze = json.loads(path.read_text())
    archived = json.loads((output/'bulge_archive.json').read_text())
    holdout = json.loads((output/'aperture_holdout_report.json').read_text())
    calibration = Path('/calibration.json')
    if (sha(Path(__file__).with_name('roman_repeated_transits.py')) != freeze['search_source_sha256']
            or sha(calibration) != freeze['calibration_sha256']
            or json.loads(calibration.read_text())[freeze['calibration_arm']]['threshold'] != freeze['score_threshold']):
        raise ValueError('Frozen search or calibration changed')
    control_target = int(np.ceil(np.log(.05) / np.log1p(-freeze['release_false_alert_upper_95_maximum'])))
    target = holdout['target']
    passing = []
    for radius, durations in holdout['methods'].items():
        for duration, groups in durations.items():
            held = groups['held_out']
            if (held['median_star_control_rms'] is not None and held['median_star_control_rms'] <= target
                    and held['median_star_formal_error'] <= target):
                passing.append(dict(radius=radius, duration_minutes=duration))
    source_rows = archived['science_survey']['rows']
    # Empty archive queries have no exposure times, footprints, or pixel-level controls.
    blocked = 'waiting_for_survey_products' if not source_rows else 'needs_observed_footprint_selection'
    status = dict(program=PROGRAM, frozen_search_sha256=freeze['search_source_sha256'],
                  freeze_sha256=sha(path), frozen_calibration_sha256=sha(calibration),
                  score_threshold=freeze['score_threshold'], period_days=freeze['period_days'],
                  injected_depth=freeze['injected_depth'], duration_bins_hours=freeze['duration_report_bins_hours'],
                  release_recovery_minimum=freeze['release_recovery_minimum'],
                  release_false_alert_upper_95_maximum=freeze['release_false_alert_upper_95_maximum'],
                  minimum_independent_controls_if_zero_alerts=control_target,
                  available_survey_detector_rows=source_rows, independent_validation=blocked,
                  new_extraction_selected=False, development_groups_at_precision_target=passing,
                  measured_recovery=None, measured_false_alerts=None)
    write_json(output/'survey_validation_status.json', status)
    record('check_frozen_independent_validation_prerequisites', 'succeeded', **status)
    projection = dict(planning_only=True, observed_coverage=False, cadence_minutes=CADENCE_MINUTES,
                      sample_seed=SEED, windows=projected_coverage())
    write_json(output/'bulge_cadence_projection.json', projection)
    record('project_survey_cadence_only', 'succeeded', windows=len(projection['windows']), draws=TRIALS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('archive','validation'))
    args = parser.parse_args()
    output = Path('/output')
    with progress_run(output/'progress.sqlite3', 'roman_bulge_'+args.stage) as record:
        with resource_log(output/(args.stage+'_resources.csv'), working_set_guard=True) as metrics:
            (archive_check if args.stage == 'archive' else validate)(output, record)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
