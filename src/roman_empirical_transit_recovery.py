"""Test Roman transit sensitivity using noise measured on the 72-visit patch."""

import argparse
import csv
from dataclasses import asdict,replace
import json
from pathlib import Path
import signal

import numpy as np

from expanded_sample import stop,write_json
from progress import progress_run
from real_photometry import resource_log
from roman_repeated_transits import (CADENCE, DEPTH, PERIOD, SEASON, SHORT_PERIOD, Profile,
                                    evidence, run_trials, sha, tally)
from validate_source import csv_output

PRECISION_LIMIT = .007
RED_STRESS_FLOOR = .003
DILUTED_DEPTH_FRACTION = .90
SEED = 80731


def measurements(path,method):
    with path.open(newline='') as stream:
        return {row['star']:row for row in csv.DictReader(stream) if row['method']==method}


def profile(row,visits):
    # Use at least the propagated uncertainty even if a short-run MAD is small.
    white = max(float(row['point_to_point']),float(row['formal_noise']))
    total = float(row['rms'])
    red = float(np.sqrt(max(0.,total**2-white**2)))
    return Profile(row['star'],'isolated',white,red,DILUTED_DEPTH_FRACTION,1-int(row['valid'])/visits)


def benchmark(source,calibration_path,output,record,size):
    tuning_path = source/'followup-tuning/tuning_precision.csv'
    validation_path = source/'followup-validation/new_visits_precision.csv'
    report_path = source/'followup-validation/longer_precision_report.json'
    report = json.loads(report_path.read_text())
    if report['visits']!=72 or report['frozen_method']!='forced_4p25':
        raise ValueError('Use the frozen 72-visit Roman aperture validation')
    method = report['frozen_method']
    development = measurements(tuning_path,method)
    holdout = measurements(validation_path,method)
    selected = {star for star,row in development.items()
                if row['coverage_ok']=='True' and float(row['formal_noise'])<=PRECISION_LIMIT}
    visits = report['visits']//2
    pool = [profile(row,visits) for row in holdout.values() if row['coverage_ok']=='True']
    focused = [p for p in pool if p.star in selected]
    if not focused:
        raise ValueError('No preselected stars have usable noise measurements in the new visits')
    threshold = json.loads(calibration_path.read_text())['isolated_precision']['threshold']
    evidence_hashes = {p.name:sha(p) for p in (tuning_path,validation_path,report_path,calibration_path)}
    record('freeze_empirical_recovery_test','succeeded',threshold=threshold,selected_stars=sorted(selected),
           usable_selected=[x.star for x in focused],evidence_sha256=evidence_hashes)
    stress = [replace(p,red=max(p.red,RED_STRESS_FLOOR)) for p in focused]
    settings = (
        ('all_measured_broad',pool,PERIOD),
        ('selected_broad',focused,PERIOD),
        ('selected_short',focused,SHORT_PERIOD),
        ('selected_short_red_floor',stress,SHORT_PERIOD),
    )
    results = {}
    for label,population,period_range in settings:
        rows = run_trials(population,'measured',label,size,record,period_range=period_range,seed=SEED)
        evidence(rows,threshold)
        csv_output(output/f'{label}_trials.csv',rows)
        counts = tally(rows)
        per_star = {p.star:tally(group) for p in population
                    if (group := [row for row in rows if row['profile_star']==p.star])}
        results[label] = {'period_days':period_range,'profiles':[asdict(p) for p in population],
                          'totals':counts,'per_star':per_star}
        record('evaluate_empirical_simulation','succeeded',experiment=label,**counts)
    write_json(output/'roman_empirical_transit_report.json',{
        'simulation_only':True,'real_release':False,'input_visits':report['visits'],
        'season_days':SEASON,'cadence_minutes':CADENCE*1440,'injected_depth':DEPTH,
        'threshold':threshold,'development_formal_noise_limit':PRECISION_LIMIT,
        'nominal_dilution_factor':DILUTED_DEPTH_FRACTION,'stress_red_floor':RED_STRESS_FLOOR,
        'preselected_stars':sorted(selected),'evidence_sha256':evidence_hashes,'experiments':results,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path('/input'))
    parser.add_argument('--calibration',type=Path,default=Path('/calibration/frozen_calibration.json'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--trials',type=int,default=400)
    args = parser.parse_args()
    if args.trials<1:
        parser.error('--trials must be positive')
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','roman_empirical_transit_recovery') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            benchmark(args.input,args.calibration,args.output,record,args.trials)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
