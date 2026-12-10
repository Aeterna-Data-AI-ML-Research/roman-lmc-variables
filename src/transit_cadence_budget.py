"""Project 1% transit sensitivity under explicit cadence and noise assumptions."""

import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


SURVEY_STATISTIC_THRESHOLD = 8.


def survey_coverage():
    """Compare coverage rules on an idealized high-cadence F146 season."""
    cadence = 12.1 / 60
    season = 70.5 * 24
    observations = np.arange(0, season, cadence)
    phases = (np.arange(1024) + .5) / 1024
    rows = []
    for period_days in (.8, 1., 2., 3., 5.):
        period = period_days * 24
        centers = (phases[:, None] + np.arange(int(season / period) + 1)) * period
        for duration in (.5, 1., 2.):
            for rule, shoulder, minimum in (('commissioning', 1., 3), ('wider_baseline', 1.5, 2)):
                edges = (-shoulder * duration, -duration / 2, duration / 2, shoulder * duration)
                cuts = [np.searchsorted(observations, centers + edge) for edge in edges]
                left, inside, right = np.diff(cuts, axis=0)
                sampled = (inside >= max(minimum, .65 * duration / cadence)) & (
                    np.minimum(left, right) >= max(2, .65 * duration / (2 * cadence)))
                counts = sampled.sum(axis=1)
                rows.append({'period_days':period_days, 'duration_hr':duration, 'rule':rule,
                             'median_usable_events':float(np.median(counts)),
                             'phase_fraction_with_three_events':float(np.mean(counts >= 3))})
    return rows


def events_needed(gain, correlation, target_snr):
    """Project repeats with an equal pairwise correlation of event noise."""
    if gain <= 0:
        return None
    ideal = (target_snr / gain)**2
    ceiling = 1 - ideal * correlation
    return max(3, int(np.ceil(ideal * (1 - correlation) / ceiling))) if ceiling > 0 else None


def dense_budget(source, output, record):
    benchmark = json.loads((source/'roman_dense_readiness.json').read_text())
    methods = dict.fromkeys(('joint_local_native', 'joint_local_decimated', benchmark['development_selected']))
    target_snr = SURVEY_STATISTIC_THRESHOLD + norm.ppf(.8)
    rows = []
    for method in methods:
        gains = defaultdict(list)
        with (source / f'holdout_{method}_trials.csv').open(newline='') as stream:
            for trial in csv.DictReader(stream):
                if float(trial['depth']) == .01:
                    key = trial['kind'], float(trial['duration_hr']), trial['star']
                    gains[key].append(float(trial['matched_snr_gain']))
        groups = defaultdict(list)
        for (kind, duration, _), values in gains.items():
            groups[kind, duration].append(float(np.median(values)))
        for (kind, duration), values in sorted(groups.items()):
            for correlation in (0., .05):
                repeats = [events_needed(gain, correlation, target_snr) for gain in values]
                finite = [value for value in repeats if value is not None]
                rows.append({'method':method, 'cadence_minutes':benchmark['holdout'][method]['median_minutes'],
                             'kind':kind, 'duration_hr':duration, 'stars_with_evaluable_trials':len(values),
                             'median_single_event_snr_gain':float(np.median(values)),
                             'assumed_event_noise_correlation':correlation,
                             'stars_with_finite_repeat_requirement':len(finite),
                             'median_events_needed_among_finite':float(np.median(finite)) if finite else None,
                             'fraction_reaching_target_with_15_events':sum(n <= 15 for n in finite)/len(values),
                             'fraction_reaching_target_with_70_events':sum(n <= 70 for n in finite)/len(values)})
    coverage = survey_coverage()
    csv_output(output/'roman_repeat_budget.csv', rows)
    csv_output(output/'roman_survey_window_coverage.csv', coverage)
    write_json(output/'roman_survey_readiness_projection.json', {
        'input_visits':benchmark['visits'], 'projection_only':True, 'uses_fixed_injected_ephemerides':True,
        'commissioning_threshold_snr':4.4, 'survey_planning_threshold_snr':SURVEY_STATISTIC_THRESHOLD,
        'target_power':.8,
        'assumed_survey_cadence_minutes':12.1, 'assumed_season_days':70.5,
        'coverage_assumes_no_gaps_or_pixel_masks':True, 'repeat_budget':rows, 'survey_coverage':coverage,
    })
    record('project_repeat_sensitivity','succeeded',visits=benchmark['visits'], rows=len(rows),
           planned_window_checks=len(coverage))


def run(source, output, record):
    report=json.loads((source/'lmc_readiness.json').read_text())
    psf=next(row for row in report['noise'] if row['method']=='psf')
    white=psf['noise_floor']
    with (source/'transit_trials.csv').open() as stream:
        thresholds=[float(r['blind_threshold_snr']) for r in csv.DictReader(stream)
                    if r['method']=='psf' and r['blind_threshold_snr']]
    threshold=float(np.median(thresholds))
    power_target=.8
    depth=.01
    required_z=threshold+float(norm.ppf(power_target))
    record('cadence_budget_inputs','succeeded',white_assumption=white,
           blind_z=threshold,target_power=power_target,depth=depth)
    rows=[]
    for cadence in (2,12):
        for duration in (1,2):
            n=duration*60//cadence
            white_event=white*np.sqrt(1/n+1/(3*n))
            for correlated in (0.,.003,.01):
                event_noise=float(np.hypot(white_event,correlated))
                min_repeats=int(np.ceil((required_z*event_noise/depth)**2))
                for repeats in (1,3,10):
                    snr=depth*np.sqrt(repeats)/event_noise
                    rows.append({'cadence_minutes':cadence,'duration_hours':duration,'in_transit_samples':n,
                                 'out_of_transit_samples':3*n,'per_transit_correlated_floor':correlated,
                                 'event_relative_uncertainty':event_noise,'observed_transits':repeats,
                                 'signal_to_noise':float(snr),'power_under_assumptions':float(norm.sf(threshold-snr)),
                                 'completed_transits_for_80pct_power':min_repeats,
                                 'required_event_uncertainty_for_80pct_power':float(depth*np.sqrt(repeats)/required_z)})
    csv_output(output/'cadence_budget.csv',rows)
    write_json(output/'cadence_budget.json',{'input':'LMC independent PSF noise controls',
        'assumed_independent_per_exposure_noise':white,'assumed_blind_threshold_snr':threshold,
        'assumed_independent_transits':True,'depth':depth,'power_target':power_target,'scenarios':rows})
    record('write_cadence_budget','succeeded',scenarios=len(rows))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path('/input'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--dense',action='store_true')
    args=parser.parse_args()
    with progress_run(args.output/'progress.sqlite3','roman_transit_cadence_budget') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            budget = dense_budget if args.dense else run
            budget(args.input,args.output,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
