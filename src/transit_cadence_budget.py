"""Project 1% transit sensitivity under explicit cadence and noise assumptions."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from validate_source import csv_output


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
    args=parser.parse_args()
    with progress_run(args.output/'progress.sqlite3','roman_transit_cadence_budget') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            run(args.input,args.output,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
