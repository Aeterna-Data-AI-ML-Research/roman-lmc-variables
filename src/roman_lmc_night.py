"""Run bounded offline Roman LMC research on the archived 7751 ephemeris."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import signal
import time

import numpy as np

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_publish import copy_verified
from roman_lmc_night_bright import benchmark as run_bright_transits, extract as extract_bright
from roman_lmc_night_pixels import build
from roman_lmc_night_controls import run as run_controls
from roman_lmc_night_covariance import run as run_covariance
from roman_lmc_night_errors import extract as extract_errors, run as run_error_calibration
from roman_lmc_night_transits import run as run_transits
from roman_lmc_night_validation import check_localization,injection_response,learn_reference_correction
from roman_lmc_offline_refinement import archive_results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=int,default=18000)
    parser.add_argument('--trials',type=int,default=20000)
    parser.add_argument('--continue-from',help='Use a previous archived run for the correlated-noise test')
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--transits-only',action='store_true',help='Run the transit benchmark from archived controls')
    mode.add_argument('--bright-transits',action='store_true',help='Screen bright stamp stars and replay the frozen 1% test')
    mode.add_argument('--recalibrate-bright',metavar='BRIGHT_RUN',help='Recalibrate errors and replay the archived bright-star cohort')
    parser.add_argument('--error-components-from',metavar='ERROR_RUN',
                        help='Reuse the verified aperture error components from a matching run')
    args=parser.parse_args()
    if not 0<args.seconds<=18000 or not 1<=args.trials<=20000:
        parser.error('Use at most five hours and 20,000 trials')
    if args.continue_from and not re.fullmatch(r'\d{8}T\d{6}Z',args.continue_from):
        parser.error('Provide an archived run ID')
    if args.recalibrate_bright and not re.fullmatch(r'\d{8}T\d{6}Z',args.recalibrate_bright):
        parser.error('Provide an archived bright-star run ID')
    if args.error_components_from and (not args.recalibrate_bright
                                       or not re.fullmatch(r'\d{8}T\d{6}Z',args.error_components_from)):
        parser.error('--error-components-from requires an archive ID and --recalibrate-bright')
    if (args.transits_only or args.bright_transits or args.recalibrate_bright) and not args.continue_from:
        parser.error('Transit modes require --continue-from')
    evidence = Path('/evidence')
    work=Path('/previous')
    output=Path('/night')
    results=Path('/reported')
    started=time.monotonic()
    current='initialization'
    state=dict(started_utc=datetime.now(timezone.utc).isoformat(),max_runtime_seconds=args.seconds,
               max_trials=args.trials,stages={},status='running')

    def interrupt(signum,_):
        if signum==signal.SIGALRM:
            raise TimeoutError('The allotted research window expired')
        raise InterruptedError('The research run was stopped')

    signal.signal(signal.SIGTERM,interrupt)
    signal.signal(signal.SIGALRM,interrupt)
    signal.setitimer(signal.ITIMER_REAL,args.seconds)

    def publish():
        state.update(elapsed_seconds=time.monotonic()-started,current_stage=current)
        write_json(output/'summary.json',state)

    def run_stage(name,call,record):
        nonlocal current
        current=name
        record(name,'started')
        publish()
        report=call()
        write_json(output/f'{name}.json',report)
        state['stages'][name]=f'{name}.json'
        record(name,'succeeded',report=f'{name}.json')

    def load(path):
        sha(path,retries=5)
        with np.load(path) as npz:
            return {k:npz[k] for k in npz.files}

    def covariance(source,record,verify):
        path=lambda name:archived(source/name) if verify else source/name
        sample=load(path('dense_control_series.npz'))
        controls=json.loads(path('dense_control_catalog.json').read_text())
        target=load(path('native_scene.npz'))
        return run_covariance(output,sample,controls,target,record)

    def components(source, bright_source, record):
        if not args.error_components_from:
            return extract_errors(evidence,work,output,source,bright_source,record)
        prior=Path('/night-archive')/args.error_components_from
        status=json.loads(archived(prior/'summary.json').read_text())
        if (status.get('bright_input') != args.recalibrate_bright
                or status.get('continued_from') != args.continue_from
                or 'bright_error_components' not in status.get('stages',{})):
            raise ValueError('Cached error components must match the bright and control archives')
        for name in ('error_components.npz','error_cohorts.json'):
            copy_verified(archived(prior/name),output/name)
        report=json.loads(archived(prior/'bright_error_components.json').read_text())
        return dict(report,reused_from=args.error_components_from)

    try:
        job='roman_bright_transits' if args.bright_transits else 'roman_7751_overnight'
        if args.recalibrate_bright:
            job='roman_bright_error_calibration'
        with progress_run(output/'progress.sqlite3',job) as record:
            with resource_log(output/'resources.csv',working_set_guard=True) as metrics:
                if args.continue_from:
                    source=Path('/night-archive')/args.continue_from
                    state['continued_from']=args.continue_from
                    if args.recalibrate_bright:
                        bright_source=Path('/night-archive')/args.recalibrate_bright
                        state['bright_input']=args.recalibrate_bright
                        run_stage('bright_error_components',
                                  lambda:components(source,bright_source,record),record)
                        run_stage('bright_error_calibration',lambda:run_error_calibration(output,record),record)
                    elif args.bright_transits:
                        def bright_photometry():
                            nonlocal extraction
                            extraction,report=extract_bright(evidence,work,output,record)
                            return report

                        extraction=None
                        run_stage('bright_photometry',bright_photometry,record)
                        run_stage('bright_transit_benchmark',
                                  lambda:run_bright_transits(source,output,extraction,record),record)
                    elif args.transits_only:
                        run_stage('transit_benchmark',lambda:run_transits(source,output,record),record)
                    else:
                        run_stage('correlated_noise',lambda:covariance(source,record,True),record)
                else:
                    run_stage('native_photometry',lambda:build(evidence,work/'repeat-audit',work,output,record),record)
                    data=load(output/'native_scene.npz')
                    run_stage('source_localization',lambda:check_localization(data,args.trials),record)
                    current='reference_model'
                    record(current,'started')
                    publish()
                    ml,correction=learn_reference_correction(data)
                    write_json(output/'reference_model.json',ml)
                    state['stages']['reference_model']='reference_model.json'
                    record(current,'succeeded',selected_degree=ml['selected_degree'])
                    run_stage('signal_injection',lambda:injection_response(data,correction,ml,args.trials,output),record)
                    run_stage('dense_control_validation',lambda:run_controls(evidence,work,output,data,args.trials,record),record)
                    run_stage('correlated_noise',lambda:covariance(output,record,False),record)
            state['resources']=metrics
            record('resource_monitor','succeeded',**metrics)
        current='complete'
        state['status']='succeeded'
    except BaseException as error:
        state['status']='failed'
        state['error']=str(error)
        raise
    finally:
        signal.setitimer(signal.ITIMER_REAL,0)
        publish()
        if (output/'progress.sqlite3').is_file():
            try:
                archive_results(output,results)
            except Exception as error:
                current='archiving'
                state.update(status='failed',error=str(error))
                publish()
                raise


if __name__=='__main__':
    main()
