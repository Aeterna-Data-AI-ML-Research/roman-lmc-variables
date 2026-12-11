"""Stage the WFI09 alert audit, development freeze, and fresh validation."""
import argparse
import json
import signal
from pathlib import Path

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_followup_pixels import WORK, extract, source_split
from roman_lmc_offline_refinement import archive_results

RESULTS = Path('/reported')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('develop','freeze','holdout'))
    stage=parser.parse_args().stage
    signal.signal(signal.SIGTERM,stop)
    with progress_run(WORK/'progress.sqlite3',f'wfi09_followup_{stage}') as record:
        with resource_log(WORK/f'{stage}_resources.csv',working_set_guard=True) as resource:
            record(stage,'started')
            split=source_split()
            if stage=='develop':
                write_json(WORK/'split.json',split)
                report=extract(stage,split[stage],record)
            else:
                from roman_lmc_followup_scoring import freeze, validate
                report=(freeze if stage=='freeze' else validate)(split,record)
            write_json(WORK/f'{stage}_report.json',report)
            record(stage,'succeeded',report=f'{stage}_report.json')
        record('resource_monitor','succeeded',**resource)
    archive_results(WORK,RESULTS)


if __name__=='__main__':
    main()
