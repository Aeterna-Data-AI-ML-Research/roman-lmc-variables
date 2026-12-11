"""Prepare checksummed Roman figure inputs and render the publication package."""
import argparse
from pathlib import Path
import signal

from expanded_sample import stop
from progress import progress_run
from real_photometry import resource_log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('prepare','render'))
    stage = parser.parse_args().stage
    signal.signal(signal.SIGTERM,stop)
    work = Path('/night')
    with progress_run(work/'progress.sqlite3',f'roman_lmc_graphics_{stage}') as record:
        with resource_log(work/f'{stage}_resources.csv',working_set_guard=True) as resources:
            if stage=='prepare':
                from roman_lmc_graphics_inputs import prepare
                prepare(record)
            else:
                from roman_lmc_graphics_render import render
                render(record)
        record('resource_monitor','succeeded',**resources)


if __name__=='__main__':
    main()
