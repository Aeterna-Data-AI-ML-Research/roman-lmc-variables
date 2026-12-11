"""Run and archive the no-download Roman follow-up stages."""
import argparse
from contextlib import closing
from functools import partial
from pathlib import Path
import signal
import sqlite3
from tempfile import TemporaryDirectory

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_discovery_publish import copy_verified, digest


def archive_results(analysis, output):
    checks = {}
    for path in sorted(analysis.rglob('*')):
        if path.name.startswith('.') or path.suffix not in ('.csv','.json','.npz','.svg') or not path.is_file():
            continue
        name = path.relative_to(analysis)
        if name.parts[0] in ('micro-stamps','micro-headers'):
            continue
        checks[name] = copy_verified(path,output/name)
    with TemporaryDirectory(dir=output) as temp:
        snapshot = Path(temp)/'progress.sqlite3'
        with (closing(sqlite3.connect(f'file:{analysis}/progress.sqlite3?mode=ro',uri=True)) as src,
              closing(sqlite3.connect(snapshot)) as dst):
            src.backup(dst)
            if dst.execute('PRAGMA integrity_check').fetchall()!=[('ok',)]:
                raise ValueError('Refinement SQLite snapshot failed verification')
        checks[Path('progress.sqlite3')] = digest(snapshot)
        snapshot.replace(output/'progress.sqlite3')
        for name,value in checks.items():
            if digest(output/name)!=value:
                raise ValueError(f'Archived result failed readback: {name}')
        manifest = Path(temp)/'SHA256SUMS'
        manifest.write_text(''.join(f'{value}  {name}\n' for name,value in sorted(checks.items())))
        manifest.replace(output/'SHA256SUMS')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('independent','independent-early','colors','differences','rerank',
                                         'archive','confirmation-coverage','confirmation-archive',
                                         'repeat-controls','repeat-geometry','repeat-catalogs','repeat-jackknife',
                                         'repeat-micro-plan','repeat-micro-headers','repeat-micro-acquire',
                                         'repeat-micro-fit','repeat-micro-secondary-plan','repeat-archive'))
    parser.add_argument('--reuse-discovery',action='store_true',help='Reuse the archived discovery stamp decisions')
    parser.add_argument('--stage-free-bytes',type=int,help='Available staging bytes measured on the Docker host')
    parser.add_argument('--all-segments',action='store_true',help='Acquire all late segments after the two longest')
    parser.add_argument('--acquire-limit',type=int,help='Limit acquisition to the first N planned visits')
    args=parser.parse_args()
    stage=args.stage
    signal.signal(signal.SIGTERM,stop)
    work=Path('/output')
    confirmation=stage=='independent' or stage.startswith('confirmation-')
    analysis=work/('repeat-audit' if stage.startswith('repeat-') else
                   'confirmation' if confirmation else 'offline-refinement')
    analysis.mkdir(exist_ok=True)
    if stage in ('archive','confirmation-archive','repeat-archive'):
        archive_results(analysis,Path('/refinement'))
        return
    if stage=='independent':
        from roman_lmc_confirmation import run
        run=partial(run,reuse_discovery=args.reuse_discovery)
    elif stage=='confirmation-coverage':
        from roman_lmc_confirmation_coverage import run
        run=partial(run,host_free_bytes=args.stage_free_bytes)
    elif stage=='repeat-controls':
        from roman_lmc_repeat_controls import run
    elif stage=='repeat-geometry':
        from roman_lmc_repeat_geometry import run
    elif stage=='repeat-catalogs':
        from roman_lmc_repeat_catalogs import run
    elif stage=='repeat-jackknife':
        from roman_lmc_repeat_jackknife import run
    elif stage.startswith('repeat-micro-'):
        from roman_lmc_microstamps import run
        run=partial(run,stage=stage.removeprefix('repeat-micro-'),all_segments=args.all_segments,
                    acquire_limit=args.acquire_limit)
    elif stage=='independent-early':
        from roman_lmc_offline_leads import run
        run=partial(run,block=1)
    elif stage=='colors':
        from roman_lmc_offline_colors import run
    elif stage=='differences':
        from roman_lmc_offline_differences import run
    else:
        from roman_lmc_offline_rerank import run
    with progress_run(analysis/'progress.sqlite3',f'roman_offline_{stage}') as record:
        with resource_log(analysis/f'{stage}_resources.csv',working_set_guard=True) as metrics:
            result=run(work,analysis,Path('/evidence/roman-lmc-discovery'),record)
            write_json(analysis/f'{stage}_report.json',result)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
