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
        if path.name.startswith('.') or path.suffix not in ('.csv','.json','.npz') or not path.is_file():
            continue
        name = path.relative_to(analysis)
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
    parser.add_argument('stage',choices=('independent','independent-early','colors','differences','rerank','archive'))
    stage=parser.parse_args().stage
    signal.signal(signal.SIGTERM,stop)
    work=Path('/output')
    analysis=work/'offline-refinement'
    analysis.mkdir(exist_ok=True)
    if stage=='archive':
        archive_results(analysis,Path('/refinement'))
        return
    if stage in ('independent','independent-early'):
        from roman_lmc_offline_leads import run
        if stage=='independent-early':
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
