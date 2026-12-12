"""Estimate native-cutout staging headroom before Roman survey acquisition."""
import argparse
import json
from pathlib import Path
import shutil
import statistics

GIB = 1024**3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', type=Path, required=True, help='Existing directory on the staging volume')
    parser.add_argument('--sample', type=Path, required=True, help='Directory of representative native cutouts')
    parser.add_argument('--sample-pattern', default='r*.asdf', help='Glob for representative cutouts')
    parser.add_argument('--visits', type=int, default=8390)
    parser.add_argument('--patches', type=int, default=1)
    parser.add_argument('--parallel-products', type=int, default=3)
    parser.add_argument('--minimum-free-gib', type=float, default=100)
    parser.add_argument('--report-only', action='store_true')
    args = parser.parse_args()
    if not args.stage.is_dir() or min(args.visits,args.patches,args.parallel_products)<=0 or args.minimum_free_gib<0:
        parser.error('Provide an existing staging path and positive visit, patch and product counts')
    sizes = sorted(p.stat().st_size for p in args.sample.glob(args.sample_pattern) if p.is_file())
    if not sizes:
        parser.error('No representative cutouts were found')
    free = shutil.disk_usage(args.stage).free
    median = statistics.median(sizes)
    upper = sizes[int(.95*(len(sizes)-1))]
    # Budget worst-case Level 2 transfers plus an extra copy of retained cutouts
    # for staging or verified archive read-back during a run.
    retained = upper*args.visits*args.patches
    burst = args.parallel_products*300_000_000
    requested = max(args.minimum_free_gib*GIB, 2*retained+burst)
    result = dict(staging=str(args.stage.resolve()),free_gib=free/GIB, sample_cutouts=len(sizes),
                  median_cutout_mib=median/1024**2,sizing_cutout_mib=upper/1024**2,visits=args.visits,
                  patches=args.patches,retained_gib=retained/GIB,required_free_gib=requested/GIB,
                  ready=free>=requested)
    print(json.dumps(result,indent=2))
    if not args.report_only and not result['ready']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
