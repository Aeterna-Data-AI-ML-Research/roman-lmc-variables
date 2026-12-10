"""Check for newly archived Roman F146 observations without requesting science pixels."""
from datetime import datetime
from io import StringIO
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from astroquery.mast import MastMissions, conf
import numpy as np

from expanded_sample import write_json
from kepler_native_transits import usable_events
from progress import progress_run
from real_photometry import resource_log
from roman_lmc_repeat_field import sample


def covers(region, sky):
    corners = np.array([float(x) for x in re.findall(r'[-+]?\d+(?:\.\d+)?', str(region))]).reshape(-1, 2)
    if len(corners) < 3:
        return False
    corners = (corners - sky) * (3600 * np.array([np.cos(np.deg2rad(sky[1])), 1.]))
    edges = np.roll(corners, -1, axis=0) - corners
    lengths = np.linalg.norm(edges, axis=1)
    distances = (edges[:, 1] * corners[:, 0] - edges[:, 0] * corners[:, 1]) / lengths
    # Approximate the inscribed field by reserving at least a half-diagonal
    # of the 600 pixel patch from all polygon edges.
    return bool((distances > 47).all() or (distances < -47).all())


def exact_kepler_clock(rows, output, record):
    manifest = json.loads(Path('/kepler/manifest.json').read_text())
    q_visit = next(r['visit'] for r in reversed(manifest['verified']) if r['dataset'] == 'N')
    old = [(r['utc'], r['exposure_seconds']) for r in manifest['verified'] if r['visit'] != q_visit]
    all_new = {}
    overlapping = {}
    for r in rows:
        key = str(r['fileSetName']).split('_wfi')[0]
        value = (str(r['exposure_start_time'])[:26] + '+00:00', float(r['exposure_time']))
        all_new[key] = value
        if covers(r['s_region'], manifest['sky_deg']):
            overlapping[key] = value

    origin = datetime.fromisoformat(old[0][0]).timestamp()
    draws = sample(65_536, 731298)
    result = {}
    for name, extra in [('previous', {}), ('including_recent_overlap', overlapping),
                        ('including_every_recent_time', all_new)]:
        epoch = sorted((datetime.fromisoformat(utc).timestamp(), width) for utc, width in [*old, *extra.values()])
        t, width = np.asarray(epoch).T
        t = (t-origin+width/2)/86400
        width /= 86400
        n = sum(usable_events(t, width, *truth) >= 3 for truth in zip(*draws, strict=True))
        result[name] = dict(science_exposures=len(t), three_events=n)
    summary = dict(trials=65_536, recent_products=len(rows), unique_recent_exposures=len(all_new),
                   overlapping_recent_exposures=len(overlapping), clocks=result)
    write_json(output/'recent_kepler_coverage.json', summary)
    record('check_recent_kepler_coverage', 'succeeded', **summary)


def main():
    output = Path('/output')
    queries = [
        ('high_cadence_survey', dict(program=1420)),
        ('recent_science', dict(program_category='SCI')),
        ('recent_commissioning', dict(program_category='COM',
                                       exposure_start_time='>=2026-12-02 00:00:00')),
        ('recent_kepler_all_detectors', dict(program=1043, program_category='COM',
                                             exposure_start_time='>=2026-12-02 00:00:00')),
    ]
    results = {}
    with progress_run(output/'progress.sqlite3', 'roman_depth_live_archive') as record:
        with resource_log(output/'archive_resources.csv', working_set_guard=True) as metrics:
            conf.timeout = 20
            client = MastMissions(mission='roman_wfi')
            for label, filters in queries:
                try:
                    detectors = {} if label == 'recent_kepler_all_detectors' else {'detector': 'WFI01'}
                    limit = 300 if not detectors else 100
                    rows = client.query_criteria(limit=limit, dataset_category='detector',
                                                 optical_element='F146', **detectors, **filters)
                    filename = f'{label}.ecsv'
                    buffer = StringIO()
                    rows.write(buffer, format='ascii.ecsv')
                    with TemporaryDirectory(dir=output) as temp:
                        staged = Path(temp)/filename
                        staged.write_text(buffer.getvalue())
                        staged.replace(output/filename)
                    result = dict(filters=filters, count=len(rows), table=filename, capped=len(rows) == limit)
                except (RuntimeError, ValueError, OSError) as error:
                    result = dict(filters=filters, error=type(error).__name__)
                results[label] = result
                record('inspect_live_mast_response', 'succeeded', label=label, **result)
                if label == 'recent_kepler_all_detectors' and 'table' in result:
                    exact_kepler_clock(rows, output, record)
            write_json(output/'archive_check.json', results)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
