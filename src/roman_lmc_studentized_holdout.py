"""Plan and run the frozen studentized WFI09 transit holdout."""
import argparse
import json
from pathlib import Path
import shutil
import signal

import asdf
from astropy.stats import sigma_clipped_stats
import numpy as np
from photutils.psf import ImagePSF
from scipy.spatial import cKDTree

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import SATURATION, batch_apertures, save_npz
from roman_lmc_night_transits import (
    DURATIONS, EXPOSURE, INJECTION_DURATIONS, INJECTION_PERIODS, PERIODS, PHASES, TRIALS,
    randomized_parameters,
)
from roman_lmc_offline_refinement import archive_results

EVIDENCE = Path('/evidence')
PREVIOUS = Path('/previous')
ARCHIVE = Path('/night-archive/20261211T043617Z')
WORK = Path('/night')
RESULTS = Path('/reported')
STAMPS = WORK/'micro-stamps'
AUDIT = EVIDENCE/'repeat-audit'
HEADERS = PREVIOUS/'repeat-audit'/'micro-headers'
DISCOVERY = Path('/discovery-data/r0101802001001001001_0001_wfi09_f146_cal.asdf')
DISCOVERY_SHA = '2d94db4cf377f015504980ae15cf547b888d349177c1e3868fee393cbee5d254'
N = 300
RESERVE = 80
HALF = 16
SIDE = 2*HALF+1
MAX_ERR = .008
MAX_CROWDING = .12
EXCLUSION_ARCSEC = 6.
SIZE = 4088
GIB = 1024**3


def code_hashes():
    dependencies = ('roman_lmc_night_transits.py', 'roman_lmc_night_errors.py',
                    'roman_lmc_microstamps_secondary.py', 'roman_lmc_offline_colors.py',
                    'roman_visit_precision.py', 'roman_lmc_studentized_holdout.py')
    return {name: sha(Path(__file__).with_name(name)) for name in dependencies}


def model_arrays():
    models = {}
    for patch in ('wfi09-development', 'wfi09-fresh', 'wfi09-holdout'):
        path = PREVIOUS/f'{patch}_pixels.npz'
        meta = json.loads(archived(EVIDENCE/f'{patch}_extraction.json').read_text())
        if sha(path) != meta['checkpoint_sha256']:
            raise ValueError(f'{patch} discovery PSF archive changed')
        with np.load(path) as saved:
            models[patch] = ImagePSF(saved['fitted'], oversampling=4)
    return models


def static_catalog(models, excluded, reference_points, record):
    if sha(DISCOVERY) != DISCOVERY_SHA:
        raise ValueError('Reference discovery image checksum differs')
    with asdf.open(DISCOVERY, lazy_load=True) as item:
        r = item['roman']
        wcs = r['meta']['wcs']
        if (str(r['meta']['observation']['visit_id']), str(r['meta']['instrument']['detector']),
            str(r['meta']['instrument']['optical_element'])) != ('0101802001001001001', 'WFI09', 'F146'):
            raise ValueError('Unexpected planning reference image')
        image, err, dq = (np.asarray(r[k]) for k in ('data', 'err', 'dq'))
    bad = (dq != 0) | ~np.isfinite(image) | ~np.isfinite(err) | (err <= 0)
    detections, brightness = [], []
    for y in range(0, SIZE, 1024):
        for x in range(0, SIZE, 1024):
            x0,y0 = max(0,x-24),max(0,y-24)
            region = np.s_[y0:min(SIZE,y+1048),x0:min(SIZE,x+1048)]
            sky = image[region]
            mask = bad[region]
            _, level, scatter = sigma_clipped_stats(sky, mask=mask)
            cat, local = sources(np.where(mask, 0., sky-level), mask, scatter)
            detector = local+[x0,y0]
            owned = ((detector >= [x,y]) & (detector < [x+1024,y+1024])).all(axis=1)
            detections.extend(detector[owned])
            brightness.extend(np.maximum(np.asarray(cat['flux'], dtype=float)[owned], 0.))
        record('discovery_catalog_checkpoint','succeeded',detector_rows=min(y+1024,SIZE),sources=len(detections))
    xy, bright = np.asarray(detections), np.asarray(brightness)
    tree = cKDTree(xy)
    inner = np.flatnonzero(((xy >= HALF+4) & (xy < SIZE-HALF-4)).all(axis=1) & (bright > 0))
    # A target with a bright neighbor in the sky annulus fails the same 12-pixel isolation limit.
    neighbors = tree.query_ball_point(xy[inner],12.)
    crowding = np.array([bright[ids].sum() for ids in neighbors])/bright[inner]-1.
    inner = inner[crowding <= MAX_CROWDING]
    crowding = crowding[crowding <= MAX_CROWDING]
    world = np.array(wcs(*xy.T)).T
    sky_scale = np.array([np.cos(np.radians(np.median(world[inner,1]))),1.])
    distance,_ = cKDTree(np.array(excluded)*sky_scale).query(world[inner]*sky_scale)
    outside = distance*3600 >= EXCLUSION_ARCSEC
    inner,crowding = inner[outside],crowding[outside]
    references = np.array([r['sky_deg'][0] for r in reference_points])
    _, near = cKDTree(references*sky_scale).query(world[inner]*sky_scale)
    patch = np.array([reference_points[i]['patch'] for i in near])
    frame = (np.where(bad,0.,image),err,dq,bad,0.)
    aperture = np.full((len(inner),3),np.nan)
    for key, model in models.items():
        use = patch == key
        aperture[use] = batch_apertures(frame,xy[inner[use]],model)
    fraction = np.divide(aperture[:,1],aperture[:,0],out=np.full(len(inner),np.inf),where=aperture[:,0]>0)
    rows = []
    for j in np.flatnonzero((fraction <= MAX_ERR) & (fraction > 0)):
        index = inner[j]
        x,y = np.rint(xy[index]).astype(int)
        yy,xx = np.mgrid[y-4:y+5,x-4:x+5]
        core = np.hypot(xx-xy[index,0],yy-xy[index,1]) <= 3.
        if np.any(dq[yy[core],xx[core]] & SATURATION):
            continue
        nearby = tree.query_ball_point(xy[index],9.)
        scene = [i for i in nearby if i != index and bright[i] >= .015*bright[index]]
        scene = [index,*sorted(scene,key=lambda i:-bright[i])[:5]]
        rows.append(dict(source=int(100000+index), patch=str(patch[j]), xy=xy[index].tolist(),
                         sky_deg=world[scene].tolist(), discovery_error=float(fraction[j]),
                         crowding=float(crowding[j])))
    return rows, len(xy)


def cached_headers():
    rows = json.loads(archived(AUDIT/'repeat-micro-headers_report.json').read_text())['headers']
    rows = sorted(rows,key=lambda r:r['utc'])
    if len(rows) != 438 or len({r['visit'] for r in rows}) != 438 or any(r['status']!='verified' for r in rows):
        raise ValueError('Expected the 438 verified Dataset M WFI09 headers')
    return [{k:r[k] for k in ('visit','product','segment','utc','cloud','etag','size','header_sha256')} for r in rows]


def project(path,row,sky):
    if sha(path) != row['header_sha256']:
        raise ValueError(f'{row["visit"]}: WCS checksum mismatch')
    with asdf.open(path,lazy_load=True) as item:
        wcs = item['roman']['meta']['wcs']
        return np.asarray(wcs.invert(*sky.T,with_bounding_box=False)).T


def plan(record):
    calibration = json.loads(archived(ARCHIVE/'bright_error_calibration.json').read_text())
    earlier = json.loads(archived(ARCHIVE/'error_cohorts.json').read_text())
    repeats = json.loads(archived(AUDIT/'repeat-micro-acquire_report.json').read_text())
    references = [r for r in repeats['points'] if r['role']=='reference']
    excluded = [r['sky'][0] for r in earlier] + [r['sky_deg'][0] for r in repeats['points']]
    stars, detections = static_catalog(model_arrays(),excluded,references,record)
    strict_count = sum(s['discovery_error'] <= .0055 for s in stars)
    record('static_bright_isolated_census','succeeded',detections=detections,eligible=len(stars),
           eligible_at_0_55_percent=strict_count)
    if len(stars)<N:
        raise ValueError(f'Only {len(stars)} bright isolated stars pass the discovery cuts')
    rows = cached_headers()
    sky = np.array([s['sky_deg'][0] for s in stars])
    positions = []
    for i,row in enumerate(rows):
        positions.append(project(HEADERS/f'{row["visit"]}.asdf',row,sky))
        if (i+1)%64 == 0 or i+1 == len(rows):
            record('coverage_checkpoint','succeeded',headers=i+1,stars=len(stars))
    positions = np.stack(positions)
    full = np.all(np.isfinite(positions) & (positions >= HALF+2) & (positions < SIZE-HALF-2),axis=(0,2))
    ordered = sorted(np.flatnonzero(full),key=lambda j:stars[j]['xy'][1])
    if len(ordered)<N:
        raise ValueError(f'Only {len(ordered)} stars have full 438-visit footprints')
    count = min(N+RESERVE,len(ordered))
    start = min(range(len(ordered)-count+1),key=lambda j:stars[ordered[j+count-1]]['xy'][1]-stars[ordered[j]]['xy'][1])
    selected = sorted(ordered[start:start+count],key=lambda j:(stars[j]['discovery_error'],stars[j]['source']))
    chosen = [stars[j] for j in selected]
    time = np.array([np.datetime64(r['utc'].replace('+00:00','')).astype('datetime64[us]').astype(float)/3.6e9
                     for r in rows])
    time -= time[0]
    geometric = [len(randomized_parameters(time,r['source'])[1]) for r in chosen]
    minimum = int(min(geometric))
    if minimum < TRIALS*.7:
        raise ValueError(f'Three-event coverage is too low for the planned cohort ({minimum}/{TRIALS})')
    upper_bytes = len(rows)*len(chosen)*SIDE**2*3*4
    free = shutil.disk_usage(WORK).free
    if free<upper_bytes+3*GIB:
        raise ValueError('Insufficient free workspace for the cutouts and 3 GiB safety headroom')
    save_npz(WORK/'holdout_geometry.npz',centers=positions[:,selected],time=time,
             segments=np.array([r['segment'] for r in rows]))
    result = dict(detections=detections,static_eligible=len(stars),eligible_at_0_55_percent=strict_count,
                  max_discovery_fractional_error=MAX_ERR,fully_covered=len(ordered),
                  planned_stars=len(chosen),test_stars=N,visits=len(rows),minimum_geometric_trials=minimum,
                  geometric_covered_trials=sum(geometric),geometric_total_trials=len(chosen)*TRIALS,
                  span_hours=float(time[-1]),reference_detector_y=[min(s['xy'][1] for s in chosen),max(s['xy'][1] for s in chosen)],
                  stamp_width=SIDE,uncompressed_pixel_bytes=upper_bytes,free_at_preflight=free,
                  whole_object_transfer_upper_bound=sum(r['size'] for r in rows))
    lock = dict(code_sha256=code_hashes(), reference_sha256=DISCOVERY_SHA,
                calibration_sha256=sha(ARCHIVE/'bright_error_calibration.json'),
                geometry_sha256=sha(WORK/'holdout_geometry.npz',retries=5),
                thresholds=calibration['thresholds']['studentized'],periods_hours=PERIODS.tolist(),
                durations_hours=DURATIONS.tolist(),phases=PHASES,exposure_hours=EXPOSURE,
                injection_periods_hours=INJECTION_PERIODS.tolist(),injection_durations_hours=INJECTION_DURATIONS.tolist(),
                trials=TRIALS,depth=.01,stars=chosen,visits=rows,coverage=result)
    write_json(WORK/'holdout_freeze.json',lock)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('plan','acquire','analyze'))
    args = parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(WORK/'progress.sqlite3',f'roman_studentized_holdout_{args.stage}') as record:
        with resource_log(WORK/f'{args.stage}_resources.csv',working_set_guard=True) as metrics:
            record(args.stage,'started')
            if args.stage == 'plan':
                report = plan(record)
            else:
                from roman_lmc_studentized_execution import acquire, analyze
                report = {'acquire':acquire,'analyze':analyze}[args.stage](record)
            write_json(WORK/f'{args.stage}_report.json',report)
            record(args.stage,'succeeded',report=f'{args.stage}_report.json')
        record('resource_monitor','succeeded',**metrics)
    archive_results(WORK,RESULTS)


if __name__ == '__main__':
    main()
