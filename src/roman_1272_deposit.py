"""Build and verify the public data supplement for Roman LMC source 1272."""
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import asdf
from astropy.time import Time
import numpy as np
from roman_datamodels import datamodels

from expanded_sample import write_json
from progress import progress_run
from real_photometry import resource_log
from roman_dense_cutouts import sha
from validate_source import csv_output

TARGET = (80.08874886378563, -69.21384381868442)
NEIGHBOR = (80.08838769822474, -69.21387424429317)
SIDE = 64


def read_json(path):
    return json.loads(path.read_text())


def cutout(data, row, target):
    raw = data / row['path']
    if sha(raw) != row['sha256']:
        raise ValueError(f'Level 2 checksum mismatch for {raw.name}')
    with datamodels.open(raw) as model:
        if (model.meta.observation.visit_id, model.meta.instrument.detector, model.meta.instrument.optical_element) != (
                row['visit'], 'WFI09','F146'):
            raise ValueError(f'Exposure metadata mismatch for {raw.name}')
        wcs = model.meta.wcs
        x,y = np.rint(wcs.invert(*TARGET)).astype(int)-SIDE//2
        region = np.s_[y:y+SIDE,x:x+SIDE]
        origin = np.array([x,y])
        centers = np.array([wcs.invert(*position) for position in (TARGET,NEIGHBOR)])-origin
        arrays = {key:np.asarray(getattr(model,key)[region]).copy() for key in ('data','err','dq')}
        if any(image.shape != (SIDE,SIDE) for image in arrays.values()) or not (
                np.isfinite(centers).all() and (centers>=8).all() and (centers<SIDE-8).all()):
            raise ValueError(f'Archive pixels do not enclose both sources for {raw.name}')
        utc = model.meta.exposure.start_time.utc.isot
        seconds = float(model.meta.exposure.effective_exposure_time)
        if seconds<=0:
            raise ValueError('Invalid exposure length')
        coords = dict(x0=int(x),y0=int(y),target_xy=centers[0].tolist(),neighbor_xy=centers[1].tolist())
        tree = dict(**arrays,source_wcs=wcs,origin_xy=origin.tolist(),visit=row['visit'],
                    block=int(row['block']),source_product=raw.name,source_sha256=row['sha256'],
                    start_utc=utc,exposure_seconds=seconds)
        with BytesIO() as buffer, asdf.AsdfFile(tree) as document:
            document.write_to(buffer)
            payload = buffer.getvalue()
    with BytesIO(payload) as buffer, asdf.open(buffer,lazy_load=True) as saved:
        for key in arrays:
            np.testing.assert_array_equal(saved[key],arrays[key])
        np.testing.assert_allclose(saved['source_wcs'].invert(*TARGET),centers[0]+origin,atol=1e-6,rtol=0.)
    with TemporaryDirectory(dir=target.parent) as folder:
        staging = Path(folder)/target.name
        staging.write_bytes(payload)
        staging.replace(target)
    digest = hashlib.sha256(payload).hexdigest()
    return dict(visit=row['visit'],block=int(row['block']),
                product=raw.name,source_sha256=row['sha256'],cutout=f'cutouts/{target.name}',cutout_sha256=digest,
                start_utc=utc,mjd_start_utc=float(Time(utc,scale='utc').mjd),exposure_seconds=seconds,**coords)


def stage(data, evidence, output, record):
    early = read_json(data/'lmc-sample/manifest.json')
    late = read_json(data/'lmc-holdout/manifest.json')
    visits = early+late
    samples = {r['visit']:label for label, rows in (('discovery',early),('holdout',late)) for r in rows}
    if len(early)!=33 or len(late)!=12 or len(samples)!=45:
        raise ValueError('Expected the archived 33 plus 12 visit dataset')
    dest = output/'cutouts'
    dest.mkdir(exist_ok=True)
    path = output/'scene_manifest.json'
    cached = read_json(path)['visits'] if path.exists() else []
    if cached:
        if len(cached)!=45:
            raise ValueError('Incomplete supplement manifest')
        for original, row in zip(visits,cached,strict=True):
            if (original['visit']!=row['visit'] or original['sha256']!=row['source_sha256']
                    or Path(original['path']).name!=row['product'] or sha(output/row['cutout'])!=row['cutout_sha256']):
                raise ValueError('Saved supplement does not match the source and cutout checksums')
        manifest = cached
        record('verify_saved_native_deposit_cutouts','succeeded',products=len(manifest))
    else:
        manifest = []
        for i,row in enumerate(visits):
            cutout_path = dest/f"{row['visit']}.asdf"
            manifest.append(cutout(data,row,cutout_path))
            if (i+1)%5==0:
                record('verify_native_deposit_cutouts','succeeded',products=i+1)
    for row in manifest:
        row['sample'] = samples[row['visit']]
    index = {r['visit']:r for r in manifest}
    write_json(path,dict(program=1018,detector='WFI09',filter='F146',
                         target_icrs_deg=TARGET,neighbor_icrs_deg=NEIGHBOR,visits=manifest))
    with (evidence/'lmc-blend-diagnostics/blend_measurements.csv').open(newline='') as stream:
        original = [r for r in csv.DictReader(stream) if r['model'] in ('components_3','components_free')]
    if len(original)!=45*2*2 or len({(r['visit'],r['model'],r['source_id']) for r in original})!=len(original):
        raise ValueError('Expected both sources and both scene models for every visit')
    joined = []
    for row in original:
        source = index[row['visit']]
        if int(row['block'])!=source['block'] or row['sample']!=source['sample']:
            raise ValueError('Light curve sample differs from scene provenance')
        joined.append(dict(**row,start_utc=source['start_utc'],mjd_start_utc=source['mjd_start_utc'],
                           exposure_seconds=source['exposure_seconds'],product=source['product']))
    csv_output(output/'light_curves.csv',joined)
    diagnostics = evidence/'roman-audit-followup/source1272'
    for name in ('catalog_report.json','centroid_report.json'):
        write_json(output/name,read_json(diagnostics/name))
    with (diagnostics/'centroid_extrema.csv').open(newline='') as stream:
        csv_output(output/'centroid_extrema.csv',list(csv.DictReader(stream)))
    record('export_1272_light_curves','succeeded', rows=len(joined), precision='relative_rate', native_cutouts=len(manifest))


def main():
    out = Path('/output')
    package = out/'dataset'
    package.mkdir(exist_ok=True)
    with progress_run(out/'progress.sqlite3','roman_1272_deposit') as record:
        with resource_log(out/'resources.csv',working_set_guard=True) as metrics:
            stage(Path('/data'),Path('/evidence'),package,record)
        record('resource_monitor','succeeded',**metrics)


if __name__ == '__main__':
    main()
