"""Recover per-visit aperture variants and export only source 820 from the checkpoint."""
import csv
import hashlib
import json
from pathlib import Path

import asdf
import numpy as np
import roman_lmc_source_820_independent_science as science
from roman_lmc_source_820_independent_science import RADIUS, local_catalog, normalize, sample_stamp, test_variant

archive = Path('/archive')
output = Path('/work')
plan = json.loads((archive/'coverage.json').read_text())
receipts = json.loads((archive/'cutout_receipts.json').read_text())
report = json.loads((archive/'independent_period_report.json').read_text())
with Path(science.__file__).open('rb') as stream:
    if hashlib.file_digest(stream, 'sha256').hexdigest() != report['science_code_sha256']:
        raise ValueError('Timing replay needs the production module recorded in the sealed timing report')
with (archive/'independent_light_curves.csv').open() as stream:
    original = {r['visit']:r for r in csv.DictReader(stream) if r['role']=='target'}
rows = sorted(receipts['attempts'], key=lambda row: original[row['visit']]['elapsed_hours'] and float(original[row['visit']]['elapsed_hours']))
sky, ids, scene_count, strict_count = local_catalog(np.asarray(plan['sky_deg']))
values, diagnostic = [], []
for row in rows:
    path = archive/'cutouts'/row['product']
    with path.open('rb') as stream:
        assert hashlib.file_digest(stream,'sha256').hexdigest() == row['sha256'], path
    measured, flags = sample_stamp(path,row,sky,scene_count)
    values.append(measured)
    diagnostic.append(flags)
values = np.asarray(values)
time = np.array([float(original[row['visit']]['elapsed_hours']) for row in rows])
detectors = np.array([row['detector'] for row in rows])
tolerance = dict(rtol=2e-9, atol=2e-10, equal_nan=True)
np.testing.assert_allclose(values[:,0,0], [[float(original[row['visit']][k]) for k in ('rate','error')] for row in rows], **tolerance)
replays = {}
with (output/'independent_aperture_replay.csv').open('w',newline='') as stream:
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(('visit','aperture_radius_px','aperture_rate','aperture_rate_error','raw_relative_flux','raw_relative_error','ensemble_relative_flux','ensemble_relative_error','reference_stars_used','ensemble_gain','target_masked_fraction','raw_usable','ensemble_usable'))
    for index,radius in enumerate(RADIUS):
        differential,raw,counts,refs,gain=normalize(values[:,index],scene_count,detectors)
        if radius==3:
            np.testing.assert_allclose(differential[:,0],[[float(original[row['visit']][k]) for k in ('relative_flux','relative_error')] for row in rows],**tolerance)
            np.testing.assert_allclose(raw[:,0,0],[float(original[row['visit']]['raw_relative_flux']) for row in rows],**tolerance)
            assert ids[refs['WFI01']].tolist()==report['reference_ids']['WFI01']
        for i,row in enumerate(rows):
            numeric=(*values[i,index,0],*raw[i,0],*differential[i,0],counts[i],gain[i],diagnostic[i]['target_masked_area'][index])
            raw_ok=bool(np.isfinite(raw[i,0]).all() and raw[i,0,1]>0)
            corrected_ok=bool(np.isfinite(differential[i,0]).all() and differential[i,0,1]>0)
            writer.writerow([row['visit'],radius,*[v if v is not None and np.isfinite(v) else '' for v in numeric],raw_ok,corrected_ok])
        for variant,flux in [('ensemble',differential[:,0]),('raw',raw[:,0])]:
            replays[f'{radius:g}_{variant}']=test_variant(time,flux,variant)
variants={entry['method']:entry for entry in [report['primary'],*report['sensitivity']]}
labels={'3_ensemble':'weighted_3px_differential','3_raw':'weighted_3px_raw','2.5_ensemble':'weighted_2.5px','2.5_raw':'weighted_2.5px_raw','3.5_ensemble':'weighted_3.5px','3.5_raw':'weighted_3.5px_raw'}
for key,label in labels.items():
    f,g=replays[key]['fixed_period'],variants[label]['fixed_period']
    assert f['visits']==g['visits']
    np.testing.assert_allclose([f[k] for k in ('semiamplitude_percent','scaled_formal_error_pp','delta_bic_flat_minus_period')],[g[k] for k in ('semiamplitude_percent','scaled_formal_error_pp','delta_bic_flat_minus_period')],**tolerance)
(output/'radius_replay_checks.json').write_text(json.dumps(dict(source=820,visits=len(rows),reference_ids=report['reference_ids'],strict_reference_candidates=strict_count,tolerance=tolerance,variants=replays),indent=2)+'\n')
print('Radius replay matches archived pixel rates, ensemble normalization, and all six fitted variants.')

# Export only source 820 from the multi-source checkpoint.
checkpoint = Path('/previous/wfi01-cadence_pixels.npz')
with checkpoint.open('rb') as stream:
    checkpoint_sha = hashlib.file_digest(stream, 'sha256').hexdigest()
extraction = Path('/evidence/wfi01-cadence_extraction.json')
assert checkpoint_sha == json.loads(extraction.read_text())['checkpoint_sha256']
clock_and_flux = ('visit','utc','widths','time','raw_flux','flux','error')
with np.load(checkpoint, allow_pickle=False) as data:
    fields = [data[k] for k in clock_and_flux]
fields[4:] = [array[:,820] for array in fields[4:]]
with (output/'discovery_checkpoint_target.csv').open('w',newline='') as stream:
    writer = csv.writer(stream,lineterminator='\n')
    writer.writerow(('visit','start_unix_utc_s','exposure_hours','mid_elapsed_hours','raw_aperture_rate','raw_aperture_rate_error','calibrated_flux','calibrated_flux_error'))
    for visit,start,width,elapsed,raw,flux,error in zip(*fields,strict=True):
        writer.writerow([visit,start,width,elapsed,raw if np.isfinite(raw) else '', '',
                         flux if np.isfinite(flux) else '', error if np.isfinite(error) else ''])

sizes = {}
for row in json.loads(Path('/q/cutout_receipts.json').read_text())['attempts']:
    path = Path('/q/cutouts')/row['product']
    with path.open('rb') as stream:
        assert hashlib.file_digest(stream,'sha256').hexdigest() == row['sha256'], path
    with asdf.open(path,lazy_load=True) as af:
        height,width = af['data'].shape
    assert height==width and width in (241,481)
    sizes[row['product']] = width
with asdf.open(archive/'headers'/rows[0]['product'],lazy_load=True) as af:
    unit = af['roman']['meta'].get('bunit_data')
(output/'discovery_checkpoint_receipt.json').write_text(json.dumps({
    'source':820, 'checkpoint_sha256':checkpoint_sha,
    'extraction_receipt_sha256':hashlib.sha256(extraction.read_bytes()).hexdigest(),
    'discovery_visits':len(fields[0]),'dataset_m_header_bunit_data':None if unit is None else str(unit),
    'dataset_m_rate_unit':'DN/s',
    'dataset_m_rate_unit_reference':'https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products',
    'q_widths_verified_from_asdf':sizes,
},indent=2)+'\n')
print('Verified target-only discovery extraction and all Dataset Q cutout sizes.')
