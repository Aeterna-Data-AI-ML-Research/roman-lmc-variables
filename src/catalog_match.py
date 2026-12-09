"""Cross-match the target and neighbor against official OGLE LMC variable-star tables."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from urllib.request import urlopen

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from roman_datamodels import datamodels

from expanded_sample import write_json
from progress import progress_run


OGLE = 'https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/'
CLASSES = ('acep', 'cep', 'dsct', 'ecl', 'hb', 'rrlyr', 't2cep')
COORDINATES = re.compile(r'(\d{1,2})[: ]\s*(\d{1,2})[: ]\s*(\d{1,2}\.\d+)\s+'
                         r'([+-])\s*(\d{1,2})[: ]\s*(\d{1,2})[: ]\s*(\d{1,2}\.\d+)')


def pairs(data, previous):
    report = json.loads((previous / 'run.json').read_text())
    with (previous / 'variability.csv').open() as f:
        target = next(row for row in csv.DictReader(f) if row['status'] == 'neighbor_not_measurable')
    ids = {target['source_id'], target['neighbor_id']}
    reference = next(row for row in report['visits'] if row['visit'].endswith('2195'))
    with (previous / 'photometry.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['source_id'] in ids and r['visit'] == reference['visit']]
    with datamodels.open(data / reference['path']) as model:
        return {r['source_id']: SkyCoord(*model.meta.wcs(float(r['detector_x']), float(r['detector_y'])),
                                        unit='deg', frame='icrs') for r in rows}


def parse_catalog(data):
    names, ra, dec = [], [], []
    raw = [line for line in data.decode('latin1').splitlines() if line.startswith('OGLE-')]
    for line in raw:
        match = COORDINATES.search(line)
        if not match:
            raise ValueError(f'Could not parse OGLE coordinates for {line.split()[0]}')
        h, m, s, sign, d, arcmin, arcsec = match.groups()
        names.append(line.split()[0])
        ra.append(15 * (int(h) + int(m)/60 + float(s)/3600))
        dec.append((-1 if sign == '-' else 1) * (int(d) + int(arcmin)/60 + float(arcsec)/3600))
    if len(raw) < 10:
        raise ValueError('OGLE table did not contain an adequate identification catalog')
    return names, SkyCoord(ra=np.asarray(ra)*u.deg, dec=np.asarray(dec)*u.deg, frame='icrs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path('/data'))
    parser.add_argument('--previous', type=Path, default=Path('/previous'))
    parser.add_argument('--output', type=Path, default=Path('/output'))
    parser.add_argument('--cache', type=Path, default=Path('/catalogs'))
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    with progress_run(args.output / 'progress.sqlite3', 'ogle_catalog_match') as record:
        targets = pairs(args.data, args.previous)
        if len(targets) != 2:
            raise ValueError('Expected exact coordinates for the two Roman sources')
        results = {source: {'ra_deg': coord.ra.deg, 'dec_deg': coord.dec.deg, 'catalogs': []}
                   for source, coord in targets.items()}
        for kind in CLASSES:
            url = f'{OGLE}{kind}/ident.dat'
            record('ogle_table', 'started', kind=kind, url=url)
            path = args.cache / f'{kind}-ident.dat'
            if not path.exists():
                with urlopen(url, timeout=35) as response:
                    data = response.read()
                names, coords = parse_catalog(data)
                staging = path.with_suffix('.part')
                staging.write_bytes(data)
                staging.replace(path)
            else:
                data = path.read_bytes()
                names, coords = parse_catalog(data)
            for source, pos in targets.items():
                separations = pos.separation(coords).arcsec
                nearest = int(np.argmin(separations))
                inside = np.flatnonzero(separations <= 2.0)
                results[source]['catalogs'].append({'class': kind, 'rows': len(names), 'url': url,
                    'nearest_id': names[nearest], 'nearest_separation_arcsec': float(separations[nearest]),
                    'within_2_arcsec': [{'id': names[i], 'separation_arcsec': float(separations[i])}
                                        for i in inside[np.argsort(separations[inside])]],
                    'sha256': hashlib.sha256(data).hexdigest()})
            record('ogle_table', 'succeeded', kind=kind, url=url, rows=len(names))
        write_json(args.output / 'ogle_match.json', results)
        record('match_report', 'succeeded', sources=list(results), tables=len(CLASSES))
        for source, result in results.items():
            closest = min(result['catalogs'], key=lambda row: row['nearest_separation_arcsec'])
            print(source, closest['nearest_id'], f'{closest["nearest_separation_arcsec"]:.3f} arcsec', flush=True)


if __name__ == '__main__':
    main()
