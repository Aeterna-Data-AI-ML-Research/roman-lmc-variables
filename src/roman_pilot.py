"""Download and verify a small set of Roman WFI Level 2 exposures."""

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from roman_datamodels import datamodels


MAST_DOWNLOAD = 'https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product'
SIMULATION = ('https://stpubdata.s3.us-east-1.amazonaws.com/roman/nexus/soc_simulations/'
              'tutorial_data/roman-2026.2/r0003201001001001004_0001_wfi01_f106_cal.asdf')
PRODUCTS = Path(__file__).resolve().parents[1] / 'config' / 'pilot-products.json'


def inspect(path, detector, optical_filter):
    with datamodels.open(path) as model:
        if not isinstance(model, datamodels.ImageModel):
            raise ValueError(f'Expected Roman ImageModel, got {type(model).__name__}')
        instrument = model.meta.instrument
        if (instrument.detector, instrument.optical_element) != (detector, optical_filter):
            raise ValueError(f'Unexpected instrument metadata: {instrument.detector}, '
                             f'{instrument.optical_element}')
        data = np.asarray(model.data)
        error = np.asarray(model.err)
        dq = np.asarray(model.dq)
        if data.ndim != 2 or error.shape != data.shape or dq.shape != data.shape:
            raise ValueError('Science, uncertainty, and DQ arrays must have matching 2D shapes')
        if not np.issubdtype(dq.dtype, np.integer):
            raise ValueError('The DQ array must contain integer flags')
        valid = np.isfinite(data) & np.isfinite(error) & (error > 0) & (dq == 0)
        count = int(np.count_nonzero(valid))
        if not count:
            raise ValueError('No unflagged pixels with finite science and positive uncertainty')
        summary = {
            'detector': detector,
            'filter': optical_filter,
            'shape': list(data.shape),
            'science_dtype': str(data.dtype),
            'dq_dtype': str(dq.dtype),
            'unflagged_finite_pixels': count,
            'median_science_unflagged': float(np.median(data[valid])),
        }
    with path.open('rb') as stream:
        summary['sha256'] = hashlib.file_digest(stream, 'sha256').hexdigest()
    return summary


def fetch_and_inspect(path, url, detector, optical_filter):
    if path.exists():
        return inspect(path, detector, optical_filter)

    with TemporaryDirectory(dir=path.parent, prefix='.download-') as temporary:
        staged = Path(temporary) / path.name
        try:
            with urlopen(url, timeout=50) as response, staged.open('wb') as output:
                header = response.read(5)
                if header != b'#ASDF':
                    raise ValueError('Download response does not start with an ASDF header')
                output.write(header)
                shutil.copyfileobj(response, output)
        except HTTPError as exc:
            with exc:
                detail = exc.read(400).decode(errors='replace')
            raise RuntimeError(f'HTTP {exc.code}: {detail}') from exc
        result = inspect(staged, detector, optical_filter)
        staged.replace(path)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path('/data'))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--verify-only', action='store_true', help='Read the three local files offline')
    mode.add_argument('--simulation', action='store_true', help='Run a separate STScI reader check')
    args = parser.parse_args()
    config = json.loads(PRODUCTS.read_text())
    detector, optical_filter = config['detector'], config['filter']
    names = [f'r{visit}_0001_{detector.lower()}_{optical_filter.lower()}_cal.asdf'
             for visit in config['visits']]
    sources = [(name, f'{MAST_DOWNLOAD}?{urlencode({"product_name": name})}') for name in names]
    directory = args.data_dir
    if args.simulation:
        detector, optical_filter = 'WFI01', 'F106'
        sources = [(SIMULATION.rsplit('/', 1)[-1], SIMULATION)]
        directory = directory / 'simulation'
    directory.mkdir(parents=True, exist_ok=True)

    failed = False
    for name, url in sources:
        path = directory / name
        try:
            if args.verify_only:
                result = inspect(path, detector, optical_filter)
            else:
                result = fetch_and_inspect(path, url, detector, optical_filter)
        except Exception as exc:
            print(f'{name}: {exc}', file=sys.stderr)
            failed = True
        else:
            print(json.dumps({'file': name, 'source': url, 'simulated': args.simulation, **result}))
    return int(failed)


if __name__ == '__main__':
    sys.exit(main())
