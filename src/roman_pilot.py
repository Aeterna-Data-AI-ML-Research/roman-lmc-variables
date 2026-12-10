"""Download and verify a small set of Roman WFI Level 2 exposures."""

import argparse
import hashlib
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.parse import urlencode, urlsplit
from urllib.request import urlopen
from xml.etree import ElementTree

import numpy as np
from roman_datamodels import datamodels

from progress import progress_run


MAST_DOWNLOAD = 'https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product'
MAST_DOWNLOAD_INFO = 'https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info'
SIMULATION = ('https://stpubdata.s3.us-east-1.amazonaws.com/roman/nexus/soc_simulations/'
              'tutorial_data/roman-2026.2/r0003201001001001004_0001_wfi01_f106_cal.asdf')
PRODUCTS = Path(__file__).resolve().parents[1] / 'config' / 'pilot-products.json'


def inspect(path, detector, optical_filter, visit=None):
    with datamodels.open(path) as model:
        if not isinstance(model, datamodels.ImageModel):
            raise ValueError(f'Expected Roman ImageModel, got {type(model).__name__}')
        instrument = model.meta.instrument
        if (instrument.detector, instrument.optical_element) != (detector, optical_filter):
            raise ValueError(f'Unexpected instrument metadata: {instrument.detector}, '
                             f'{instrument.optical_element}')
        if visit is not None and model.meta.observation.visit_id != visit:
            raise ValueError(f'Expected visit {visit}, got {model.meta.observation.visit_id}')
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


class DownloadError(RuntimeError):
    def __init__(self, status, detail, host=None):
        self.status = status
        self.host = host
        super().__init__(f'HTTP {status}: {detail}')


def copy_product(url, staged):
    with staged.open('wb') as output:
        stream_product(url, output)


def stream_product(url, output):
    try:
        with urlopen(url, timeout=50) as response:
            advertised_bytes = response.getheader('Content-Length')
            header = response.read(5)
            if header != b'#ASDF':
                raise ValueError('Download response does not start with an ASDF header')
            output.write(header)
            received_bytes = len(header)
            while chunk := response.read(1024 * 1024):
                output.write(chunk)
                received_bytes += len(chunk)
            if advertised_bytes is not None and received_bytes != int(advertised_bytes):
                raise OSError(f'Incomplete ASDF transfer: received {received_bytes} of {advertised_bytes} bytes')
    except HTTPError as exc:
        host = urlsplit(exc.url).hostname
        with exc:
            # S3 error bodies can contain parts of the signed request.
            if host == 'mast.stsci.edu':
                detail = exc.read(400).decode(errors='replace')
            else:
                try:
                    detail = ElementTree.fromstring(exc.read(16_384)).findtext('Code') or exc.reason
                except ElementTree.ParseError:
                    detail = exc.reason
        raise DownloadError(exc.code, detail, host) from None


def cloud_download(product):
    info_url = f'{MAST_DOWNLOAD_INFO}?{urlencode({"product_name": product})}'
    try:
        with urlopen(info_url, timeout=20) as response:
            url = json.load(response)['url']
    except HTTPError as exc:
        with exc:
            raise DownloadError(exc.code, exc.read(400).decode(errors='replace')) from None
    parsed = urlsplit(url)
    if parsed.scheme != 'https' or not (parsed.hostname or '').endswith('.amazonaws.com'):
        raise ValueError('MAST did not return an HTTPS AWS cloud download URL')
    # MAST adds :443 to the wire URL, but S3 signs the default-port host without it.
    if parsed.port == 443:
        url = parsed._replace(netloc=parsed.hostname).geturl()
    return url, f'{parsed.hostname}{parsed.path}'


def fetch_and_inspect(path, url, detector, optical_filter, *, visit=None):
    if path.exists():
        return inspect(path, detector, optical_filter, visit)

    with TemporaryDirectory(dir=path.parent, prefix='.download-') as temporary:
        staged = Path(temporary) / path.name
        download_source = url
        try:
            copy_product(url, staged)
        except DownloadError as exc:
            s3_redirect_denied = exc.status == 403 and (exc.host or '').endswith('.amazonaws.com')
            if visit is None or (exc.status not in (404, 503) and not s3_redirect_denied):
                raise
            mast_product = path.name
            print(f'{mast_product}: MAST retrieval {exc}; trying cloud download info', file=sys.stderr)
            cloud_url, cloud_object = cloud_download(mast_product)
            print(f'{mast_product}: using S3 object {cloud_object}', file=sys.stderr)
            download_source = f'https://{cloud_object}'
            try:
                copy_product(cloud_url, staged)
            except (DownloadError, OSError, ValueError) as cloud_error:
                # Some transport exceptions include the complete request URL.
                detail = (str(cloud_error) if isinstance(cloud_error, DownloadError)
                          else type(cloud_error).__name__)
                raise RuntimeError(f'S3 object {cloud_object}: {detail}') from None
        result = inspect(staged, detector, optical_filter, visit)
        staged.replace(path)
        return {'downloaded_from': download_source, **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path('/data'))
    parser.add_argument('--progress-db', type=Path,
                        help='SQLite path; offline verification logs only when explicitly set')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--verify-only', action='store_true', help='Read the three local files offline')
    mode.add_argument('--simulation', action='store_true', help='Run a separate STScI reader check')
    args = parser.parse_args()
    config = json.loads(PRODUCTS.read_text())
    detector, optical_filter = config['detector'], config['filter']
    names = [f'r{visit}_0001_{detector.lower()}_{optical_filter.lower()}_cal.asdf'
             for visit in config['visits']]
    sources = [(name, f'{MAST_DOWNLOAD}?{urlencode({"product_name": name})}', visit)
               for name, visit in zip(names, config['visits'], strict=True)]
    directory = args.data_dir
    if args.simulation:
        detector, optical_filter = 'WFI01', 'F106'
        sources = [(SIMULATION.rsplit('/', 1)[-1], SIMULATION, None)]
        directory = directory / 'simulation'
    if not args.verify_only:
        directory.mkdir(parents=True, exist_ok=True)

    progress_db = args.progress_db
    if args.simulation:
        if progress_db is not None:
            parser.error('--simulation stores progress in the simulation directory')
        progress_db = directory / 'progress.sqlite3'
    elif progress_db is None and not args.verify_only:
        progress_db = directory / 'progress.sqlite3'

    job = 'verify_real' if args.verify_only else 'prepare_simulation' if args.simulation else 'prepare_real'
    failed = False
    with progress_run(progress_db, job) as record:
        for name, url, visit in sources:
            path = directory / name
            record('product', 'started', file=name, visit=visit)
            try:
                if args.verify_only:
                    result = inspect(path, detector, optical_filter, visit)
                else:
                    result = fetch_and_inspect(path, url, detector, optical_filter, visit=visit)
            except Exception as exc:
                print(f'{name}: {exc}', file=sys.stderr)
                record('product', 'failed', file=name, visit=visit, error_type=type(exc).__name__)
                failed = True
            else:
                record('product', 'succeeded', file=name, visit=visit, **result)
                print(json.dumps({'file': name, 'source': url, 'simulated': args.simulation, **result}))
    return int(failed)


if __name__ == '__main__':
    sys.exit(main())
