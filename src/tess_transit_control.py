"""Recover a known planet from a public TESS light curve as a search control."""

import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import signal
from tempfile import TemporaryDirectory
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
import numpy as np

from expanded_sample import stop, write_json
from progress import progress_run
from real_photometry import resource_log

TIC_ID = 100100827
SECTOR = 2
PRODUCT = 'tess2018234235059-s0002-0000000100100827-0121-s_lc.fits'
URL = 'https://mast.stsci.edu/api/v0.1/Download/file?' + urlencode({'uri':f'mast:TESS/product/{PRODUCT}'})
REFERENCE_PERIOD = 0.9414522


def read_light_curve(path):
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        if header['TICID'] != TIC_ID or header['SECTOR'] != SECTOR:
            raise ValueError('Unexpected TESS target or sector')
        table = hdus[1].data
        time, flux, error = (np.array(table[n],dtype=float) for n in ('TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR'))
        quality = np.asarray(table['QUALITY'])
    valid = (quality==0)&np.isfinite(time)&np.isfinite(flux)&np.isfinite(error)&(flux>0)&(error>0)
    ordered = np.argsort(time[valid])
    t, rate, sigma = (v[valid][ordered] for v in (time,flux,error))
    if len(t)<1000 or np.ptp(t)<15:
        raise ValueError('Insufficient clean sampling for a full-sector control')
    scale = np.median(rate)
    return t, rate/scale, sigma/scale


def fetch(path, log):
    log('fetch_tess_sector', 'started', url=URL)
    with urlopen(URL,timeout=30) as response:
        content = response.read(10_000_001)
    if not content.startswith(b'SIMPLE') or len(content)>10_000_000:
        raise ValueError('Unexpected TESS FITS response')
    read_light_curve(BytesIO(content))
    with TemporaryDirectory(dir=path.parent) as directory:
        staged = Path(directory)/path.name
        staged.write_bytes(content)
        staged.replace(path)
    log('fetch_tess_sector','succeeded', bytes=len(content), sha256=sha256(content).hexdigest())


def examine(path, output, record):
    t,rate,sigma = read_light_curve(path)
    record('verify_tess_light_curve','succeeded',points=len(t),span_days=float(np.ptp(t)),
           sha256=sha256(path.read_bytes()).hexdigest())
    bls=BoxLeastSquares(t,rate,dy=sigma)
    periods=np.linspace(.5,5,9001)
    results=bls.power(periods,np.array([1.0,1.5,2.0,2.5,3.0,4.0])/24.,objective='likelihood')
    i=int(np.argmax(results.power))
    period=float(results.period[i])
    duration=float(results.duration[i])
    transit=float(results.transit_time[i])
    in_transit=bls.transit_mask(t,period,duration,transit)
    repetitions=len(np.unique(np.round((t[in_transit]-transit)/period).astype(int)))
    agreement=abs(period-REFERENCE_PERIOD)/REFERENCE_PERIOD
    report={'target':'WASP-18 b','instrument':'TESS','sector':SECTOR,'product':PRODUCT,'url':URL,
            'period_days':period,'published_period_days':REFERENCE_PERIOD,
            'period_fractional_error':agreement,'transit_depth_fraction':float(results.depth[i]),
            'transit_duration_hours':duration*24,'sampled_transits':repetitions,
            'clean_points':len(t),'data_span_days':float(np.ptp(t)),
            'search_period_days':[.5,5.],'period_grid_points':len(periods),
            'recovered':bool(agreement<0.001 and repetitions>=3)}
    write_json(output/'known_planet.json',report)
    record('blind_box_search','succeeded', **report)
    if not report['recovered']:
        raise RuntimeError('The known-planet control missed its period or repeated transits')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=Path('/control'))
    parser.add_argument('--output',type=Path,default=Path('/output'))
    parser.add_argument('--fetch',action='store_true')
    args=parser.parse_args()
    signal.signal(signal.SIGTERM,stop)
    with progress_run(args.output/'progress.sqlite3','tess_known_transit_control') as record:
        with resource_log(args.output/'resources.csv',working_set_guard=True) as metrics:
            path=args.data/PRODUCT
            if args.fetch:
                fetch(path,record)
            else:
                examine(path,args.output,record)
        record('resource_monitor','succeeded',**metrics)


if __name__=='__main__':
    main()
