"""Check candidate associations against published OGLE pulsation periods."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from urllib.request import urlopen

from astropy.timeseries import LombScargle
import numpy as np

from expanded_sample import write_json
from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_discovery_search import blocks

ROOT = 'https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/'
FORMATS = {
    'dsct/dsct.dat': ((36,46),(104,114),(172,182)),
    'rrlyr/RRab.dat': ((37,46),),
    'rrlyr/RRc.dat': ((37,46),),
    'rrlyr/RRd.dat': ((37,46),(103,112)),
    'rrlyr/aRRd.dat': ((37,46),(103,112)),
}


def references(output,record):
    queue=output/'candidate_vetting.json'
    if not queue.is_file():
        queue=output/'smoke/candidate_vetting.json'
    targets=json.loads(queue.read_text())['candidates']
    classes={}
    for line in (Path('/data/ogle-lmc')/'rrlyr-ident.dat').read_text().splitlines():
        split=line.split()
        if len(split)>1 and split[0].startswith('OGLE-LMC-RRLYR-'):
            classes[split[0]]=split[1]
    tracked=defaultdict(list)
    for obj in targets:
        for match in obj['catalogs']['matches']:
            identifier=match['identifier'] or ''
            path=('dsct/dsct.dat' if identifier.startswith('OGLE-LMC-DSCT-')
                  else f'rrlyr/{classes.get(identifier,"")}.dat' if identifier.startswith('OGLE-LMC-RRLYR-')
                  else '')
            if path in FORMATS:
                tracked[path].append(dict(patch=obj['patch'],source=obj['source'],identifier=identifier,
                    catalog_separation_arcsec=match['separation_arcsec'], blind_period_hours=obj['period_hours']))
    fetched=[]
    for table,checks in tracked.items():
        path=output/'catalogs'/table.replace('/','_')
        path.parent.mkdir(exist_ok=True)
        if not path.is_file():
            with urlopen(ROOT+table,timeout=40) as response:
                payload=response.read(8_000_001)
            if len(payload)>8_000_000 or not payload.startswith(b'OGLE-LMC-'):
                raise ValueError('Published OGLE parameter response has invalid format')
            path.write_bytes(payload)
        else:
            payload=path.read_bytes()
        lookup={line.split()[0]:line for line in payload.decode('ascii').splitlines() if line.strip()}
        digest=sha(path,retries=5)
        for row in checks:
            text=lookup.get(row['identifier'],'')
            periods=[float(text[a:b])*24 for a,b in FORMATS[table] if text[a:b].strip() and float(text[a:b])>0]
            fetched.append(dict(row,table_url=ROOT+table,table_sha256=digest,published_periods_hours=periods))
        record('ogle_published_period_lookup','succeeded',url=ROOT+table,sha256=digest,targets=len(checks))
    write_json(output/'ogle_published_periods.json',dict(queue_sha256=sha(queue),targets=fetched))


def compare(output,record):
    source=output/'ogle_published_periods.json'
    references=json.loads(source.read_text())
    results=[]
    for row in references['targets']:
        path=output/f"{row['patch']}_pixels.npz"
        digest=json.loads((output/f"{row['patch']}_extraction.json").read_text())['checkpoint_sha256']
        if sha(path)!=digest:
            raise ValueError('Photometry checksum mismatch in OGLE control')
        with np.load(path,allow_pickle=False) as cached:
            time,flux,error=cached['time'],cached['flux'][:,row['source']],cached['error'][:,row['source']]
        good=np.isfinite(flux)&np.isfinite(error)&(error>0)
        t,f,e=time[good],flux[good],error[good]
        if len(t)<15:
            continue
        group=max(blocks(t,.5),key=len)
        baseline=float(np.ptp(t[group]))
        tests=[]
        for known in row['published_periods_hours']:
            blind=row['blind_period_hours']
            cycles=baseline/known
            power=float(LombScargle(t[group],f[group],e[group]).power(1/known))
            tests.append(dict(period_hours=known,continuous_cycles=cycles,known_frequency_power=power,
                              agreement_within_10_percent=bool(blind and abs(blind/known-1)<=.10 and cycles>=2)))
        results.append(dict(row,usable_visits=int(good.sum()),tests=tests))
    write_json(output/'ogle_published_period_spotcheck.json',dict(reference_sha256=sha(source),targets=results))
    record('ogle_published_period_comparison','succeeded',targets=results)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('known-catalogs','known'))
    args=parser.parse_args()
    output=Path('/output')
    with progress_run(output/'progress.sqlite3','lmc_'+args.stage) as record:
        (references if args.stage=='known-catalogs' else compare)(output,record)
