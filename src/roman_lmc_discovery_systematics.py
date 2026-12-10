"""Compare clusters of candidate periods with measured pointing and ensemble throughput."""
import json
from pathlib import Path

from astropy.timeseries import LombScargle
import numpy as np
from scipy.signal import find_peaks

from expanded_sample import write_json
from progress import progress_run
from roman_dense_cutouts import sha
from roman_lmc_discovery_pixels import FRESH, PATCHES
from roman_lmc_discovery_search import blocks

BAND = (.38,.42)


def spectral_peaks(time, values):
    usable=np.isfinite(values)
    if usable.sum()<20 or np.nanstd(values)<=1e-8:
        return None
    t,y=time[usable],values[usable]
    maximum=min(8.,np.ptp(t)/2)
    if maximum<=.3:
        return None
    frequencies=np.arange(1/maximum,1/.3,1/(8*np.ptp(t)))
    power=LombScargle(t,y).power(frequencies,method='fast',assume_regular_frequency=True)
    peak,_=find_peaks(power)
    indices=peak[np.argsort(-power[peak])[:5]]
    region=(frequencies>=1/BAND[1])&(frequencies<=1/BAND[0])
    inside=np.flatnonzero(region)
    best=inside[np.argmax(power[inside])] if len(inside) else indices[0] if len(indices) else 0
    return dict(top=[dict(period_hours=float(1/frequencies[i]),power=float(power[i])) for i in indices],
                near_24_minute_peak=dict(period_hours=float(1/frequencies[best]),power=float(power[best])))


def inspect_patch(output,patch,rows,record):
    path=output/f'{patch}_pixels.npz'
    extraction=json.loads((output/f'{patch}_extraction.json').read_text())
    if sha(path)!=extraction['checkpoint_sha256']:
        raise ValueError('Systematics audit input changed')
    with np.load(path,allow_pickle=False) as data:
        time,trace,flux,throughput,eligible,ratio,brightness=(data[name] for name in
            ('time','centers','flux','factor','eligible','ratio','brightness'))
    group=max(blocks(time,5/60),key=len)
    compare=np.flatnonzero(eligible&(ratio<=.15))
    if len(compare)<20:
        compare=np.flatnonzero(eligible)
    compare=compare[np.argsort(-brightness[compare])][:128]
    nominal=np.nanmedian(trace[group][:,compare],axis=0)
    shift=np.nanmedian(trace[group][:,compare]-nominal[None,:,:],axis=1)
    ensemble=flux[group][:,compare]
    unit=ensemble/np.nanmedian(ensemble,axis=0)
    average=np.nanmedian(unit,axis=1)
    near=[dict(source=row['source'],period_hours=row['period_hours'], detector=row['detector'])
          for row in rows if row['patch']==patch and row['period_hours'] is not None
          and BAND[0]<=row['period_hours']<=BAND[1]]
    results=dict(candidate_periods_near_24m=near,reference_stars=len(compare),continuous_visits=len(group),
                 pointing_x=spectral_peaks(time[group],shift[:,0]),
                 pointing_y=spectral_peaks(time[group],shift[:,1]),
                 comparison_throughput=spectral_peaks(time[group],throughput[group]),
                 ensemble_residual=spectral_peaks(time[group],average),
                 scope='Post-search diagnostic. Candidate thresholds and dispositions are unchanged.')
    record('candidate_period_systematics','succeeded',patch=patch,result=results)
    return results


if __name__=='__main__':
    output=Path('/output')
    candidate_queue=output/'candidate_queue.json'
    candidates=json.loads(candidate_queue.read_text())
    with progress_run(output/'progress.sqlite3','lmc_systematics_audit') as record:
        results={patch:inspect_patch(output,patch,candidates,record) for patch in (*PATCHES,FRESH)
                 if (output/f'{patch}_extraction.json').is_file()}
        write_json(output/'discovery_period_systematics.json',dict(candidate_queue_sha256=sha(candidate_queue),patches=results))
