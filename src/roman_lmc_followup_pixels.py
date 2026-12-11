"""Compare native aperture centering strategies on previously sealed WFI09 stamps."""
import csv
import json
from pathlib import Path

import numpy as np

from roman_dense_cutouts import sha
from roman_lmc_confirmation import archived
from roman_lmc_discovery_pixels import SATURATION, save_npz
from roman_lmc_microstamps_science import frame_for, reference_shift
from roman_lmc_offline_colors import corrected_aperture, profile
from roman_lmc_studentized_holdout import HEADERS, model_arrays, project

ORIGINAL = Path('/original')
NATIVE = Path('/native')
WORK = Path('/night')
ARMS = ('original', 'wcs', 'local')
FEATURES = ('quadratic_x','quadratic_y','fit_x','fit_y','phase_x','phase_y',
            'psf_target','psf_neighbors','wcs_contamination','local_contamination')


def csv_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def source_split():
    rows = csv_rows(archived(ORIGINAL/'holdout_cohort.csv'))
    groups = {role:[int(r['source']) for r in rows if r['status']==status]
              for role,status in (('develop','searched'),('holdout','unused_reserve'))}
    if len(groups['develop'])!=300 or len(groups['holdout'])!=76 or set(groups['develop']) & set(groups['holdout']):
        raise ValueError('Original scored and reserve cohorts differ from expectation')
    return groups


def local_fit(frame, centers, model):
    """Fit a shared local translation and absorb independent neighbor amplitudes."""
    x,y = np.rint(centers[0]).astype(int)
    yy,xx = np.mgrid[y-8:y+9,x-8:x+9]
    good = (~frame[3][yy,xx]) & (np.hypot(xx-centers[0,0],yy-centers[0,1]) <= 7.5)
    if good.sum()<85 or frame[3][yy[8:9,8:9],xx[8:9,8:9]].any():
        return None
    e = frame[1][yy,xx][good]
    observed = frame[0][yy,xx][good]/e
    sky = [np.ones_like(xx), (xx-centers[0,0])/8., (yy-centers[0,1])/8.]
    offset = np.zeros(2)
    n = len(centers)
    delta = np.eye(2)*.08
    for _ in range(3):
        shifted = centers+offset
        profiles = [profile(model,xx,yy,c) for c in shifted]
        derivatives = [(profile(model,xx,yy,shifted[0]+d)-profile(model,xx,yy,shifted[0]-d))/.16 for d in delta]
        basis = np.array([p[good]/e for p in (*profiles,*sky,*derivatives)]).T
        solution,_,rank,_ = np.linalg.lstsq(basis,observed,rcond=None)
        if rank<basis.shape[1] or solution[0]<=0:
            return None
        step = np.clip(solution[-2:]/solution[0],-.45,.45)
        offset += step
        if np.linalg.norm(offset)>1.45:
            return None
        if max(abs(step))<.02:
            break
    return offset,float(solution[0]),float(np.maximum(solution[1:n],0.).sum())


def aperture(frame, centers, model):
    try:
        row = corrected_aperture(frame,centers,model,refit_center=False)
        return row['rate'],row['formal'],row['contamination']
    except (ValueError,np.linalg.LinAlgError,IndexError):
        return np.nan,np.nan,np.nan


def extract(role,ids,record,*,arm=None):
    lock = json.loads(archived(ORIGINAL/'holdout_freeze.json').read_text())
    acq = json.loads(archived(ORIGINAL/'holdout_acquisition.json').read_text())
    if acq['freeze_sha256']!=sha(ORIGINAL/'holdout_freeze.json') or acq['verified']!=438:
        raise ValueError('The native stamp acquisition does not match the original freeze')
    indices = [j for j,s in enumerate(lock['stars']) if s['source'] in set(ids)]
    stars = [lock['stars'][j] for j in indices]
    if set(ids)!={s['source'] for s in stars}:
        raise ValueError('Requested stars are outside the verified stamp archive')
    points = [s['sky_deg'] for s in stars]
    split = np.cumsum([len(scene) for scene in points])[:-1]
    world = np.concatenate(points)
    models = model_arrays()
    with np.load(archived(ORIGINAL/'holdout_flux.npz')) as prior:
        t,b,baseline,saturation = (prior[k] for k in ('time','segments','rates','saturation'))
        baseline = baseline[:,:,indices]
        saturation = saturation[indices]
    active = ARMS if arm is None else tuple(dict.fromkeys(('original',arm)))
    rates = np.full((len(active),len(t),2,len(stars)),np.nan)
    rates[0] = baseline
    features = np.full((len(t),len(stars),len(FEATURES)),np.nan)
    if len(active)>1:
        for j,(row,receipt) in enumerate(zip(lock['visits'],acq['results'],strict=True)):
            file = NATIVE/f'{row["visit"]}.npz'
            if row['visit']!=receipt['visit'] or sha(file)!=receipt['sha256']:
                raise ValueError(f'{row["visit"]}: native acquisition checksum changed')
            sky = project(HEADERS/f'{row["visit"]}.asdf',row,world)
            scenes = np.split(sky,split)
            with np.load(file) as pack:
                arrays = {k:pack[k][indices] for k in ('data','err','dq','origins')}
            for i,(s,coords) in enumerate(zip(stars,scenes,strict=True)):
                center = coords-arrays['origins'][i]
                if not np.isfinite(center).all() or np.any((center[0]<11)|(center[0]>21)):
                    continue
                model = models[s['patch']]
                frame = frame_for(arrays,i)
                x,y = np.rint(center[0]).astype(int)
                yy,xx = np.mgrid[y-4:y+5,x-4:x+5]
                core = np.hypot(xx-center[0,0],yy-center[0,1])<=3.
                if np.any(frame[2][yy[core],xx[core]] & SATURATION):
                    continue
                features[j,i,4:6] = center[0]-np.rint(center[0])
                if 'wcs' in active:
                    f,e,c = aperture(frame,center,model)
                    rates[active.index('wcs'),j,:,i] = f,e
                    features[j,i,8] = c
                if 'local' in active:
                    quad = reference_shift(frame,center[0])
                    if quad is not None:
                        features[j,i,:2] = quad
                    result = local_fit(frame,center,model)
                    if result is None:
                        continue
                    shift,psf_flux,neighbor_flux = result
                    f,e,c = aperture(frame,center+shift,model)
                    rates[active.index('local'),j,:,i] = f,e
                    features[j,i,2:4] = shift
                    features[j,i,6:8] = psf_flux,neighbor_flux
                    features[j,i,9] = c
            if (j+1)%32==0 or j+1==len(t):
                record(f'{role}_native_photometry','succeeded',visits=j+1,stars=len(stars),
                       valid=[int(np.isfinite(a[:j+1,0]).sum()) for a in rates])
    save_npz(WORK/f'{role}_flux.npz',time=t,segments=b,visits=np.array([r['visit'] for r in lock['visits']]),
             source=np.array([s['source'] for s in stars]),rates=rates,features=features,
             saturation=saturation,arms=np.array(active))
    return dict(stars=len(stars),visits=len(t),arms=list(active))
