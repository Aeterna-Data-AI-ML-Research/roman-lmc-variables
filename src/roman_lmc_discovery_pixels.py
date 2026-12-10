"""Catalog, measure, and checkpoint Dataset M sources on native detector pixels."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import signal
from tempfile import NamedTemporaryFile

import numpy as np
from roman_datamodels.dqflags import pixel
from scipy.spatial import cKDTree

from expanded_sample import stop, write_json
from kepler_native_transits import frame_at, registered_centers
from progress import checkpoint_transaction, progress_run
from real_photometry import resource_log, sources
from roman_dense_cutouts import sha
from roman_dense_photometry import load_patch, median_epsf, psf_samples
from roman_visit_precision import differential

IMAGE = 'sha256:e30b983ce15858ae8408e6eb3e730d16e1580c4f93fb8809b864e65acc5ec502'
PATCHES = ('wfi09-development', 'wfi09-holdout', 'wfi01-cadence')
FRESH = 'wfi09-fresh'
SATURATION = int(pixel.SATURATED)
SEED = 1018
RADIUS = 3.
MIN_SNR = 10.
STAMP_HALF = 11
NTRIAL_STARS = 60


def inputs(data, metadata, label):
    with (metadata / 'visits_M.csv').open(encoding='utf-8-sig') as stream:
        import csv
        official = {row['visit_id'] for row in csv.DictReader(stream)
                    if row['exposure_type'] == 'WFI_IMAGE' and 'F146×' in row['filters']}
    detector, name = label.split('-', 1)
    if detector == 'wfi09':
        directory = Path('/fresh') if label==FRESH else data / 'roman-dense-lmc'
        manifest = directory / 'manifest.json'
        keys = 'visits', 'cutout'
    else:
        directory = data / 'roman-lmc-cadence'
        manifest = directory / 'manifest.json'
        keys = 'verified', 'product'
    rows = [row for row in json.loads(manifest.read_text())[keys[0]]
            if row['visit'] in official and row['detector'].lower() == detector]
    rows.sort(key=lambda row: row['utc'])
    if len(rows) < 30 or len(rows) != len({row['visit'] for row in rows}):
        raise ValueError(f'{label} needs at least 30 unique Dataset M visits')
    paths = [directory / row[keys[1]] for row in rows]
    return manifest, rows, paths, name


def load(path, row, patch):
    if patch == 'cadence':
        frame, wcs = frame_at(path.parent, row)
        return frame, wcs, np.array(row['bounds'])
    frame, wcs, bounds, _ = load_patch(path, patch)
    return frame, wcs, np.array(bounds[:2])


def qualify(paths, rows, patch, time, record):
    groups = np.split(np.arange(len(time)), np.flatnonzero(np.diff(time) > 5/60) + 1)
    train = max(groups, key=len)[:30]
    if len(train) < 15:
        train = np.arange(30)
    first = int(train[len(train) // 2])
    frame, wcs, origin = load(paths[first], rows[first], patch)
    cat, xy = sources(frame[0], frame[3], frame[4])
    sky = np.array(wcs(*(xy + origin).T))
    brightness = np.maximum(np.asarray(cat['flux'], dtype=float), 0)
    neighbors = cKDTree(xy).query_ball_point(xy, 12)
    ratio = np.asarray([brightness[ids].sum() for ids in neighbors]) / np.maximum(brightness, 1e-12) - 1
    inner = np.all((xy >= 18) & (xy < np.array(frame[0].shape[::-1]) - 18), axis=1)
    profiles = [[], []]
    names = [set(), set()]
    clean = np.flatnonzero(inner & (ratio <= .12))
    bright = clean[np.argsort(-brightness[clean], kind='stable')][:120]
    if len(bright) < 20:
        raise ValueError('Insufficient isolated qualification stars in ' + patch)
    for i in train[np.linspace(0, len(train)-1, 9, dtype=int)]:
        frame, wcs, origin = load(paths[i], rows[i], patch)
        _, tracked, _ = registered_centers(frame, wcs, {'bounds': origin}, sky[:, bright])
        for j, center in zip(bright, tracked, strict=True):
            if np.isfinite(center).all():
                sample = psf_samples(frame, center)
                if sample is not None:
                    role = int(np.flatnonzero(bright == j)[0]) % 3
                    if role < 2:
                        profiles[role].append(sample)
                        names[role].add(int(j))
    fitted, truth = [median_epsf(profiles[k], names[k], record, patch + ('_fit' if k == 0 else '_truth'))
                     for k in range(2)]
    ensemble = bright[2::3]
    rng = np.random.default_rng(SEED)
    # A random cohort stratified by brightness and crowding before the light curves are evaluated.
    trials = []
    boundaries = np.quantile(brightness[inner], [1/3, 2/3])
    bins = np.searchsorted(boundaries, brightness)
    role = rng.permutation(len(xy)) % 3
    reserved = np.isin(np.arange(len(xy)), np.r_[bright, ensemble])
    for blend in (False, True):
        for level in range(3):
            # Oversample potential injection stars before SNR/DQ eligibility is known.
            for split in (0, 1):
                pool = np.flatnonzero(inner & ~reserved & ((ratio > .25) == blend) & (bins == level)
                                      & (role == split))
                trials.extend(rng.permutation(pool)[:NTRIAL_STARS//12])
    return dict(train=train, sky=sky, xy=xy, brightness=brightness, ratio=ratio,
                inner=inner, bins=bins, role=role, reserved=reserved, ensemble=ensemble,
                trials=np.array(sorted(trials), dtype=int), fitted=fitted, truth=truth,
                ref_visit=rows[first]['visit'], edges=boundaries)


def save_npz(path, **values):
    with NamedTemporaryFile(dir=path.parent, delete=False, suffix='.part') as stage:
        temporary = Path(stage.name)
        try:
            np.savez_compressed(stage, **values)
            stage.flush()
            import os
            os.fsync(stage.fileno())
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def batch_apertures(frame, centers, model):
    """Evaluate the same fractional aperture and planar sky in batches."""
    data, err, _, invalid, _ = frame
    delta = np.arange(-10,11)
    dy0, dx0 = np.meshgrid(delta,delta,indexing='ij')
    pix = (np.arange(5)+.5)/5-.5
    output = np.full((len(centers),3),np.nan)
    for start in range(0,len(centers),128):
        end = min(start+128,len(centers))
        xy = centers[start:end]
        x,y = np.rint(xy).astype(int).T
        dx,dy = dx0+x[:,None,None]-xy[:,0,None,None], dy0+y[:,None,None]-xy[:,1,None,None]
        distance = np.hypot(dx,dy)
        yy,xx = y[:,None,None]+dy0, x[:,None,None]+dx0
        bad = invalid[yy,xx]
        pixels,error = data[yy,xx],err[yy,xx]
        area = np.zeros_like(distance)
        cx,cy = dx[:,7:14,7:14],dy[:,7:14,7:14]
        area[:,7:14,7:14] = ((cx[...,None,None]+pix[:,None])**2
                             +(cy[...,None,None]+pix)**2 <= RADIUS**2).mean(axis=(-1,-2))
        annulus = (distance>=7)&(distance<=10)&~bad
        enough = (annulus.sum(axis=(1,2))>=30)&~(bad&(area>0)).any(axis=(1,2))
        if not enough.any():
            continue
        good = np.flatnonzero(enough)
        m,p,e,a = annulus[good],pixels[good],error[good],area[good]
        dx,dy = dx[good],dy[good]
        median = np.nanmedian(np.where(m,p,np.nan),axis=(1,2),keepdims=True)
        mad = 1.4826*np.nanmedian(np.where(m,abs(p-median),np.nan),axis=(1,2),keepdims=True)
        m &= abs(p-median)<=4*np.maximum(mad,1e-10)
        chosen = m.sum(axis=(1,2))>=25
        if not chosen.any():
            continue
        good = good[chosen]
        m,p,e,a = m[chosen],p[chosen],e[chosen],a[chosen]
        dx,dy = dx[chosen],dy[chosen]
        design = np.stack((np.ones_like(dx),dx/10,dy/10),axis=-1).reshape(len(good),-1,3)
        ivar = np.divide(1.,e**2,out=np.zeros_like(e),where=m).reshape(len(good),-1)
        area_flat = a.reshape(len(good),-1)
        weighted = design*ivar[...,None]
        normal = design.transpose(0,2,1) @ weighted
        sky_sum = (area_flat[:,None,:] @ design).transpose(0,2,1)
        weights = area_flat - (weighted @ (np.linalg.pinv(normal) @ sky_sum)).squeeze(axis=2)
        used = weights!=0
        flux = np.sum(weights*p.reshape(len(good),-1),axis=1)
        formal = np.linalg.norm(weights*np.where(used,e.reshape(len(good),-1),0.),axis=1)
        xx,yy = xx[good],yy[good]
        truth = np.maximum(model.evaluate(xx-xy[good,0,None,None],yy-xy[good,1,None,None],1.,0.,0.),0.)
        total = truth.sum(axis=(1,2))
        throughput = (weights*truth.reshape(len(good),-1)).sum(axis=1)/total
        output[start+good] = np.column_stack((flux,formal,throughput))
    return output


def extraction(data, metadata, output, label, record, *, recover=False):
    manifest, rows, paths, patch = inputs(data, metadata, label)
    version = sha(Path(__file__))
    report = output / (label + '_extraction.json')
    checkpoint = output / (label + '_pixels.npz')
    key = dict(manifest_sha256=sha(manifest), source_sha256=version,
               visit_list_sha256=sha(metadata / 'visits_M.csv'), aperture_sha256=sha(Path('/app/src/roman_visit_precision.py')),
               image=IMAGE, visits=len(rows))
    if report.is_file() and checkpoint.is_file():
        prior = json.loads(report.read_text())
        if all(prior.get(k) == v for k, v in key.items()) and sha(checkpoint) == prior['checkpoint_sha256']:
            record('reuse_verified_photometry', 'succeeded', patch=label, **prior)
            return
    for row, path in zip(rows, paths, strict=True):
        if sha(path) != row['cutout_sha256']:
            raise ValueError(f'Checksum mismatch for {path.name}')
    record('verify_dataset_m', 'succeeded', patch=label, **key)
    if recover:
        if report.exists() or not checkpoint.is_file():
            raise ValueError('Recovery requires an unsealed native photometry checkpoint')
        with checkpoint_transaction(output/'progress.sqlite3') as db:
            previous = db.execute("""SELECT 1 FROM events WHERE stage='native_aperture_visits'
                AND json_extract(details,'$.patch')=? AND json_extract(details,'$.processed')=?
                AND json_extract(details,'$.visit')=? LIMIT 1""",(label,len(rows),rows[-1]['visit'])).fetchone()
        if not previous:
            raise ValueError('SQLite lacks a completed extraction record for this checkpoint')
        with np.load(checkpoint,allow_pickle=False) as loaded:
            saved = {name:loaded[name] for name in loaded.files}
        if (saved['visit'].tolist() != [row['visit'] for row in rows]
                or saved['flux'].shape != (len(rows),saved['sky'].shape[1])
                or not np.isfinite(saved['flux'][:,saved['eligible']]).any()):
            raise ValueError('Unsealed checkpoint does not match verified visits or source arrays')
        ref = rows[int(saved['train'][len(saved['train'])//2])]['visit']
        cuts = np.quantile(saved['brightness'][saved['inner']],[1/3,2/3]).tolist()
        seal(output,label,record,key,saved,ref,cuts,ensemble=None,recovered=True)
        return
    utc = np.array([datetime.fromisoformat(r['utc']).timestamp() for r in rows])
    widths = np.array([r['exposure_seconds'] for r in rows])/3600
    time = (utc - utc[0])/3600 + widths/2
    scene = qualify(paths, rows, patch, time, record)
    sky, inner, trials = (scene[k] for k in ('sky', 'inner', 'trials'))
    ids = np.flatnonzero(inner)
    offsets = {int(star): j for j, star in enumerate(trials)}
    raw = np.full((len(rows), sky.shape[1], 3), np.nan)
    flags = np.zeros(raw.shape[:2], dtype=np.uint32)
    center_trace = np.full((*raw.shape[:2], 2), np.nan, dtype=np.float32)
    comparison = np.full(len(rows), np.nan)
    side = 2*STAMP_HALF + 1
    stamps = np.full((len(rows), len(trials), 3, side, side), np.nan, dtype=np.float32)
    injection_centers = np.full((len(rows), len(trials), 2), np.nan, dtype=np.float32)
    for i, (row, path) in enumerate(zip(rows, paths, strict=True)):
        frame, wcs, origin = load(path, row, patch)
        force, _, matched = registered_centers(frame, wcs, {'bounds': origin}, sky)
        available = ids[np.isfinite(force[ids]).all(axis=1)]
        rounded = np.rint(force[available]).astype(int)
        width,height = frame[0].shape[::-1]
        inside = ((rounded >= STAMP_HALF) & (rounded < np.array([width,height])-STAMP_HALF)).all(axis=1)
        wanted, rounded = available[inside], rounded[inside]
        center_trace[i,wanted] = force[wanted] + origin
        raw[i,wanted] = batch_apertures(frame,force[wanted],scene['fitted'])
        axis = np.arange(-4,5)
        xx = rounded[:,0,None,None] + axis[None,None,:]
        yy = rounded[:,1,None,None] + axis[None,:,None]
        flags[i,wanted] = np.bitwise_or.reduce(frame[2][yy,xx],axis=(1,2))
        for j in trials[np.isfinite(raw[i,trials,0])]:
            k = offsets[j]
            x,y = np.rint(force[j]).astype(int)
            stamp = np.s_[y-STAMP_HALF:y+STAMP_HALF+1, x-STAMP_HALF:x+STAMP_HALF+1]
            stamps[i,k] = frame[0][stamp], frame[1][stamp], frame[3][stamp]
            injection_centers[i,k] = force[j] - [x-STAMP_HALF,y-STAMP_HALF]
        comparison[i] = matched
        if i % 15 == 0 or i == len(rows)-1:
            record('native_aperture_visits', 'succeeded', patch=label, processed=i+1, visit=row['visit'],
                   measured=int(np.isfinite(raw[i, :, 0]).sum()), matched=matched)
    train, ensemble = scene['train'], scene['ensemble']
    train_raw = raw[train]
    qualified = np.isfinite(train_raw[..., 0]).sum(axis=0) >= max(5, len(train)//3)
    snr = np.full(raw.shape[1], np.nan)
    measure = train_raw[:, qualified]
    snr[qualified] = np.nanmedian(measure[..., 0]/measure[..., 1], axis=0)
    saturated = np.any((flags & SATURATION) != 0, axis=0)
    eligible = inner & qualified & (snr > MIN_SNR) & ~saturated
    ensemble = ensemble[~saturated[ensemble]]
    flux, error, throughput = differential(raw, ensemble, train, True)
    if np.isfinite(flux[:, eligible]).sum() == 0:
        raise ValueError(f'{label} failed differential ensemble calibration')
    refs = np.nanmedian(raw[train][:, ensemble, 0], axis=0)
    cv = raw[:, ensemble, 0]/refs
    median = np.nanmedian(cv, axis=1, keepdims=True)
    centered = cv/median-1
    scatter = 1.4826*np.nanmedian(abs(centered[train]), axis=0)
    usable = np.isfinite(centered) & np.isfinite(scatter)
    high = ((centered > 4*np.maximum(scatter, .001)) & usable).sum(axis=1)
    low = ((centered < -4*np.maximum(scatter, .001)) & usable).sum(axis=1)
    denominator = np.maximum(usable.sum(axis=1), 1)
    comparison_flags = np.column_stack((low, high))/denominator[:, None]
    factor = np.nanmedian(np.divide(raw[..., 0], flux, out=np.full_like(flux,np.nan),
                                  where=np.isfinite(flux) & (flux!=0)), axis=1)
    save_npz(checkpoint, **{k: scene[k] for k in ('sky','xy','brightness','ratio','inner','bins','role','reserved',
                                                 'trials', 'train')},
             time=time, utc=utc, widths=widths, visit=[r['visit'] for r in rows], flux=flux, error=error,
             throughput=throughput, snr=snr, saturated=saturated, eligible=eligible, flags=flags,
             centers=center_trace, visit_matches=comparison, comparison_flags=comparison_flags,
             stamps=stamps, injection_centers=injection_centers, factor=factor, raw_flux=raw[..., 0],
             truth=scene['truth'].data, fitted=scene['fitted'].data)
    saved = dict(sky=sky, snr=snr, eligible=eligible, saturated=saturated, inner=inner,
                 ratio=scene['ratio'], role=scene['role'],time=time)
    seal(output,label,record,key,saved,scene['ref_visit'],scene['edges'].tolist(),ensemble=len(ensemble))


def seal(output, label, record, key, saved, reference_visit, boundaries, ensemble, *, recovered=False):
    checkpoint = output / (label + '_pixels.npz')
    sky, snr = saved['sky'], saved['snr']
    result = dict(key, detections=int(sky.shape[1]), eligible=int(saved['eligible'].sum()),
                  saturated=int(saved['saturated'].sum()), ensemble=ensemble,
                  span_hours=float(np.ptp(saved['time'])), reference_visit=reference_visit,
                  locked_brightness_boundaries=boundaries, checkpoint_sha256=sha(checkpoint,retries=5),
                  recovered_atomic_checkpoint=recovered)
    with checkpoint_transaction(output / 'progress.sqlite3') as db:
        db.execute("""CREATE TABLE IF NOT EXISTS sources (
            patch TEXT NOT NULL, source INTEGER NOT NULL, ra REAL, dec REAL, snr REAL,
            crowding REAL, cohort INTEGER, eligibility TEXT, PRIMARY KEY (patch, source))""")
        db.executemany('INSERT OR REPLACE INTO sources VALUES (?,?,?,?,?,?,?,?)', [
            (label, j, sky[0,j], sky[1,j], float(snr[j]), saved['ratio'][j], int(saved['role'][j]),
             'eligible' if saved['eligible'][j] else 'outside_margin' if not saved['inner'][j]
             else 'saturated' if saved['saturated'][j] else 'insufficient_qualification' if not np.isfinite(snr[j])
             else 'below_snr') for j in range(len(snr))])
    write_json(output / (label+'_extraction.json'),result)
    record('archive_native_photometry', 'succeeded', patch=label, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--patch', choices=(*PATCHES,FRESH))
    parser.add_argument('--recover-unsealed-patch', action='store_true')
    args = parser.parse_args()
    if args.recover_unsealed_patch and not args.patch:
        parser.error('Specify the patch to recover')
    output = Path('/output')
    signal.signal(signal.SIGTERM, stop)
    with progress_run(output / 'progress.sqlite3', 'lmc_m_native_pixels') as record:
        with resource_log(output / 'm_pixel_resources.csv', working_set_guard=True) as metrics:
            for label in (args.patch,) if args.patch else PATCHES:
                extraction(Path('/data'), Path('/metadata'), output, label, record,recover=args.recover_unsealed_patch)
        record('resource_monitor', 'succeeded', **metrics)


if __name__ == '__main__':
    main()
