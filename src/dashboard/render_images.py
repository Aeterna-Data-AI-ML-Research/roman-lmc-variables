"""Render dashboard images from Roman L2 ASDF files (science array only).
python3 render_images.py full|patch|stamps [start end]"""
import sys, os, json, csv, numpy as np
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asdfread import read_block
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.path.join(ROOT, 'outputs/dashboard/images')
def sci(path): return np.frombuffer(read_block(path, 9), '<f4').reshape(4088, 4088)
def stretch(a, bg, hi, nan=0.0):
    a = np.nan_to_num(a - bg, nan=nan)
    v = np.arcsinh(np.clip(a, 0, None) / (0.05 * hi)) / np.arcsinh(1 / 0.05)
    return (np.clip(v, 0, 1) * 255).astype(np.uint8)
visits = json.load(open(os.path.join(ROOT, 'outputs/lmc-33/run.json')))['visits']
visits.sort(key=lambda v: v['utc'])
def vpath(v): return os.path.join(ROOT, 'data', v['path'])
mode = sys.argv[1]
if mode == 'full':
    v = visits[0]; a = sci(vpath(v))
    b = np.nanmean(a[:4088 - 4088 % 4, :4088 - 4088 % 4].reshape(1022, 4, 1022, 4), axis=(1, 3))
    bg = np.nanmedian(b); hi = np.nanpercentile(b, 99.7) - bg
    Image.fromarray(stretch(b, bg, hi)[::-1]).save(os.path.join(OUT, 'wfi09_full_visit1.jpg'), quality=88)
    print('full', v['visit'], bg, hi)
elif mode == 'patch':
    import sqlite3
    c = sqlite3.connect(os.path.join(ROOT, 'outputs/lmc-33/progress.sqlite3'))
    cf = json.loads(c.execute("select details from events where stage='common_footprint' and status='succeeded' order by id desc limit 1").fetchone()[0])
    meta = []
    for blk in (1, 2):
        i = next(k for k, v in enumerate(visits) if v['block'] == blk)
        v = visits[i]; x0, y0, x1, y1 = cf['bounds_by_epoch'][i]
        a = sci(vpath(v))[y0:y1, x0:x1]
        bg = np.nanmedian(a); hi = np.nanpercentile(a, 99.8) - bg
        name = f'patch_block{blk}.png'
        Image.fromarray(stretch(a, bg, hi, nan=1e6)[::-1]).save(os.path.join(OUT, name), optimize=True)  # NaN cores are saturated stars
        meta.append({'block': blk, 'visit': v['visit'], 'utc': v['utc'], 'x0': x0, 'y0': y0, 'x1': x1, 'y1': y1, 'image': name})
    json.dump(meta, open(os.path.join(OUT, 'patch_meta.json'), 'w')); print(meta)
elif mode == 'stamps':
    s, e = int(sys.argv[2]), int(sys.argv[3]); R = 12
    pos = {}
    for r in csv.DictReader(open(os.path.join(ROOT, 'outputs/lmc-33/photometry.csv'))):
        if r['source_id'] in ('1272', '1252'): pos[(r['source_id'], r['visit'])] = r
    for i in range(s, min(e, len(visits))):
        v = visits[i]; p = pos[('1272', v['visit'])]
        x, y = int(round(float(p['detector_x']))), int(round(float(p['detector_y'])))
        a = sci(vpath(v))[y - R:y + R + 1, x - R:x + R + 1].copy()
        np.save(os.path.join(OUT, f'stamp_{i + 1:02d}.npy'), a)
        n = pos.get(('1252', v['visit']))
        json.dump({'index': i + 1, 'visit': v['visit'], 'block': v['block'], 'utc': v['utc'], 'cx': x, 'cy': y,
                   'dx_1272': float(p['detector_x']) - (x - R), 'dy_1272': float(p['detector_y']) - (y - R),
                   'dx_1252': float(n['detector_x']) - (x - R) if n else None, 'dy_1252': float(n['detector_y']) - (y - R) if n else None,
                   'scaled_flux': float(p['scaled_flux']), 'flux_err': float(p['flux_err']), 'usable': p['usable'] == 'True'},
                  open(os.path.join(OUT, f'stamp_{i + 1:02d}.json'), 'w'))
        print(i + 1, end=' ', flush=True)
elif mode == 'sprite':
    R = 12; N = 2 * R + 1; Z = 6; cols = 11
    stamps = [np.load(os.path.join(OUT, f'stamp_{i:02d}.npy')) for i in range(1, 34)]
    metas = [json.load(open(os.path.join(OUT, f'stamp_{i:02d}.json'))) for i in range(1, 34)]
    bgs = [np.nanmedian(np.concatenate([s[0], s[-1], s[:, 0], s[:, -1]])) for s in stamps]
    hi = np.nanmedian([np.nanmax(s[R-2:R+3, R-2:R+3]) - b for s, b in zip(stamps, bgs)])  # scale to 1272's own peak
    rows = (len(stamps) + cols - 1) // cols
    sheet = np.zeros((rows * N * Z, cols * N * Z), np.uint8)
    for k, (s, b) in enumerate(zip(stamps, bgs)):
        img = (np.clip(np.nan_to_num(s - b, nan=hi) / (1.3 * hi), 0, 1) ** 0.7 * 255).astype(np.uint8)[::-1].repeat(Z, 0).repeat(Z, 1)  # linear-ish, same scale for every visit
        r, c = divmod(k, cols); sheet[r * N * Z:(r + 1) * N * Z, c * N * Z:(c + 1) * N * Z] = img
        metas[k].update(col=c, row=r, tile_px=N * Z, stamp_px=N)
    Image.fromarray(sheet).save(os.path.join(OUT, 'stamps_1272.png'), optimize=True)
    json.dump(metas, open(os.path.join(OUT, 'stamps_meta.json'), 'w')); print('sprite', sheet.shape, hi)
