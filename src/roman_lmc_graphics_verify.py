"""Independently decode and verify the Roman graphics before publishing the archive."""
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile
import time

import numpy as np
from PIL import Image
from pypdf import PdfReader

from progress import progress_run
from roman_lmc_discovery_publish import copy_verified

WORK = Path('/night')
OUTPUT = Path('/reported')
FIGURES = ('fig1_lmc_sky_and_detector_locations','fig2_discovery_closeups_and_deblending')
CARDS = ('card_WFI09_184508','card_WFI09_212287','card_LMC_1272')
PNG_PANELS = dict(zip((*FIGURES,*CARDS),(2,39,15,14,15),strict=True))
FILES = [*(n+'.png' for n in PNG_PANELS),*(n+'.pdf' for n in FIGURES),'figure_metadata.json','GALLERY.md']


def digest(path):
    for attempt in range(5):
        try:
            with path.open('rb') as stream:
                return hashlib.file_digest(stream,'sha256').hexdigest()
        except FileNotFoundError:
            if attempt==4:
                raise
            time.sleep(.25*2**attempt)


def check_png(path,panels):
    with Image.open(path) as image:
        if image.format!='PNG' or max(image.size)<2400 or not all(abs(x-300)<.1 for x in image.info['dpi']):
            raise ValueError(f'PNG size, format, or DPI mismatch: {path}')
        rgb = np.asarray(image.convert('RGB'))
    if not np.isfinite(rgb).all() or not np.all(np.ptp(rgb,axis=(0,1))>0):
        raise ValueError(f'Non-finite or constant RGB channel: {path}')
    height,width = rgb.shape[:2]
    expected = PNG_PANELS[path.stem]
    if len(panels)!=expected:
        raise ValueError(f'Expected {expected} panels in {path}, got {len(panels)}')
    for panel in panels:
        x,y,w,h = panel['figure_box']
        a,b = round(width*(x+.07*w)),round(width*(x+.93*w))
        c,d = round(height*(1-y-.93*h)),round(height*(1-y-.07*h))
        tile = rgb[c:d,a:b]
        if tile.size==0 or np.ptp(tile,axis=(0,1)).max()<20:
            raise ValueError(f'Blank panel {panel["label"]} in {path.name}')
    return dict(width=width,height=height,panels=expected)


def check_pdf(path):
    reader = PdfReader(path,strict=True)
    if len(reader.pages)!=1:
        raise ValueError(f'Expected one page in {path}')
    page = reader.pages[0]
    if not page['/Resources'].get('/Font') or 'Roman' not in page.extract_text():
        raise ValueError(f'Missing vector text in {path}')
    images = [(int(obj['/Width']),int(obj['/Height'])) for item in page['/Resources']['/XObject'].values()
              if (obj:=item.get_object()).get('/Subtype')=='/Image']
    if not images or (path.stem==FIGURES[0] and (4088,4088) not in images):
        raise ValueError(f'Missing native-size pixel image in {path}: {images}')
    return dict(images=len(images),page_inches=[float(page.mediabox.width)/72,float(page.mediabox.height)/72])


def sqlite_check(path):
    with closing(sqlite3.connect(f'file:{path}?mode=ro',uri=True)) as connection:
        result = connection.execute('PRAGMA integrity_check').fetchall()
        if result!=[('ok',)]:
            raise ValueError(f'SQLite integrity check at {path}: {result}')


def verify_graphics(folder):
    for name in FILES:
        if (folder/name).stat().st_size<=0:
            raise ValueError(f'Empty deliverable: {name}')
    meta = json.loads((folder/'figure_metadata.json').read_text())
    if meta['max_wcs_roundtrip_px']>1e-4 or len(meta['wcs_roundtrip_px'])!=meta['wcs_checks']:
        raise ValueError('Missing or out-of-tolerance calibrated WCS checks')
    results = {name:check_png(folder/f'{name}.png',meta['panels'][name]) for name in PNG_PANELS}
    results.update({name+'.pdf':check_pdf(folder/f'{name}.pdf') for name in FIGURES})
    text = (folder/'GALLERY.md').read_text()
    if any(f'({name})' not in text for name in FILES if name.endswith(('.png','.pdf'))):
        raise ValueError('The gallery does not link every graphic')
    return results


def publish(staged):
    checksums = {name:copy_verified(staged/name,OUTPUT/name) for name in FILES}
    ledger = WORK/'progress.sqlite3'
    # The sequential runner has closed all writers. A rollback-journal ledger
    # can be copied as one verified file after the last transaction commits.
    with closing(sqlite3.connect(f'file:{ledger}?mode=ro',uri=True)) as source:
        if (source.execute('PRAGMA journal_mode').fetchone()!=('delete',)
                or source.execute("SELECT COUNT(*) FROM runs WHERE status='running'").fetchone()!=(0,)):
            raise ValueError('The SQLite ledger is still active')
    sqlite_check(ledger)
    checksums['progress.sqlite3'] = copy_verified(ledger,OUTPUT/'progress.sqlite3')
    payload = ''.join(f'{key}  {name}\n' for name,key in sorted(checksums.items())).encode()
    with NamedTemporaryFile(dir=OUTPUT,prefix='.checksums-',delete=False) as handle:
        staged_sums = Path(handle.name)
        handle.write(payload)
        handle.flush()
        os.fsync(handle.fileno())
        handle.seek(0)
        if handle.read()!=payload:
            raise ValueError('Checksum manifest staging failed')
    staged_sums.replace(OUTPUT/'SHA256SUMS')
    expected = {*FILES,'progress.sqlite3','SHA256SUMS'}
    actual = {path.name for path in OUTPUT.iterdir() if not path.name.startswith('.')}
    if actual!=expected or any(digest(OUTPUT/name)!=expected_hash for name,expected_hash in checksums.items()):
        raise ValueError('Published read-back checksum or deliverable count mismatch')
    sqlite_check(OUTPUT/'progress.sqlite3')
    verify_graphics(OUTPUT)


def main():
    folder = json.loads((WORK/'rendered_manifest.json').read_text())['folder']
    if not folder.startswith('figures-') or Path(folder).name!=folder:
        raise ValueError('Invalid render checkpoint path')
    staged = WORK/folder
    sqlite_check(WORK/'progress.sqlite3')
    with progress_run(WORK/'progress.sqlite3','roman_lmc_graphics_verify') as record:
        details = verify_graphics(staged)
        record('publication_render_readback','succeeded',outputs=11,**details)
    publish(staged)
    print('Verified 11 deliverables, including five decoded 300 DPI PNGs, two vector PDFs, and SQLite integrity = ok')


if __name__=='__main__':
    main()
