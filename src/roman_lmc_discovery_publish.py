"""Snapshot verified Roman discovery artifacts and check the saved SQLite ledger."""
import hashlib
from contextlib import closing
import json
import os
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory
import time
from zipfile import ZIP_DEFLATED, ZipFile

from progress import progress_run


def digest(path):
    for attempt in range(6):
        try:
            with path.open('rb') as stream:
                return hashlib.file_digest(stream,'sha256').hexdigest()
        except FileNotFoundError:
            if attempt==5:
                raise
            time.sleep(.2*2**attempt)


def copy_verified(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.is_file():
        checksum=digest(source)
        if digest(target)==checksum:
            return checksum
    with TemporaryDirectory(dir=target.parent) as temp:
        staged=Path(temp)/target.name
        with source.open('rb') as data, staged.open('w+b') as output:
            shutil.copyfileobj(data,output,1024*1024)
            output.flush()
            os.fsync(output.fileno())
            output.seek(0)
            data.seek(0)
            checksum=hashlib.file_digest(data,'sha256').hexdigest()
            if hashlib.file_digest(output,'sha256').hexdigest()!=checksum:
                raise ValueError(f'Archive copy differs from {source.name}')
        staged.replace(target)
    return checksum


def q_supplement(work,archive,source='1272'):
    required=['q_1272_coverage.json','q_1272_manifest.json','q_1272_sed.json','q_1272_photometry.csv']
    files={name:work/name for name in required}
    for folder,name in (('q-1272','q_1272_manifest.json'),('q-1272-retry','q_1272_retry_manifest.json')):
        manifest=work/name
        if not manifest.is_file():
            continue
        files[name]=manifest
        for band,row in json.loads(manifest.read_text()).items():
            if row['status']!='verified':
                continue
            path=work/folder/f'{band}.asdf'
            if digest(path)!=row['cutout_sha256']:
                raise ValueError('Source 1272 archive cutout checksum mismatch for '+band)
            files[f'{folder}/{band}.asdf']=path
    contents=''.join(f'{digest(path)}  {name}\n' for name,path in sorted(files.items()))
    name=f'roman-lmc-{source}-dataset-q-supplement.zip'
    with TemporaryDirectory(dir=archive) as temp:
        staged=Path(temp)/name
        with staged.open('w+b') as stream:
            with ZipFile(stream,'w',compression=ZIP_DEFLATED,compresslevel=6) as bundle:
                for entry,path in sorted(files.items()):
                    bundle.write(path,entry)
                bundle.writestr('SHA256SUMS',contents)
                bundle.writestr('README.txt',f'Roman LMC source {source} and its modeled neighbor. '
                                'Dataset Q program 1006 native-pixel evidence and provisional fit dispositions. '
                                'See q_1272_sed.json for band quality and measurement epochs. '
                                'Prepared as local research evidence for author review.\n'
                                + ('Requested release license: CC BY 4.0.\n' if source=='1272' else ''))
            with ZipFile(stream) as bundle:
                if bundle.testzip():
                    raise ValueError('Dataset Q archive CRC verification failed')
                for entry,path in files.items():
                    if hashlib.sha256(bundle.read(entry)).hexdigest()!=digest(path):
                        raise ValueError('Dataset Q archive member checksum mismatch')
        checksum=digest(staged)
        staged.replace(archive/name)
    return name,checksum


def main():
    work,archive,simulation=map(Path,('/output','/reported','/simulation'))
    ledger=work/'progress.sqlite3'
    archived={}
    simulated={}
    with progress_run(ledger,'lmc_discovery_archive') as record:
        for file in sorted(work.iterdir()):
            if file.name.startswith('.') or file.suffix not in ('.json','.csv') or not file.is_file():
                continue
            separated=file.name in ('native_pixel_injections.csv','wfi01_photometry_qualification_trials.csv')
            dest, checks=(simulation,simulated) if separated else (archive,archived)
            checks[file.name]=copy_verified(file,dest/file.name)
        for dirname in ('catalogs','candidate_light_curves','candidate_native_stamps','q-headers'):
            source=work/dirname
            if source.is_dir():
                for path in sorted(source.iterdir()):
                    if not path.name.startswith('.') and path.is_file():
                        name=f'{dirname}/{path.name}'
                        archived[name]=copy_verified(path,archive/name)
        if (work/'fresh-patch/manifest.json').is_file():
            archived['fresh_patch_manifest.json']=copy_verified(work/'fresh-patch/manifest.json',
                                                                  archive/'fresh_patch_manifest.json')
        for folder in sorted((work/'target_followups').glob('wfi*-*')):
            for path in sorted(folder.glob('*.json'))+sorted(folder.glob('*.csv')):
                if path.name.startswith('.') or not path.is_file():
                    continue
                filename=path.name.replace('q_1272_','dataset_q_')
                name=f'target_followups/{folder.name}/{filename}'
                archived[name]=copy_verified(path,archive/name)
            if (folder/'q_1272_sed.json').is_file():
                dest=archive/'target_followups'/folder.name
                name,value=q_supplement(folder,dest,folder.name.rsplit('-',1)[1])
                archived[f'target_followups/{folder.name}/{name}']=value
        name,checksum=q_supplement(work,archive)
        archived[name]=checksum
        record('prepare_verified_archives','succeeded',real_artifacts=len(archived),
               simulated_artifacts=len(simulated),q_supplement_sha256=checksum)
    with TemporaryDirectory(dir=archive) as temp:
        snapshot=Path(temp)/'progress.sqlite3'
        with (closing(sqlite3.connect(ledger.as_uri()+'?mode=ro',uri=True,timeout=30)) as src,
              closing(sqlite3.connect(snapshot)) as dest):
            src.backup(dest)
            if dest.execute('PRAGMA integrity_check').fetchall()!=[('ok',)]:
                raise ValueError('Exported SQLite ledger failed integrity_check')
        archived['progress.sqlite3']=digest(snapshot)
        snapshot.replace(archive/'progress.sqlite3')
    for output,checks in ((archive,archived),(simulation,simulated)):
        if checks:
            for name,value in checks.items():
                if digest(output/name)!=value:
                    raise ValueError(f'Final archived copy differs from {name}')
            manifest=''.join(f'{sha}  {name}\n' for name,sha in sorted(checks.items()))
            with TemporaryDirectory(dir=output) as temp:
                staged=Path(temp)/'SHA256SUMS'
                staged.write_text(manifest)
                staged.replace(output/'SHA256SUMS')


if __name__=='__main__':
    main()
