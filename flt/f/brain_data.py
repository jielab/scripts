#!/usr/bin/env python3
"""Download the BrainMeta v2 cortex cis-eQTL BESD or select SingleBrain files from the published record."""
import argparse, fcntl, hashlib, json, os, re, shutil, subprocess, tarfile, tempfile
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import quote
from brain_panel import DIRECTORY, TRIPLET, prefixes
BRAIN='https://yanglab.westlake.edu.cn/data/SMR/BrainMeta_cis_eqtl_summary.tar.gz'
ZEN='https://zenodo.org/api/records/14908182'
def fetch(url,path,checksum=None):
    if not path.exists():
        partial=path.with_name(path.name+'.part')
        subprocess.run(['curl','-fL','--retry','4','-C','-','-o',str(partial),url],check=True)
        if checksum:verify(partial,checksum)
        os.replace(partial,path)
    elif checksum:verify(path,checksum)
def verify(file,checksum):
    name,value=checksum.split(':',1)
    h=hashlib.new(name)
    with file.open('rb') as f:
        while chunk:=f.read(4<<20):h.update(chunk)
    if h.hexdigest()!=value:raise ValueError(f'Checksum mismatch: {file}')
def cortex(dest):
    target = dest if dest.name == DIRECTORY else dest / DIRECTORY
    legacy = dest / 'BrainMeta_v2'
    if not target.exists() and legacy.is_dir():
        target = legacy
    if not target.exists():
        archive = dest / 'BrainMeta_cis_eqtl_summary.tar.gz'
        fetch(BRAIN, archive)
        with tempfile.TemporaryDirectory(dir=dest) as tmp, tarfile.open(archive, 'r:gz') as tar:
            stage = Path(tmp) / DIRECTORY
            stage.mkdir()
            for member in tar:
                name = Path(member.name)
                if member.isfile() and name.suffix in (*TRIPLET, '.summary'):
                    path = stage / name.name
                    if path.exists():
                        raise ValueError(f'Duplicate archive member: {name.name}')
                    with tar.extractfile(member) as src, path.open('wb') as dst:
                        shutil.copyfileobj(src, dst)
            prefixes(stage)
            stage.rename(target)
    parts = prefixes(target)
    source = (parts[0] if len(parts) == 1 else target).resolve()
    (dest / 'brainmeta.prefix').write_text(str(source) + '\n')
    print(source)

def single(dest, keys, list_only):
    with urlopen(ZEN,timeout=60) as response:files=json.load(response)['files']
    for f in files: print(f['key'],f['size'],f.get('checksum',''),sep='\t')
    if list_only:return
    chosen=[f for f in files if f['key'] in keys] if keys else [f for f in files if re.search(r'(^|[_./-])(ast|astrocytes?|opc)([_./-]|$)',f['key'],re.I) and re.search(r'full|nominal',f['key'],re.I)]
    if not chosen or (keys and set(keys)!={f['key'] for f in chosen}):raise ValueError('Select official full-association file(s) or their aggregate archive with --file EXACT_KEY.')
    for f in chosen:fetch(f.get('links',{}).get('content') or 'https://zenodo.org/records/14908182/files/'+quote(f['key']),dest/Path(f['key']).name,f['checksum'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('resource',choices=['brainmeta','singlebrain','list-singlebrain'])
    p.add_argument('--dir',type=Path,required=True);p.add_argument('--file',action='append',default=[]);a=p.parse_args()
    a.dir.mkdir(parents=True,exist_ok=True)
    with (a.dir/(a.resource+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if a.resource=='brainmeta':cortex(a.dir)
        else:single(a.dir,a.file,a.resource=='list-singlebrain')
