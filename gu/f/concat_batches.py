#!/usr/bin/env python3
"""Merge selected native IBDmix batches, retaining one header and tested rosters."""
import argparse, concurrent.futures, fcntl, gzip, json, os, shutil, tempfile
from pathlib import Path
from hpc_batch import expand

def managed_files(manifest):
    paths = set()
    for kind, names in (('raw', manifest['raw_files']), ('samples', manifest['sample_counts'])):
        for name in names:
            if Path(name).name != name or name in ('', '.', '..'):
                raise ValueError('Invalid filename in concatenation manifest')
            paths.add(Path(kind) / name)
            if kind == 'samples':
                for suffix in ('.complete', '.run.meta.tsv'):
                    paths.add(Path('jobs') / (Path(name).stem + suffix))
    return paths


def publish(root, stage, manifest):
    marker = Path('concat.manifest.json')
    previous = managed_files(json.loads((root / marker).read_text())) if (root / marker).exists() else set()
    current = managed_files(manifest)
    (stage / marker).write_text(json.dumps(manifest, indent=2) + '\n')
    backup = stage / 'previous'
    saved, installed = [], []
    for kind in ('raw', 'samples', 'jobs'):
        (root / kind).mkdir(exist_ok=True)
    # The job directory also holds scheduler logs. Touch only published files.
    try:
        for path in [marker, *sorted(previous | current)]:
            if (root / path).is_file():
                (backup / path).parent.mkdir(parents=True, exist_ok=True)
                os.replace(root / path, backup / path)
                saved.append(path)
        for path in [*sorted(current), marker]:
            os.replace(stage / path, root / path)
            installed.append(path)
    except BaseException:
        for path in reversed(installed):
            (root / path).unlink()
        for path in reversed(saved):
            os.replace(backup / path, root / path)
        raise


def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--target',required=True);p.add_argument('--postfix',required=True);a=p.parse_args()
 root=a.root.resolve(); batches=[root/'batch'/(a.target+x) for x in sorted(expand(a.postfix),key=lambda x:(0,int(x)) if x.isdigit() else (1,x))]
 root.mkdir(parents=True,exist_ok=True)
 with (root/'.concat.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  inventories={kind:sorted(x.name for x in (batches[0]/kind).iterdir() if x.is_file()) for kind in ('raw','samples')}
  for kind,names in inventories.items():
   if not names: raise ValueError('Empty '+kind)
   for b in batches:
    if sorted(x.name for x in (b/kind).iterdir() if x.is_file())!=names: raise ValueError('Inventory mismatch: '+str(b/kind))
  stage=Path(tempfile.mkdtemp(prefix='.concat-',dir=root))
  try:
   for kind in ('raw','samples','jobs'): (stage/kind).mkdir()
   counts={}
   for name in inventories['samples']:
    ids=[]
    for b in batches: ids.extend((b/'samples'/name).read_text().splitlines())
    if len(ids)!=len(set(ids)): raise ValueError('Duplicate samples: '+name)
    (stage/'samples'/name).write_text('\n'.join(ids)+'\n');counts[name]=len(ids)
   for name in inventories['samples']:
    chrom=Path(name).stem; cfgs=[]
    for b in batches:
     if not (b/'jobs'/(chrom+'.complete')).exists(): raise ValueError('Incomplete: '+str(b)+' '+chrom)
     cfg=dict(l.split('\t',1) for l in (b/'jobs'/(chrom+'.run.meta.tsv')).read_text().splitlines() if '\t' in l);cfgs.append(cfg)
    keys=('genome_build','refs','coordinate_system','x_mode','lod_cut','len_cut','background_filter','export_denisovan','denisovan_call_definition','emit_lod_cut')
    if any(any(c.get(k)!=cfgs[0].get(k) for k in keys) for c in cfgs): raise ValueError('Metadata mismatch '+chrom)
    (stage/'jobs'/(chrom+'.run.meta.tsv')).write_text(''.join(k+'\t'+cfgs[0][k]+'\n' for k in keys if k in cfgs[0]))
    (stage/'jobs'/(chrom+'.complete')).write_text('concatenated\n')
   def merge(name):
    if not name.endswith('.gz'): raise ValueError('Unsupported raw file '+name)
    header=None
    with gzip.open(stage/'raw'/name,'wb',compresslevel=1) as out:
     for b in batches:
      with gzip.open(b/'raw'/name,'rb') as src:
       h=src.readline()
       if not h: raise ValueError('Empty raw '+str(b/name))
       if header is None: header=h;out.write(h)
       elif h!=header: raise ValueError('Header mismatch '+str(b/name))
       shutil.copyfileobj(src,out,1024*1024)
    print('Merged '+name,flush=True)
   with concurrent.futures.ThreadPoolExecutor(max_workers=int(os.environ.get('CONCAT_THREADS','1'))) as pool: list(pool.map(merge,inventories['raw']))
   publish(root, stage, {'batches':[b.name for b in batches], 'sample_counts':counts, 'raw_files':inventories['raw']})
   print('SUCCESS: '+str(root),flush=True)
  finally: shutil.rmtree(stage)
if __name__=='__main__':main()
