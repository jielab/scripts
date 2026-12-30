#!/usr/bin/env python3
"""Resolve BrainMeta v2 and prepare one cached autosomal SMR reference."""

# Brain panel
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile

TRIPLET = (".besd", ".epi", ".esi")
DIRECTORY = "cis-eQTL-brain"
STEM = "BrainMeta_cis_eQTL"
MERGE = ("--make-besd", "--cis-wind", "2000", "--peqtl-other", "1")


def register(env):
    env["FLT_BRAINMETA"] = str(Path(env["FLT_EQTL_ROOT"]) / DIRECTORY)


def prefixes(source):
    path = Path(source)
    if path.name != DIRECTORY or not path.is_dir():
        raise ValueError(f"Expected the 22 BrainMeta chromosome filesets in {DIRECTORY}: {path}")
    panels = [path / f"{STEM}_chr{i}" for i in range(1, 23)]
    require_triplets(panels)
    return panels


def require_triplets(panels):
    missing = [str(f) for p in panels for ext in TRIPLET
               if not ((f := Path(str(p) + ext)).is_file() and f.stat().st_size)]
    if missing:
        raise ValueError("Missing or empty BrainMeta input(s): " + ", ".join(missing))


def identity(path):
    stat = path.stat()
    return (str(path.resolve()), stat.st_size, stat.st_mtime_ns)


def probes(prefix, chromosome=None):
    result = set()
    with Path(str(prefix) + ".epi").open() as stream:
        for number, line in enumerate(stream, 1):
            columns = line.split()
            if (len(columns) != 6 or (chromosome and columns[0] != str(chromosome))
                    or (columns[0], columns[1]) in result):
                raise ValueError(f"Unexpected chromosome, probe or EPI format at {prefix}.epi line {number}")
            result.add((columns[0], columns[1]))
    if not result:
        raise ValueError(f"Empty probe list at {prefix}.epi")
    return result


def sparse_values(prefix, n_probes):
    path = Path(str(prefix) + ".besd")
    with path.open("rb") as stream:
        first = stream.read(4)
        if len(first) != 4:
            raise ValueError(f"Truncated BESD header: {path}")
        kind, = struct.unpack("<I", first)
        if kind not in (3, 0x40400000):
            return None
        header = 64 if kind == 3 else 4
        stream.seek(header)
        encoded = stream.read(8)
        if len(encoded) != 8:
            raise ValueError(f"Truncated sparse BESD header: {path}")
        count, = struct.unpack("<Q", encoded)
    expected = header + 8 + 8 * (2 * n_probes + 1) + 8 * count
    if count % 2 or expected != path.stat().st_size:
        raise ValueError(f"Inconsistent sparse BESD dimensions: {path}")
    return count // 2


def prepare(env):
    parts = prefixes(env["FLT_BRAINMETA"])
    exe = Path(shutil.which(env["FLT_SMR"]) or env["FLT_SMR"]).resolve(strict=True)
    sources = [Path(str(p) + ext) for p in parts for ext in TRIPLET] + [exe]
    appimage = exe.parent / "smr.AppImage"
    if appimage.is_file():
        sources.append(appimage)
    identities = [identity(f) for f in sources]
    key = hashlib.sha256(json.dumps(["brainmeta-v2", MERGE, identities]).encode()).hexdigest()
    # Keep the merged reference beside its source, outside the analysis lifecycle.
    cache = Path(env["FLT_BRAINMETA"]).resolve() / "merged"
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / key
    prefix = target / STEM
    with (cache / (key + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        receipt = target / "manifest.json"
        if receipt.is_file():
            try:
                saved = json.loads(receipt.read_text())
            except json.JSONDecodeError:
                saved = {}
            if (isinstance(saved, dict) and saved.get("input_files") == [list(i) for i in identities]
                    and isinstance(saved.get("bytes"), dict)
                    and all(p.is_file() and 0 < p.stat().st_size == saved["bytes"].get(p.name)
                            for p in (prefix.with_suffix(ext) for ext in TRIPLET))):
                print(f"[BrainMeta] Reusing {prefix}", flush=True)
                return prefix
        if target.exists() or target.is_symlink():
            raise RuntimeError(f"Refusing to overwrite an invalid archived BrainMeta panel: {target}")
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            stage = Path(tmp)
            wanted = set()
            counts = {}
            associations = {}
            names = []
            for i, part in enumerate(parts, 1):
                local = f"chr{i}"
                for ext in TRIPLET:
                    (stage / (local + ext)).symlink_to(str(part) + ext)
                names.append(local)
                ids = probes(part, i)
                counts[str(i)] = len(ids)
                wanted.update(ids)
                associations[str(i)] = sparse_values(part, len(ids))
            (stage / "prefixes.list").write_text("\n".join(names) + "\n")
            argv = [str(exe), "--besd-flist", "prefixes.list", *MERGE, "--out", STEM]
            with (stage / "merge.log").open("w") as log:
                run = subprocess.run(argv, cwd=stage, stdout=log, stderr=subprocess.STDOUT)
            merged = stage / STEM
            try:
                if run.returncode:
                    raise ValueError(f"SMR returned exit code {run.returncode}")
                require_triplets([merged])
                if probes(merged) != wanted:
                    raise ValueError("Merged EPI differs from the union of the 22 source probe lists")
                merged_count = sparse_values(merged, len(wanted))
                if all(n is not None for n in associations.values()) and merged_count != sum(associations.values()):
                    raise ValueError("Stored SNP–probe association count differs after merging")
                if [identity(f) for f in sources] != identities:
                    raise ValueError("A BrainMeta input changed during preparation")
            except (ValueError, OSError) as error:
                log = cache / (key + ".failed.log")
                shutil.copyfile(stage / "merge.log", log)
                raise RuntimeError(f"BrainMeta merge failed: {error}. See {log}") from error
            for name in names:
                for ext in TRIPLET:
                    (stage / (name + ext)).unlink()
            record = dict(panel="BrainMeta_Cortex", sources=[str(p) for p in parts],
                          input_files=identities, probes_per_chromosome=counts,
                          total_probes=len(wanted), stored_associations=merged_count,
                          associations_per_chromosome=associations, command=argv,
                          bytes={p.name: p.stat().st_size for p in (merged.with_suffix(e) for e in TRIPLET)})
            (stage / "manifest.json").write_text(json.dumps(record, indent=2) + "\n")
            os.rename(stage, target)
        print(f"[BrainMeta] {len(parts)} chromosomes, {len(wanted)} cortex probes: {prefix}", flush=True)
    return prefix


def bind(env):
    parts = prefixes(env["FLT_BRAINMETA"])
    env["FLT_BRAINMETA"] = str(prepare(env))
    env["FLT_BRAINMETA_CHR_DIR"] = str(parts[0].parent)


# Download the BrainMeta v2 cortex cis-eQTL BESD or select SingleBrain files from the published record.
import argparse, re, tarfile
from urllib.request import urlopen
from urllib.parse import quote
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
    target = dest / DIRECTORY
    if not target.exists():
        archive = dest / (DIRECTORY+'.tar.gz')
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
    prefixes(target)
    print(target)

def single(dest, keys, list_only):
    with urlopen(ZEN,timeout=60) as response:files=json.load(response)['files']
    for f in files: print(f['key'],f['size'],f.get('checksum',''),sep='\t')
    if list_only:return
    chosen=[f for f in files if f['key'] in keys] if keys else [f for f in files if re.search(r'(^|[_./-])(ast|astrocytes?|opc)([_./-]|$)',f['key'],re.I) and re.search(r'full|nominal',f['key'],re.I)]
    if not chosen or (keys and set(keys)!={f['key'] for f in chosen}):raise ValueError('Select official full-association file(s) or their aggregate archive with --file EXACT_KEY.')
    for f in chosen:fetch(f.get('links',{}).get('content') or 'https://zenodo.org/records/14908182/files/'+quote(f['key']),dest/Path(f['key']).name,f['checksum'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description='Download the BrainMeta v2 cortex cis-eQTL BESD or select SingleBrain files from the published record.');p.add_argument('resource',choices=['brainmeta','singlebrain','list-singlebrain'])
    p.add_argument('--dir',type=Path,required=True);p.add_argument('--file',action='append',default=[]);a=p.parse_args()
    a.dir.mkdir(parents=True,exist_ok=True)
    with (a.dir/(a.resource+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if a.resource=='brainmeta':cortex(a.dir)
        else:single(a.dir,a.file,a.resource=='list-singlebrain')
