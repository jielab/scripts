"""Resolve BrainMeta v2 and prepare one cached autosomal SMR reference."""
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile

TRIPLET = (".besd", ".epi", ".esi")
DIRECTORY = "BrainMeta_cis_eqtl_summary"
STEM = "BrainMeta_cis_eQTL"
MERGE = ("--make-besd", "--cis-wind", "2000", "--peqtl-other", "1")


def register(env):
    source = env.get("FLT_BRAINMETA")
    if not source:
        root = env.get("FLT_EXTERNAL_ROOT") or env.get("FLT_RESOURCE_DIR")
        if not root:
            return
        default = Path(root) / "eqtl" / DIRECTORY
        if not default.exists():
            return
        source = default
    env["FLT_BRAINMETA"] = str(Path(source).expanduser().resolve())


def prefixes(source):
    path = Path(source).expanduser().resolve()
    if re.fullmatch(STEM + r"_chr\d+", path.name):
        path = path.parent
    if path.is_dir():
        if any(path.glob(STEM + "_chr*")) or path.name == DIRECTORY:
            panels = [path / f"{STEM}_chr{i}" for i in range(1, 23)]
        else:
            panels = [p.with_suffix("") for p in path.glob("*.besd")]
            if len(panels) != 1:
                raise ValueError(f"Expected 22 chromosome prefixes or one merged BrainMeta prefix in {path}")
    else:
        panels = [path]
    missing = [str(f) for p in panels for ext in TRIPLET
               if not ((f := Path(str(p) + ext)).is_file() and f.stat().st_size)]
    if missing:
        raise ValueError("Missing or empty BrainMeta input(s): " + ", ".join(missing))
    return panels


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
    if len(parts) == 1:
        return parts[0]
    exe = Path(shutil.which(env["FLT_SMR"]) or env["FLT_SMR"]).resolve(strict=True)
    sources = [Path(str(p) + ext) for p in parts for ext in TRIPLET] + [exe]
    appimage = exe.parent / "smr.AppImage"
    if appimage.is_file():
        sources.append(appimage)
    identities = [identity(f) for f in sources]
    key = hashlib.sha256(json.dumps(["brainmeta-v2", MERGE, identities]).encode()).hexdigest()
    cache = Path(env["FLT_REFERENCE_CACHE"]).resolve() / "brainmeta"
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / key
    prefix = target / STEM
    with (cache / (key + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        receipt = target / "manifest.json"
        if receipt.is_file():
            saved = json.loads(receipt.read_text())
            if all(p.is_file() and p.stat().st_size == saved["bytes"].get(p.name)
                   for p in (prefix.with_suffix(ext) for ext in TRIPLET)):
                return prefix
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
                prefixes(merged)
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
            # Only replace our own incomplete/corrupt cache under its exclusive lock.
            if target.exists():
                shutil.rmtree(target)
            os.rename(stage, target)
        print(f"[BrainMeta] {len(parts)} chromosomes, {len(wanted)} cortex probes: {prefix}", flush=True)
    return prefix


def bind(env):
    parts = prefixes(env["FLT_BRAINMETA"])
    env["FLT_BRAINMETA"] = str(prepare(env))
    if len(parts) == 22:
        env["FLT_BRAINMETA_CHR_DIR"] = str(parts[0].parent)
    else:
        env.pop("FLT_BRAINMETA_CHR_DIR", None)
