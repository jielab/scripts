#!/usr/bin/env python3
"""Migrate completed YGB imputation products in place. Default is preview.

  python YGB_cleanup.py --chr 8-22,X,XY,Y
  python YGB_cleanup.py --chr 8-22,X,XY,Y --apply
  python YGB_cleanup.py --chr 1-7 --apply

--apply removes verified work aliases AND permanently removes BCF and CSI.
It leaves ordinary PGEN/PVAR/PSAM, any PGI, sample map and INFO table in imp.
No genotype scans by default. The existing publication QC and recorded
file identities are checked. Optional --check-hds uses YGB_check_hds.py.
For exact original IMPUTE5 GT/DS use --keep-bcf with --apply instead.
chrY is not an IMPUTE5 target in this workflow and is reported only.
Run in the YGB environment with bjobs available for LSF plans.
"""
import argparse
from contextlib import contextmanager
import ctypes
import errno
import fcntl
import json
from functools import cache
import contextlib
import os
from pathlib import Path
import re
import subprocess as sp
import sys
import tempfile
import time

PANEL = "1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps.biallelic.2504.bcf.gz"
class _Flock(ctypes.Structure):
    _fields_ = [("type", ctypes.c_short), ("whence", ctypes.c_short),
                ("start", ctypes.c_longlong), ("length", ctypes.c_longlong),
                ("pid", ctypes.c_int)]


def flock(file, operation):
    """fcntl.flock-compatible flags using a descriptor-scoped record lock."""
    fd = file if isinstance(file, int) else file.fileno()
    mode = operation & ~fcntl.LOCK_NB
    if mode not in (fcntl.LOCK_SH, fcntl.LOCK_EX, fcntl.LOCK_UN):
        raise ValueError("Invalid file-lock operation")
    # Conda Python may have been compiled against pre-3.15 Linux headers even
    # when the running kernel supports OFD locks. 37 is the Linux LP64 UAPI
    # command (also exercised by the cross-node deployment probe).
    command = getattr(fcntl, "F_OFD_SETLK", 37 if sys.platform == 'linux'
                      and ctypes.sizeof(ctypes.c_long) == 8 else None)
    if command is None:
        raise RuntimeError("Linux OFD record locks are required for cross-node cache safety")
    kind = {fcntl.LOCK_SH: fcntl.F_RDLCK, fcntl.LOCK_EX: fcntl.F_WRLCK,
            fcntl.LOCK_UN: fcntl.F_UNLCK}[mode]
    record = bytes(_Flock(kind, os.SEEK_SET, 0, 0, 0))
    # Poll nonblocking: bounded waits allow Python signal handlers to run, and
    # long lock waits remain visible in scheduler logs.
    started = last = time.monotonic()
    while True:
        try:
            fcntl.fcntl(fd, command, record)
            return
        except OSError as error:
            if error.errno not in (errno.EAGAIN, errno.EACCES):
                raise
            if operation & fcntl.LOCK_NB:
                raise BlockingIOError(errno.EAGAIN, "Shared filesystem lock is held") from error
            now = time.monotonic()
            if now - last >= 60:
                try:
                    name = os.readlink(f"/proc/self/fd/{fd}")
                except OSError:
                    name = str(fd)
                print(f"[lock] waiting {now-started:.0f}s: {name}", flush=True)
                last = now
            time.sleep(.25)


@contextmanager
def file_lock(path, *, exclusive=True, wait=True):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    # Read locks also use O_RDWR: the same descriptor may later be upgraded.
    with path.open("a+") as stream:
        flock(stream, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH)
              | (0 if wait else fcntl.LOCK_NB))
        yield stream



shared_flock = flock

def data_root():
    return Path(os.getenv("IMP_DATA", "/work/sph-huangj/data/gen/ygb"))


def stamp(p):
    st = Path(p).stat()
    return [str(Path(p).resolve()), st.st_size, st.st_mtime_ns]


def atomic_json(path, value):
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", delete=False) as file:
        json.dump(value, file, indent=1)
    os.replace(file.name, path)


PRODUCTS = (".pgen", ".psam", ".bcf", ".bcf.csi", ".samples.tsv", ".info.tsv.gz", ".pvar")
MANIFEST = ".chm-imputation.json"


@contextlib.contextmanager
def output_state(c):
    folder = Path(c["output"])
    folder.mkdir(parents=True, exist_ok=True)
    # OFD write locks need an O_RDWR regular file, not a directory descriptor.
    with lock(folder.parent / ("." + folder.name + ".impute-output.lock")):
        marker = folder / MANIFEST
        identity = {"format": 1, "build": "GRCh38", "panel": PANEL,
                    "target": c["source"], "first_n_samples": c["pilot_samples"]}
        if marker.is_file():
            state = json.loads(marker.read_text())
            if state.get("identity") != identity:
                raise ValueError(f"Different target cohort or panel already owns {folder}")
        else:
            if any(folder.iterdir()):
                raise FileExistsError(f"{folder} already contains data. Preserve the previous release or choose --dir-out.")
            state = {"identity": identity, "chromosomes": {}}
        yield marker, state


def recorded_jobs(plan):
    path = plan / "jobs.tsv"
    if not path.is_file():
        return []
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if any(len(row) != 4 or not row[0].isdigit() for row in rows):
        raise ValueError(f"Invalid LSF job journal: {path}")
    return rows


@cache
def lsf_states(jid):
    # A grouped job has the same ID in several journals. Query it once per CLI invocation.
    res = sp.run(["bjobs", "-a", "-noheader", "-o", "stat", jid],
                 capture_output=True, text=True, timeout=90, env={**os.environ, "LC_ALL": "C"})
    reply = (res.stdout + " " + res.stderr).strip()
    if re.search(r"Job\s*<[^>]+>\s+(?:is\s+)?not found|No unfinished job|No matching job", reply, re.I):
        return ["EXPIRED"]
    states = res.stdout.split()
    if res.returncode or not states or set(states) - {
        "PEND", "RUN", "WAIT", "PSUSP", "USUSP", "SSUSP", "UNKWN", "ZOMBI", "PROV", "DONE", "EXIT"
    }:
        raise RuntimeError(f"Could not establish LSF status for {jid}: {reply}")
    return states


def active_jobs(rows):
    return [row[0] for row in rows if set(lsf_states(row[0])) - {"DONE", "EXIT", "EXPIRED"}]


BCF_PRODUCTS = (".bcf", ".bcf.csi")
PGEN_PRODUCTS = tuple(ext for ext in PRODUCTS if ext not in BCF_PRODUCTS)


def regular_id(path):
    """Never treat a symlink, special file or empty file as a published product."""
    import stat
    st = path.lstat()
    if not stat.S_ISREG(st.st_mode) or not st.st_size:
        raise ValueError(f"Expected a nonempty regular file: {path}")
    return [st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns]


def verified_qc(result):
    qc = json.loads((result / "qc.json").read_text())
    if (not qc.get("verified_info_rows") or qc["verified_info_rows"] != qc["variants"]
            or qc.get("verified_ref_alt") != qc["variants"] or not qc.get("native_info_columns")
            or not qc.get("samples")):
        raise ValueError(f"{result}: no verified INFO release. Batch BCFs preserved.")
    return qc


def checked_folder(plan, c, name):
    result = plan / (name + ".finished")
    out = Path(c["output"])
    if (name != plan.name or c["names"] != [name] or plan.resolve() != plan
            or out.resolve() != out or result.resolve() != result
            or not result.is_dir() or result.samefile(out)
            or out.is_relative_to(plan) or plan.is_relative_to(out)):
        raise ValueError(f"{name}: inconsistent release or working directory")
    return result, out


def check_fileset(name, out, receipt):
    core = {str(out / (name + e)) for e in PGEN_PRODUCTS}
    if os.path.lexists(out / (name + ".pgen.pgi")):
        core.add(str(out / (name + ".pgen.pgi")))
    bcfs = {str(out / (name + e)) for e in BCF_PRODUCTS}
    if set(receipt) not in (core, core | bcfs):
        raise ValueError(f"{name}: unexpected release file list")
    for path, old in receipt.items():
        if stamp(path) != old:
            raise ValueError(f"Published file changed: {path}")
        regular_id(Path(path))
    return set(receipt) == core


def work_aliases(result, out, receipt):
    """Only verified names of the very same files may be unlinked from a legacy plan."""
    aliases = []
    for key in receipt:
        dst = Path(key)
        src = result / dst.name
        expected = 1
        if src.is_symlink():
            if src.resolve(strict=True) != dst:
                raise ValueError(f"Wrong symlink target: {src}")
            aliases.append(src)
        elif os.path.lexists(src):
            if not src.samefile(dst):
                raise ValueError(f"Independent work file left untouched: {src}")
            expected = 2
            aliases.append(src)
        if dst.parent != out or dst.stat().st_nlink != expected:
            raise ValueError(f"Unexpected hard links: {dst}")
    return aliases


def retire_pair(plan, out, name, receipt, record, apply):
    """The compact receipt is committed first. A retry may remove only the recorded inodes."""
    if record["retained"] != receipt or not check_fileset(name, out, receipt):
        raise ValueError(f"{name}: incomplete PGEN receipt")
    targets = []
    for ext in BCF_PRODUCTS:
        path = out / (name + ext)
        if os.path.lexists(path):
            if regular_id(path) != record["removed"].get(ext) or path.stat().st_nlink != 1:
                raise ValueError(f"Changed BCF or extra hard link. Preserving {path}")
            targets.append(path)
    for path in targets:
        print(("REMOVE " if apply else "WOULD REMOVE ") + str(path), flush=True)
        if apply:
            path.unlink()


def cleanup_one(a, name):
    out = Path(a.dir_out).expanduser().resolve(strict=True)
    manifest = out / MANIFEST
    owner = json.loads(manifest.read_text())["chromosomes"].get(name)
    if name == "chrY":
        found = [name+ext for ext in (*PRODUCTS, ".pgen.pgi") if os.path.lexists(out/(name+ext))]
        print("chrY: SKIP, outside the imputation panel. " +
              ("Left untouched: " + ", ".join(found) if found else "No Y products found."))
        return
    if not owner:
        raise ValueError(f"{name}: no plan owns this release")
    plan = Path(owner)
    if a.dir_work and plan.parent != Path(a.dir_work).expanduser().resolve(strict=True):
        raise ValueError(f"{name}: --dir-work does not match {plan}")
    if plan.name != name or not (plan / "config.json").is_file() or plan.resolve() != plan:
        raise ValueError(f"Missing or unexpected plan: {plan}")
    # Same cross-node OFD locks as submit and worker. Never modify a frozen worker.
    with file_lock(plan.parent / ".submit.lock", wait=False), file_lock(plan / ".worker.lock", wait=False):
        c = json.loads((plan / "config.json").read_text())
        result, folder = checked_folder(plan, c, name)
        if folder != out or c.get("build") != "38":
            raise ValueError(f"{name}: wrong release directory or build")
        if (plan / "submission.json").exists() or (plan / "queue-wave.json").exists():
            raise ValueError(f"{name}: pending submission")
        jobs = active_jobs(recorded_jobs(plan))
        if jobs:
            raise ValueError(f"{name}: active LSF jobs {jobs}")
        qc = verified_qc(result)
        current = plan / (name + ".published.json")
        retired = plan / (name + ".bcf-retired.json")
        receipt = json.loads(current.read_text())
        compact = check_fileset(name, out, receipt)
        aliases = work_aliases(result, out, receipt)
        dropping = a.drop_bcf and not compact
        bcf = out / (name + ".bcf")
        amount = bcf.stat().st_size / 1e9 if dropping else 0
        print(f"{name}: work aliases={len(aliases)}, drop_bcf={dropping}, BCF GB to free={amount:.3f}", flush=True)
        # Slow checks never hold the common release lock needed by other chromosomes.
        audit = {"mode": "existing publication QC and metadata only"}
        if dropping and a.apply and a.check_hds:
            helper = Path(__file__).resolve().with_name("YGB_check_hds.py")
            if not helper.is_file():
                raise ValueError(f"Optional HDS helper missing: {helper}")
            sp.run([sys.executable, "-Bu", str(helper), "--chr", name[3:],
                    "--dir-in", str(out), "--threads", str(a.threads),
                    *(["--validate"] if a.validate else [])], check=True)
            audit = {"mode": "HDS sample passed", "full_validate": a.validate}
        with output_state(c) as (marker, state):
            if (state["chromosomes"].get(name) != str(plan) or json.loads(current.read_text()) != receipt
                    or check_fileset(name, out, receipt) != compact or work_aliases(result, out, receipt) != aliases):
                raise ValueError(f"{name}: release changed during cleanup")
            for src in aliases:
                print(("UNLINK " if a.apply else "WOULD UNLINK ") + str(src), flush=True)
                if a.apply:
                    dst = out / src.name
                    if not src.samefile(dst) or dst.is_symlink() or stamp(dst) != receipt[str(dst)]:
                        raise ValueError(f"Changed work alias: {src}")
                    src.unlink()
                    if dst.stat().st_nlink != 1 or stamp(dst) != receipt[str(dst)]:
                        raise ValueError(f"Unexpected file state: {dst}")
            if dropping:
                if not a.apply:
                    print(f"{name}: --apply will remove {bcf} and its CSI")
                    return
                previous = receipt
                receipt = dict(previous)
                removed = {}
                for ext in BCF_PRODUCTS:
                    path = out / (name + ext)
                    del receipt[str(path)]
                    removed[ext] = regular_id(path)
                check_fileset(name, out, receipt)
                record = dict(previous=previous, retained=receipt, removed=removed, audit=audit)
                atomic_json(retired, record)
                atomic_json(current, receipt)
            if a.drop_bcf and retired.is_file():
                retire_pair(plan, out, name, receipt, json.loads(retired.read_text()), a.apply)
            if not published(plan, name):
                raise ValueError(f"{name}: publication no longer matches")
            if a.apply:
                print(f"{name}: DONE, all retained products are standalone regular files", flush=True)


def cleanup():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    p.add_argument("--chr", required=True)
    p.add_argument("--dir-out", default=os.getenv("IMP_OUT_DIR") or str(data_root() / "38/imp"))
    p.add_argument("--dir-work")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--apply", action="store_true")
    p.add_argument("--keep-bcf", dest="drop_bcf", action="store_false",
                   help="remove work aliases only, retaining the released BCF and CSI")
    p.add_argument("--check-hds", action="store_true", help="also repeat the sampled HDS comparison")
    p.add_argument("--validate", action="store_true")
    a = p.parse_args()
    if a.threads < 1 or ((a.validate or a.check_hds) and not a.drop_bcf):
        p.error("Use positive threads. --validate cannot be combined with --keep-bcf.")
    a.check_hds = a.check_hds or a.validate
    if not a.apply:
        print("PREVIEW only: no products or receipts will be changed.")
    elif a.drop_bcf:
        print("APPLY: permanent removal of BCF/CSI and work aliases for verified releases.", flush=True)
    failed = []
    selected = chromosomes(a.chr, inspect_y=True)
    for chrom in selected:
        try:
            cleanup_one(a, "chr" + chrom)
        except (OSError, ValueError, RuntimeError, KeyError, sp.SubprocessError) as exc:
            failed.append(chrom)
            print(f"chr{chrom}: STOP {exc}", file=sys.stderr, flush=True)
    if failed:
        raise SystemExit("Check these chromosomes: " + ",".join(failed))


@contextlib.contextmanager
def lock(path, *, shared=False):
    with open(path, "a+") as f:
        shared_flock(f, fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
        yield


def chromosomes(value, *, inspect_y=False):
    autosomes = list(map(str, range(1, 23)))
    valid = set(autosomes) | {"X", "XY", "Y", "MT"}
    out = []
    for token in value.split(","):
        token = token.strip().upper()
        if token == "AUTOSOME":
            out.extend(autosomes)
            continue
        token = token.removeprefix("CHR")
        match = re.fullmatch(r"(\d+)-(?:CHR)?(\d+)", token)
        if match:
            a, b = map(int, match.groups())
            if not 1 <= a <= b <= 22:
                raise SystemExit(f"Invalid chromosome range: {token}")
            out.extend(map(str, range(a, b+1)))
        else:
            out.append(token)
    if set(out)-valid or len(out) != len(set(out)):
        raise SystemExit("--chr expects unique chromosomes, e.g. autosome,X,XY,Y,MT")
    if inspect_y:
        if "MT" in out:
            raise SystemExit("MT is not an imputation product")
        return out
    for ch in out:
        if ch in ("Y","MT"):
            print(f"SKIP chr{ch}: outside this imputation panel")
    return [ch for ch in out if ch not in ("Y","MT")]


def published(plan, name):
    receipt = plan / (name + ".published.json")
    if not receipt.is_file():
        return False
    products = json.loads(receipt.read_text())
    if not any(Path(path).name == name + ".info.tsv.gz" for path in products):
        raise ValueError(f"{name}: legacy release without verified INFO. Preserving existing files.")
    out = Path(next(iter(products))).parent
    if any(not Path(p).is_file() or Path(p).is_symlink() or stamp(p) != old for p, old in products.items()):
        return False
    check_fileset(name, out, products)
    return True


if __name__ == "__main__":
    os.umask(0o077)
    cleanup()
