"""LSF and local entry point for GRCh38 typed YGB genotype phasing."""

import argparse
import contextlib
import fcntl
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess as sp
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "0f"
sys.path.insert(0, str(SHARED))
from chromosome_selection import select, segment
from workflow_lock import flock

EXTS = ("pgen", "psam", "pvar")
AUTOSOMES = list(map(str, range(1, 23)))
SOFTWARE = Path(os.environ.get("PHASE_SOFTWARE", "/work/sph-huangj/software/phase")).resolve()
BASE = Path(os.environ.get("DIR_WORK", "/work/sph-huangj"))
DATA = Path(
    os.environ.get(
        "PHASE_DATA", os.environ.get("IMP_DATA", Path(os.environ.get("DIR_GEN", BASE / "data/gen")) / "ygb")
    )
)
ANALYSIS = Path(os.environ.get("ANALYSIS_ROOT", BASE / "analysis")) / "ygb"
FILES = Path(os.getenv("PHASE_FILES", os.getenv("DIR_FILES", BASE / "files")))
VERSION = "YGB-phase-direct-v1"


# Pinned SHAPEIT5 b38 maps. The installer and the planning check use this same table.
PHASE_MAPS = {
    "chr1.b38.gmap.gz": "74719e16f0fe28864aeeef24160f8ee1ac4b5debce140cbc255c383357e02c12",
    "chr10.b38.gmap.gz": "cf11e39667f6088a08cf4c70644ad31aadff64bf17c450e3ab2c6c0c6edbcb4b",
    "chr11.b38.gmap.gz": "f39618dbc2034625455af4f000710deb1bb94f9751697d3ebbd638166c616cfb",
    "chr12.b38.gmap.gz": "413f2b3c7acc0f13073c57afbb39c7e1e85959e9835131b77b24939926d77371",
    "chr13.b38.gmap.gz": "89edc64d9f7b6e1bb59922eeac292e94b3fc9e677c2271f46e54a0ab786718dd",
    "chr14.b38.gmap.gz": "757e6ae7914ec7e0244f5bbfb84e8b9f26583ccba4997c44fec63ece00166989",
    "chr15.b38.gmap.gz": "de4ab5d6170fc95cdcb304e7390609042267e98344a59b4e6fba9dd75e48e393",
    "chr16.b38.gmap.gz": "6dbd8d38601e5b6700497b5452913e39f08a8e790fe1ae1b2a1236fbf6ffb256",
    "chr17.b38.gmap.gz": "6bb11166f491501bd15ce56a7e3f699e3ede134dff6c41f457f9d1a1c623a468",
    "chr18.b38.gmap.gz": "da91b3def50fb0bf5ba42247eb1747d5342a4709a795af054699f8b62788dc47",
    "chr19.b38.gmap.gz": "b98380d02f4e114234ed3c940c63131faf7c4e218b50f66f5f3df0b8cd81d698",
    "chr2.b38.gmap.gz": "d97886f9bdcc5af24e92d56fce2cb37bc6b65fb4147d4a7aa5ec5c5498bcfd77",
    "chr20.b38.gmap.gz": "015789f26d0bcb7bb4f433892a2dfc091b0995ac0abf9bebe2c5e9c01e37a16d",
    "chr21.b38.gmap.gz": "971e6bea3c756146224e78d3d409cb91dcb233b164f38633b85ac35acbab27d9",
    "chr22.b38.gmap.gz": "c23663c6e65274bc15fc44facf26535e8d59f3200af4b6e7d347890ecb7a58da",
    "chr3.b38.gmap.gz": "70b32f955d15e4f79555a406f104c17cf66938553900b4d71c37f080b781b248",
    "chr4.b38.gmap.gz": "05ce2d46dc47886a50bc2ed839aabf88855ac7910171a895af24bbd2d7faae6d",
    "chr5.b38.gmap.gz": "58a2edbca615b2f1ea606e68b314b725743886c88f55958a4c8cdf399b73a350",
    "chr6.b38.gmap.gz": "67594580eb278157b09d4697c4a91aea62bbb26e9372d913497943e1a9f02ad2",
    "chr7.b38.gmap.gz": "27f92d714a4056d60cb81c6f138929f8ba7fb045a912de1562284747eae3d209",
    "chr8.b38.gmap.gz": "f4e2d9935cf41e65439087d4a98b4d5594df9076a9132360b23b6231d68ea5a1",
    "chr9.b38.gmap.gz": "d44e3ddd4a1ba0160d7fa73314f40638b47a425f91baba6f7373307694917734",
    "chrX.b38.gmap.gz": "c39f18f2c26a356402ef564f96aff572d64a3e9b78c404db235ae7eb2474a27b",
    "chrX_par1.b38.gmap.gz": "e118ef615c299c61175fb84e1a46330b956f73571be11f44b2c6677aaeb68261",
    "chrX_par2.b38.gmap.gz": "af9491c47bd9d10ab109b7afd04a91674845c46a583f5cd48000c8736020b954",
}


def arguments():
    p = argparse.ArgumentParser(
        prog="./phase.sh",
        description="YGB | GRCh38 typed PFILEs to hap with SHAPEIT5 5.1.2",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  ./phase.sh --miss-filter 1                  # 38/typ -> 38/hap.1
  ./phase.sh --miss-filter 2                  # 38/typ -> 38/hap.2
  ./phase.sh --miss-filter 0.05 --chr 19      # 38/typ -> 38/hap.0.05
  ./phase.sh --chr autosome,X,XY --dir-in /path/38/typ --dir-out /path/38/custom
  ./phase.sh concordance --chr autosome --dir-in /path/38/hap.1

Each job writes its validated files directly to the destination. Repeat the
same command to skip completed or active jobs. The run keyword is optional.
""",
        allow_abbrev=False,
    )
    p.add_argument(
        "mode", nargs="?", default="run", choices=["run", "check", "audit", "prepare"],
        help="run (default), inspect metadata, compare APOE or validate inputs",
    )
    p.add_argument(
        "--chr", help="default: available input chromosomes. Accepts autosome, 1-22, ranges, X, XY, Y, MT"
    )
    p.add_argument(
        "--dir-in", type=Path, default=DATA / "38/typ", help="directory containing chrN.{pgen,pvar,psam}"
    )
    p.add_argument(
        "--dir-out", type=Path, help="direct output [hap.<rate> next to the typed input]"
    )
    p.add_argument(
        "--dir-work", type=Path,
        help="exact work/QC directory [phase.<rate> under PHASE_WORK or analysis/ygb]",
    )
    p.add_argument(
        "--miss-filter",
        type=float,
        metavar="RATE|2",
        help="1 (default): no site missing-rate cutoff; 0..1: reject pooled missingness > RATE; 2: use array/batch QC",
    )
    p.add_argument(
        "--ref-fasta",
        type=Path,
        default=Path(os.environ.get("IMP_FASTA38", "GRCH38.fasta.gz")),
        help="indexed GRCh38 FASTA",
    )
    p.add_argument("--keep", type=Path, help="optional eligible IIDs, one per line or header #FID IID")
    p.add_argument("--extract", type=Path, help="optional list of approved variant IDs, first column")
    p.add_argument("--sex-file", type=Path, help="optional IID SEX table to fill unknown sex on X/Y")
    p.add_argument(
        "--pilot-samples", type=int, default=0, help="limit to first N source PSAM rows, 0 for full cohort"
    )
    p.add_argument(
        "--batch-file",
        type=Path,
        default=FILES / "ygb.batch.tsv",
        help="mode 2: eid and p22000, same coding as PSAM",
    )
    p.add_argument(
        "--snp-qc", type=Path, default=FILES / "ygb_snp_qc.txt", help="mode 2: Resource 1955 marker QC"
    )
    p.add_argument(
        "--dir-lift", type=Path, default=DATA / "38/hap.LIFT", help="comparison baseline for audit --chr 19"
    )
    p.add_argument(
        "--dir-37", type=Path, default=DATA / "37/typ", help="mode 2: original PVARs for the marker QC join"
    )
    p.add_argument(
        "--panel",
        choices=["core", "extended"],
        default=None,
        help="mode 2 only: official autosomal markers plus QC-eligible APOE (core), or all qualifying markers",
    )
    p.add_argument(
        "--geno", type=float, help="legacy pooled cutoff, or per-array cutoff with --miss-filter 2 [0.05]"
    )
    p.add_argument(
        "--min-observed", type=float, help="mode 2 only: minimum usable fraction across known batches [0.80]"
    )
    p.add_argument(
        "--min-maf", type=float, help="mode 2 only: minimum MAF for additional autosomal sites [0.0001]"
    )
    p.add_argument(
        "--mind",
        type=float,
        default=1.0,
        help="maximum sample missing fraction per segment, all-missing samples always excluded",
    )
    p.add_argument("--mac", type=int, default=1, help="minimum minor allele count for phasing")
    p.add_argument("--threads", "--cores", type=int, default=32, help="threads per chromosome")
    p.add_argument("--memory-gb", type=int, default=None, help="override chromosome-specific RAM per LSF job in GiB")
    p.add_argument("--hours", type=int, default=168, help="LSF wall time")
    p.add_argument("--queue", default="38", help="LSF queue")
    p.add_argument("--submit", choices=["hpc", "local"], default="hpc",
                   help="one independent LSF job per chromosome or serial local execution")
    p.add_argument("--seed", type=int, default=15052011, help="SHAPEIT random seed")
    p.add_argument(
        "--keep-bcf",
        action="store_true",
        help="retain intermediate phased BCFs with internal sample IDs after success",
    )
    args = p.parse_args(["--help"] if sys.argv[1:] in ([], ["help"]) else None)
    if args.mode == "audit" and args.chr is None:
        args.chr = "19"
    if (min(args.threads, args.hours, args.mac) < 1 or args.pilot_samples < 0
            or (args.memory_gb is not None and args.memory_gb < 1)):
        p.error("positive resources and MAC required, pilot size must be nonnegative")
    if args.geno is not None and not 0 <= args.geno <= 1:
        p.error("--geno must be in [0,1]")
    if args.miss_filter is None:
        args.miss_filter = args.geno if args.geno is not None else 1.0
    elif args.miss_filter != 2 and args.geno is not None:
        p.error("specify either --miss-filter RATE or --geno, not both")
    if args.miss_filter == 2:
        args.geno = 0.05 if args.geno is None else args.geno
        args.panel = args.panel or "core"
        args.min_observed = 0.80 if args.min_observed is None else args.min_observed
        args.min_maf = 0.0001 if args.min_maf is None else args.min_maf
        if not 0 <= args.min_observed <= 1 or not 0 <= args.min_maf <= 0.5:
            p.error("invalid --min-observed or --min-maf")
    else:
        if not 0 <= args.miss_filter <= 1:
            p.error("--miss-filter must be a rate in [0,1] or 2 for array/batch QC")
        if any(x is not None for x in (args.panel, args.min_observed, args.min_maf)):
            p.error("--panel, --min-observed and --min-maf require --miss-filter 2")
        args.geno = args.miss_filter
        args.panel = "all"
    if not (0 <= args.geno <= 1 and 0 <= args.mind <= 1 and 0 <= args.seed < 2**31):
        p.error("missingness thresholds must be in [0,1], seed in [0,2^31)")
    args.dir_in = args.dir_in.resolve()
    if args.miss_filter == 0:
        args.miss_filter = 0.0  # Use the same output for 0 and -0.
    tag = str(args.miss_filter).removesuffix(".0")
    default_out = args.dir_in.parent / ("hap." + tag)
    if args.dir_work is None:
        root = Path(os.environ.get("PHASE_WORK") or ANALYSIS)
        args.dir_work = root / ("phase." + tag)
        if args.dir_out and args.dir_out.resolve() != default_out:
            args.dir_work /= args.dir_out.resolve().name
    args.dir_work = args.dir_work.resolve()
    if args.pilot_samples:
        if args.dir_out:
            p.error("pilot output is isolated under --dir-work. Omit --dir-out.")
        args.dir_work = args.dir_work / f"pilot-{args.pilot_samples}"
        args.dir_out = args.dir_work / "hap1"
    args.dir_out = args.dir_out or default_out
    if args.dir_out.is_symlink():
        p.error("the phase destination cannot be a symlink")
    args.dir_out = args.dir_out.resolve()
    for d in (args.dir_out, args.dir_work):
        if {"imp.LIFT", "hap.LIFT"} & set(d.parts):
            p.error("the .LIFT baselines are read-only")
    if args.dir_in.parent.name == "37" or args.dir_out.parent.name == "37":
        p.error("phase.sh operates on GRCh38. Run lift-gen on typ first.")
    if args.mode == "check":
        return args
    if args.dir_work.is_relative_to(args.dir_out):
        p.error("keep --dir-work separate from the phase output")
    if not args.pilot_samples and args.dir_out.is_relative_to(args.dir_work):
        p.error("keep --dir-out separate from the phase work directory")
    if (args.dir_out / ".ygb_phase.json").exists():
        p.error(f"Existing hap directory is closed: {args.dir_out}. Choose another --dir-out.")
    for d in [args.dir_out, args.dir_work]:
        if d == args.dir_in or args.dir_in in d.parents or d in args.dir_in.parents:
            p.error("input, work and output must be separate from the typed source")
        if d in [(DATA / "38" / g).resolve() for g in ["typ", "imp", "imp1", "hap.YGB", "hap.PHASE"]]:
            p.error("reserved original data directory: " + str(d))
    if (args.dir_out / ".chm-imputation.json").exists():
        p.error("choose an independent phase output directory")
    return args


def chromosomes(value):
    return select(value, ("X", "XY", "Y", "MT"))


def locate(folder, ch):
    """Missing filesets skip. Partial or ambiguous filesets require attention."""
    if not folder.is_dir():
        raise ValueError(f"Missing typed input directory: {folder}")
    labels = {"X": ("X", "23"), "Y": ("Y", "24"), "XY": ("XY", "25"), "MT": ("MT", "M", "26")}.get(ch, (ch,))
    found = []
    for lab in labels:
        src = folder / ("chr" + lab)
        parts = [Path(str(src) + "." + e) for e in (*EXTS, "pgen.pgi", "pvar.zst")]
        if any(os.path.lexists(p) for p in parts):
            for p in parts[:3]:
                stamp(p)
            if os.path.lexists(parts[-1]):
                raise ValueError(f"Use a single plain .pvar: {src}")
            found.append(src)
    if len(found) > 1:
        raise ValueError(f"Overlapping chromosome aliases for chr{ch} in {folder}")
    if found:
        return found[0]
    if ch == "XY":
        # Keep support for legacy embedded PARs, without treating a non-PAR-only X as XY.
        x = locate(folder, "X")
        if x:
            with x.with_suffix(".pvar").open() as stream:
                for line in stream:
                    if (
                        line.strip()
                        and not line.startswith("#")
                        and segment("38", int(line.split()[1])) != "X"
                    ):
                        return x
    return None


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stamp(path):
    p = Path(path)
    if not p.is_file() or not p.stat().st_size or Path(str(p) + ".aria2").exists():
        raise FileNotFoundError(f"Missing or incomplete file: {p}")
    st = p.stat()
    return [st.st_size, st.st_mtime_ns, st.st_ino]


def scripts():
    return {str(p): sha(p) for p in [HERE / x for x in ("phase.py", "phase_data.py", "project.py")]}


@contextlib.contextmanager
def lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as f:
        try:
            flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Another phase job holds {path}") from None
        yield


def config(a, ch):
    from phase_data import LENGTH
    from project import Reference

    src = locate(a.dir_in, ch)
    if not src:
        raise ValueError(f"Input disappeared: chr{ch}")
    if ch == "XY" and src.name in ("chrX", "chr23"):
        print(f"chrXY: reading embedded X-PAR markers from {src.name}")
    files = [str(src) + "." + e for e in EXTS]
    if Path(str(src) + ".pgen.pgi").is_file():
        files.append(str(src) + ".pgen.pgi")
    fa = str(a.ref_fasta.absolute())  # Index files can be adjacent to a symlink.
    files.extend([fa, fa + ".fai"])
    if fa.endswith((".bgz", ".bgzf", ".gz")):
        files.append(fa + ".gzi")
    sex = str(a.sex_file.resolve()) if a.sex_file and ch in ("X", "Y") else None
    keep = str(a.keep.resolve()) if a.keep else None
    extract = str(a.extract.resolve()) if a.extract else None
    files.extend(x for x in (sex, keep, extract) if x)
    segs = ["PAR1", "PAR2"] if ch == "XY" else [ch]
    tool = str(SOFTWARE / "shapeit/bin/SHAPEIT5_phase_common")
    maps = {}
    if ch not in ("Y", "MT"):
        files.append(tool)
        for seg in segs:
            label = "X_par" + seg[-1] if seg.startswith("PAR") else seg
            path = SOFTWARE / "maps" / f"chr{label}.b38.gmap.gz"
            if sha(path) != PHASE_MAPS[path.name]:
                raise ValueError(f"Map checksum mismatch: {path}. Run ./install.sh phase.")
            maps[seg] = str(path)
            files.append(str(path))
    meta = {}
    if a.miss_filter == 2 and ch not in ("Y", "MT"):
        import phase_data as phase_batch

        original = (a.dir_37 / (src.name + ".pvar")).resolve()
        if not original.is_file():
            alt = {"X": "23", "XY": "25", "23": "X", "25": "XY"}.get(src.name[3:])
            if alt:
                original = (a.dir_37 / ("chr" + alt + ".pvar")).resolve()
        meta = dict(
            pvar37=str(original), batch_file=str(a.batch_file.resolve()), snp_qc=str(a.snp_qc.resolve())
        )
        files.extend(meta.values())
        with phase_batch.op(meta["snp_qc"]) as f:
            phase_batch.columns(f.readline())
    deps = {x: stamp(x) for x in files}
    ct = "X" if ch == "XY" else ch
    ref = Reference(fa)
    if ref.index[ref.contig("chr" + ct)][0] != LENGTH[ct]:
        raise ValueError(f"Incorrect GRCh38 length for {ct} in {fa}")
    return dict(
        chrom=ch,
        segments=segs,
        src=str(src),
        out=str(a.dir_out),
        work=str(a.dir_work),
        version=VERSION,
        miss_filter=a.miss_filter,
        panel=a.panel,
        min_observed=a.min_observed,
        min_maf=a.min_maf,
        **meta,
        fasta=fa,
        sex_file=sex,
        keep=keep,
        extract=extract,
        tool=tool,
        maps=maps,
        geno=a.geno,
        mind=a.mind,
        mac=a.mac,
        pilot_samples=a.pilot_samples,
        threads=a.threads,
        seed=a.seed,
        inputs=deps,
        code=scripts(),
    )


def verify(c):
    current = scripts()
    if c["code"] != current:
        raise RuntimeError("The phase code changed since submission. Prepare a new run.")
    verify_inputs(c)


def verify_inputs(c):
    for p, expected in c["inputs"].items():
        if stamp(p) != expected:
            raise RuntimeError(f"Input changed since planning: {p}")


def products(c):
    dest = Path(c["out"])
    stem = "chr" + c["chrom"]
    return {ext: dest / f"{stem}.{ext}" for ext in EXTS}


def complete(c):
    dest = Path(c["out"])
    receipt = dest / ("chr" + c["chrom"] + ".phase.json")
    files = products(c)
    for p in [Path(str(files["pgen"]) + ".pgi"), Path(str(files["pvar"]) + ".zst")]:
        if os.path.lexists(p):
            raise ValueError(f"Unexpected companion file: {p}")
    if receipt.is_file():
        done = read(receipt)
        prior = done["plan"]
        if prior != c:
            raise ValueError(
                f"{receipt}: existing output has another input, code or setting. Use separate --dir-out and --dir-work."
            )
        if {e: stamp(p) for e, p in files.items()} != done["files"]:
            raise ValueError(f"Output has changed since validation: {receipt}")
        return True
    if (dest / ".ygb_phase.json").is_file():
        raise ValueError(f"Closed hap release lacks a matching receipt: {receipt}")
    for p in files.values():
        if os.path.lexists(p):
            raise ValueError(f"Refusing to overwrite an unverified output: {p}")
    return False


def worker(plan, keep_bcf):
    from phase_data import process
    from submission_io import atomic_json

    folder = plan.parent
    with lock(folder / "worker.lock"):
        c = read(plan)
        out = Path(c["out"])
        stampname = "chr" + c["chrom"]
        with lock(out / ("." + stampname + ".phase.lock")):
            verify(c)
            if complete(c):
                print(stampname, "already complete")
                return
            try:
                atomic_json(folder / "state.json", {"state": "RUNNING"})
                with tempfile.TemporaryDirectory(prefix="." + stampname + ".", dir=out) as tmp:
                    stage = Path(tmp)
                    qc = process(c, folder, stage)
                    # Source changes on disk do not change the loaded worker.
                    # Recheck the files before linking the validated chromosome into place.
                    verify_inputs(c)
                    targets = products(c)
                    placed = []
                    try:
                        for e, p in targets.items():
                            os.link(stage / ("data." + e), p)
                            placed.append(p)
                        files = {e: stamp(p) for e, p in targets.items()}
                        atomic_json(out / (stampname + ".phase.json"), dict(plan=c, files=files, qc=qc))
                    except BaseException:
                        for p in reversed(placed):
                            if p.samefile(stage / ("data" + p.suffix)):
                                p.unlink()
                        raise
                atomic_json(folder / "state.json", {"state": "DONE"})
            except BaseException as exc:
                atomic_json(folder / "state.json", {"state": "FAILED", "error": str(exc)})
                raise
            if not keep_bcf:
                for seg in c["segments"]:
                    for suffix in [".phased.bcf", ".phased.bcf.csi", ".ready"]:
                        (folder / (seg + suffix)).unlink(missing_ok=True)
            print(f"{stampname} complete: {qc['markers_and_calls']['output_variants']} markers -> {out}")


def lsf_state(folder):
    path = folder / "submission.json"
    if not path.is_file():
        return None
    rec = read(path)
    if rec["status"] in ("submitting", "unknown"):
        raise RuntimeError(f"Uncertain LSF receipt. Inspect {path} before retrying.")
    if rec["status"] != "submitted":
        return None
    key = str(rec["job_id"])
    if "index" in rec:  # Receipts from earlier array submissions.
        key += f"[{rec['index']}]"
    r = sp.run(
        ["bjobs", "-a", "-noheader", "-o", "stat", key],
        text=True,
        capture_output=True,
        env={**os.environ, "LC_ALL": "C"},
        timeout=60,
    )
    if re.search(
        r"Job\s*<[^>]+>\s+(?:is\s+)?not found|No unfinished job|No matching job", r.stdout + r.stderr, re.I
    ):
        return None
    code = r.stdout.strip()
    if r.returncode or not code:
        raise RuntimeError(f"Cannot check {key}: " + r.stderr)
    if code in ("DONE", "EXIT"):
        return None
    return f"{key} {code}"


def default_memory_gb(chrom):
    if chrom in {"XY", "Y", "MT"}:
        return 32
    if chrom in {"20", "21", "22"}:
        return 128
    return 192


def dispatch(a, plans):
    from lsf_submit import require_submitted, submit_attempt
    from qiming_resources import cpu_slots
    from submission_io import atomic_json

    logs = a.dir_work / "logs"
    logs.mkdir(exist_ok=True)
    # No installation, activation, online lookup or login-node relative path in a worker.
    body = "#!/usr/bin/env bash\nset -euo pipefail\numask 077\nunset PYTHONPATH PYTHONHOME\n"
    body += "export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1\n"
    for plan in plans:
        plan = plan.resolve()
        name = plan.parent.name
        receipt = plan.parent / "submission.json"
        memory = a.memory_gb if a.memory_gb is not None else default_memory_gb(name[3:])
        queue, slots = cpu_slots(a.queue, a.threads, memory, a.hours)
        resources = ["bsub", "-q", queue, "-n", str(slots), "-W", f"{a.hours}:00",
                     "-R", f"span[hosts=1] rusage[mem={memory}GB/host]"]
        argv = [*resources, "-J", f"phase.{a.miss_filter:g}.{name}",
                "-o", str(logs / "%J.out"), "-e", str(logs / "%J.err")]
        script = body + "cd -- " + shlex.quote(str(plan.parent)) + "\n"
        script += "exec " + shlex.join([sys.executable, "-Bu", str(HERE / "phase.py"),
                                        "worker", str(plan), str(int(a.keep_bcf))]) + "\n"
        rec = submit_attempt(argv, script=script, persist=lambda r, p=receipt: atomic_json(p, r))
        jid = require_submitted(rec, receipt)
        print(f"{name}: LSF {jid} ({queue}, {slots} slots, {a.threads} threads, {memory} GiB)  {logs}/{jid}.out", flush=True)


def check_output(a):
    """Keep existing data and prevent mixing filter settings across chromosomes."""
    for pgen in a.dir_out.glob("chr*.pgen"):
        receipt = pgen.with_suffix(".phase.json")
        if not receipt.is_file():
            raise ValueError(f"Refusing to mix unverified data with phase results: {pgen}")
        prior = read(receipt)["plan"]
        keys = ("miss_filter", "panel", "geno", "min_observed", "min_maf", "mac", "mind", "pilot_samples")
        if Path(prior["src"]).parent != a.dir_in or any(prior.get(k) != getattr(a, k) for k in keys):
            raise ValueError(f"{pgen}: existing output has another input or QC setting. Use another --dir-out.")


def main():
    if sys.argv[1:] == ["--list-install-maps"]:
        for name, digest in PHASE_MAPS.items():
            print(digest, name, sep="  ")
        return
    if sys.argv[1:2] == ["worker"] and len(sys.argv) == 4:
        worker(Path(sys.argv[2]), sys.argv[3] == "1")
        return
    a = arguments()
    if a.mode in ("prepare", "run", "check"):
        label = (
            "array/batch QC"
            if a.miss_filter == 2
            else "no site missing-rate cutoff"
            if a.miss_filter == 1
            else "pooled site cutoff"
        )
        print(f"--miss-filter {a.miss_filter:g} ({label})  work={a.dir_work}")
    requested = chromosomes(a.chr) if a.chr is not None else AUTOSOMES + ["X", "XY", "Y", "MT"]
    chroms = []
    for ch in requested:
        if locate(a.dir_in, ch):
            chroms.append(ch)
        elif a.chr is not None:
            if ch not in ("Y", "MT"):
                raise ValueError(f"Missing requested typed chromosome {ch}")
            print(f"SKIP chr{ch} (absent)")
    if not chroms:
        raise ValueError(f"None of the requested typed chromosomes is available in {a.dir_in}")
    print("Chromosomes:", ",".join(chroms))
    if not (SOFTWARE / "py/bin/python").is_file():
        raise RuntimeError("Run ./install.sh phase on the login node first")
    from phase_data import Samples, Typed
    from submission_io import atomic_json

    if a.mode == "audit":
        import phase_data as phase_batch

        if chroms != ["19"]:
            raise ValueError("audit compares the APOE pair. Use --chr 19")
        c = read(a.dir_work / "chr19/plan.json")
        if (
            c.get("miss_filter") != a.miss_filter
            or c["out"] != str(a.dir_out)
            or c["src"] != str(locate(a.dir_in, "19"))
            or not complete(c)
        ):
            raise ValueError("Verify the chr19 plan and output before audit")
        verify(c)
        if a.dir_lift.resolve() == Path(c["out"]).resolve():
            raise ValueError("Use an independent comparison directory")
        phase_batch.audit(c, Path(c["out"]), a.dir_lift)
        verify(c)
        return
    if a.mode == "check":
        import phase_data as phase_batch

        for ch in chroms:
            c = config(a, ch)
            typed = Typed(c, Samples(c))
            phase_batch.inspect(c, typed)
        return

    pending = []
    with lock(a.dir_work / ".submit.lock"):
        check_output(a)
        for ch in chroms:
            c = config(a, ch)
            folder = a.dir_work / ("chr" + ch)
            plan = folder / "plan.json"
            if complete(c):
                if not plan.is_file():
                    atomic_json(plan, c)
                print(folder.name, "DONE", Path(c["out"]))
                continue
            if folder.exists() and (active := lsf_state(folder)):
                if not plan.is_file() or read(plan) != c:
                    raise ValueError(f"{folder}: {active} already uses a different plan")
                print(folder.name, active, "already submitted")
                continue
            with lock(folder / "worker.lock"):
                if not plan.is_file() or read(plan) != c:
                    # Replanning is safe only without old, reusable checkpoints.
                    if list(folder.glob("*.ready")):
                        raise ValueError(
                            f"{folder}: completed intermediate from a different plan. Use another --dir-work."
                        )
                samples = Samples(c)
                typed = Typed(c, samples)
                if samples.batch is not None:
                    print(folder.name, "Field 22000:", dict(samples.counts))
                sizes = ", ".join(f"{k}={len(v)}" for k, v in typed.groups.items())
                print(
                    f"{folder.name}: {len(samples.index)} eligible before sample QC, {sizes} pre-QC candidates -> {a.dir_out}"
                )
                del samples, typed
                atomic_json(plan, c)
                atomic_json(folder / "state.json", {"state": "PREPARED"})
                pending.append(plan)
        if a.mode == "prepare":
            print("Preflight complete. No jobs submitted.")
        elif pending and a.submit == "hpc":
            if shutil.which("bsub") is None:
                raise RuntimeError("No bsub in PATH. Use the login node or --submit local.")
            dispatch(a, pending)
        elif pending:
            for plan in pending:
                worker(plan, a.keep_bcf)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, sp.SubprocessError) as e:
        sys.exit(f"[phase] {e}")
