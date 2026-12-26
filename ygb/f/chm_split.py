"""Split the original, already phased CHM13 BCF, keeping its native coordinates."""
import argparse
import fcntl
import hashlib
import json
import os
import re
import shlex
import subprocess as sp
import sys
import tempfile
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent / "0f"))
from qiming_resources import cpu_slots
from chromosome_selection import PAR, select

VERSIONS = ["biallelic.2504", "2504", "3202", "biallelic.3202"]
PREFIX = "1KGP.CHM13v2.0.whole_genome.recalibrated.snp_indel.pass.phased.native_maps."


def bcf(*args):
    return sp.check_output(["bcftools", *map(str, args)], text=True)


def fingerprint(path):
    st = path.stat()
    return [str(path.resolve()), st.st_size, st.st_mtime_ns]


def migrate_panel_path(current, owned, qc):
    """Rebase receipts for a same-parent 38.t2t -> chm13 directory rename."""
    if not owned.exists():
        return
    prior = json.loads(owned.read_text())
    old_root = Path(prior[1]).parent.parent
    new_root = Path(current[1]).parent.parent
    if (new_root.name != "chm13" or old_root.name.lower() != "38.t2t"
            or old_root.parent != new_root.parent
            or (old_root.exists() and not new_root.samefile(old_root))):
        return

    def new_path(path):
        path = Path(path)
        return str(new_root / path.relative_to(old_root)) if path.is_relative_to(old_root) else str(path)

    # The original receipts contain the source path, size and nanosecond mtime.
    rebased = list(prior)
    rebased[1], rebased[4] = new_path(prior[1]), new_path(prior[4])
    rebased[5] = [[new_path(path), size, mtime] for path, size, mtime in prior[5]]
    if rebased != current:
        return
    if qc.is_file():
        old_products = json.loads(qc.read_text())
        products = [Path(current[4]), Path(current[4] + ".csi")]
        # A restart between the two receipt renames can see the new QC first.
        actual = [fingerprint(path) for path in products] if all(p.is_file() for p in products) else []
        if old_products != actual:
            expected = [[new_path(path), size, mtime] for path, size, mtime in old_products]
            if expected != actual:
                raise ValueError(f"Existing split products changed during panel move: {products[0]}")
            tmp = qc.with_suffix(".tmp")
            tmp.write_text(json.dumps(actual))
            tmp.replace(qc)
    tmp = owned.with_suffix(".tmp")
    tmp.write_text(json.dumps(current))
    tmp.replace(owned)


def worker(task, work, threads):
    version, src, chrom, count, dest, stamps, *regions = task
    source, dest = Path(src), Path(dest)
    idx = Path(str(dest) + ".csi")
    dest.parent.mkdir(parents=True, exist_ok=True)
    state = work / version / chrom
    state.mkdir(parents=True, exist_ok=True)
    with (state / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        def check_inputs():
            if [fingerprint(source), fingerprint(Path(src + ".csi"))] != stamps:
                raise RuntimeError(f"Input changed since planning: {source}")
        check_inputs()
        owned = state / "source.json"
        qc = state / "complete.json"
        migrate_panel_path(task, owned, qc)
        if owned.exists() and json.loads(owned.read_text()) != task:
            raise ValueError(f"Split source changed for {dest}; select a fresh output or archive the old split.")
        if qc.is_file() and dest.exists() and idx.exists():
            if json.loads(qc.read_text()) == [fingerprint(dest), fingerprint(idx)]:
                print(f"Complete: {dest}")
                return
        if not owned.exists():
            if os.path.lexists(dest) or os.path.lexists(idx):
                raise FileExistsError(f"Existing output without split provenance: {dest}")
            new = state / "source.tmp"
            new.write_text(json.dumps(task))
            new.replace(owned)
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".split-") as tmp:
            out = Path(tmp) / "slice.vcf.gz"
            region = regions[0] if regions else chrom
            bcf("view", "--no-version", "--regions-overlap", "0", "-r", region, "-Oz", "--threads", threads, "-o", out, source)
            if regions:
                # The CSI count for physical chrX includes both X and XY.
                count = bcf("query", "--regions-overlap", "0", "-r", region, "-f", "%POS\\n", source).count("\n")
                if count == 0:
                    raise ValueError(f"No variants in {region}")
            bcf("index", "--csi", "--threads", threads, out)
            if int(bcf("index", "-n", out)) != count or bcf("query", "-l", out) != bcf("query", "-l", source):
                raise ValueError(f"Split row count or sample order mismatch: {chrom}")
            check_inputs()
            out.replace(dest)
            Path(str(out) + ".csi").replace(idx)
        new = state / "complete.tmp"
        new.write_text(json.dumps([fingerprint(dest), fingerprint(idx)]))
        new.replace(qc)
        print(f"{dest}: {count} records", flush=True)


def main():
    if sys.argv[1] == "worker":
        manifest = Path(sys.argv[2]).resolve()
        os.chdir(manifest.parent)
        plan = json.loads(manifest.read_text())
        worker(plan["tasks"][int(os.environ["LSB_JOBINDEX"]) - 1], manifest.parent.parent, plan["threads"])
        return
    p = argparse.ArgumentParser()
    p.add_argument("--chr", default="autosome")
    p.add_argument("--panel", choices=[*VERSIONS, "all"], default=VERSIONS[0])
    p.add_argument("--submit", choices=["local", "hpc"], default="hpc")
    p.add_argument("--wait", action="store_true")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--queue", default="33")
    a = p.parse_args(sys.argv[2:])
    if min(a.threads, a.jobs) < 1:
        p.error("threads and jobs must be positive")
    base = Path(os.environ["IMP_REF"]).resolve()
    work = Path(os.getenv("CHM_SPLIT_WORK", "/work/sph-huangj/analysis/ygb/gen/split_CHM")).resolve()
    try:
        chrs = select(a.chr, ("X", "XY", "Y", "M", "MT"))
    except ValueError as exc:
        p.error(str(exc))
    (lo1, hi1), (lo2, hi2) = PAR["hs1"]
    slices = {"X": f"chrX:{hi1+1}-{lo2-1},chrX:{hi2+1}-",
              "XY": f"chrX:{lo1}-{hi1},chrX:{lo2}-{hi2}"}
    tasks = []
    for version in VERSIONS if a.panel == "all" else [a.panel]:
        src = base / "raw" / (PREFIX + version + ".bcf.gz")
        idx = Path(str(src) + ".csi")
        for path in (src, idx):
            if not path.is_file() or Path(str(path) + ".aria2").exists():
                p.error(f"Missing or incomplete: {path}")
        names = bcf("query", "-l", src).splitlines()
        if len(names) != int(version.split(".")[-1]) or len(set(names)) != len(names):
            p.error(f"Unexpected samples for {version}")
        counts = {f[0]: int(f[2]) for line in bcf("index", "-s", src).splitlines()
                  if len(f := line.split()) >= 3 and f[2].isdigit() and int(f[2]) > 0}
        if not counts:
            p.error(f"No positive chromosome counts in the index of {src.name}")
        folder = base / "vcf"
        if version != VERSIONS[0]:
            folder /= version
        for c in chrs:
            ch = "chr" + c
            physical = "chrX" if c == "XY" else ch
            if physical not in counts:
                print(f"SKIP {ch}: absent from {src.name}")
                continue
            if c in slices:
                with pysam.VariantFile(src, index_filename=str(idx)) as source:
                    ranges = ((lo1, hi1), (lo2, hi2)) if c == "XY" else ((hi1+1, lo2-1), (hi2+1, None))
                    if not any(any(r.pos >= lo for r in source.fetch(physical, lo-1, hi)) for lo, hi in ranges):
                        print(f"SKIP {ch}: no records in requested intervals in {src.name}")
                        continue
            task = [version, str(src), ch, counts[physical],
                    str(folder / (ch + ".vcf.bgz")), [fingerprint(src), fingerprint(idx)]]
            if c in slices:
                task.append(slices[c])
            tasks.append(task)
    if not tasks:
        print("No matching chromosomes. No submission.")
        return
    plans = work / "jobs"
    plans.mkdir(parents=True, exist_ok=True)
    if a.submit == "local":
        for task in tasks:
            worker(task, work, a.threads)
        return
    payload = json.dumps(dict(tasks=tasks, threads=a.threads))
    manifest = plans / (hashlib.sha256(payload.encode()).hexdigest() + ".json")
    with tempfile.NamedTemporaryFile(dir=plans, mode="w", delete=False) as f:
        f.write(payload)
    os.replace(f.name, manifest)
    q, slots = cpu_slots(a.queue, a.threads, 16, 24)
    cmd = ["env", "IMP_ENV="+os.environ["IMP_ENV"], "bash", str(HERE / "0.split_CHM.sh"), "worker", str(manifest)]
    receipt = sp.check_output(["bsub", "-q", q, "-W", "24:00", "-n", str(slots),
            "-R", "span[hosts=1] rusage[mem=16GB/host]", "-J", f"ygb.split[{1}-{len(tasks)}]%{a.jobs}",
            "-o", str(plans / "%J.%I.out"), "-e", str(plans / "%J.%I.err"), shlex.join(cmd)], text=True)
    print(receipt.strip(), flush=True)
    if a.wait:
        job = re.search(r"Job <(\d+)>", receipt)
        if not job:
            raise RuntimeError(f"Cannot read bsub receipt: {receipt}")
        sp.run(["bwait", "-w", f"ended({job[1]})"], check=True)
        for t in tasks:
            dest = Path(t[4])
            qc = work / t[0] / t[2] / "complete.json"
            if not qc.exists() or json.loads(qc.read_text()) != [fingerprint(dest), fingerprint(Path(str(dest)+".csi"))]:
                raise RuntimeError(f"Split did not finish: {dest}; see {plans}")


if __name__ == "__main__":
    main()
