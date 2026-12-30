"""Partition the complete set of unordered sample pairs. Keep all autosomes in every job."""

import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
from copy import copy
from itertools import combinations_with_replacement
from pathlib import Path

from poe import dump, plink, require, run, tool, write

BATCHES = 5
CORES = 24
BLOCKS = tuple(combinations_with_replacement(range(1, BATCHES + 1), 2))


def split(ids):
    q, r = divmod(len(ids), BATCHES)
    require(q >= 10, "Too few samples for 5 KING batches")
    groups = {}
    start = 0
    for i in range(1, BATCHES + 1):
        stop = start + q + (i <= r)
        groups[i] = ids[start:stop]
        start = stop
    return groups


def plan(groups):
    for i, j in BLOCKS:
        a, b = len(groups[i]), len(groups[j])
        yield {
            "batch1": i,
            "batch2": j,
            "n1": a,
            "n2": b,
            "projection": a if i != j else 0,
            "candidate_pairs": a * b if i != j else a * (a - 1) // 2,
        }


def report(path, rows):
    head = list(rows[0])
    write(path, ["\t".join(head)] + ["\t".join(str(r[k]) for k in head) for r in rows])


def groups_from_chip(o):
    from cohort import chip_stamp

    stamp = json.loads((o.w / "chip.ready.json").read_text())
    require(stamp["files"] == chip_stamp(o.dir_king / "chip"), "Chip files changed after preparation")
    with (o.dir_king / "chip.fam").open() as f:
        ids = [line.split()[1] for line in f]
    require(len(ids) == len(set(ids)) == stamp["samples"], "Duplicate or missing chip IDs")
    qc = json.loads((o.w / "king.qc.json").read_text())
    require(
        qc["a1_major"] == 0 and qc["samples"] == len(ids) and qc["variants"] == stamp["variants"],
        "Invalid cohort KING QC",
    )
    return split(ids), stamp["variants"]


def prepare_plan(o):
    groups, _ = groups_from_chip(o)
    root = o.w / "king"
    root.mkdir(exist_ok=True)
    report(root / "batches.tsv", [{"batch": i, "samples": len(g)} for i, g in groups.items()])
    report(root / "plan.tsv", list(plan(groups)))
    for i, group in groups.items():
        write(root / f"batch{i}.keep", (f"{x} {x}" for x in group))
    print("KING batch sizes:", *(len(g) for g in groups.values()), flush=True)


def check_log(log, job, variants):
    a, b = job["n1"], job["n2"]
    n = a + b if job["projection"] else a
    require("KING ends at" in log and "FATAL ERROR" not in log, "Incomplete KING run")
    require(
        f"PLINK pedigrees loaded: {n} samples" in log
        and f"Genotype data consist of {variants} autosome SNPs" in log,
        "KING omitted samples or variants. Inspect the KING log",
    )
    require(
        "--degree 4" in log and "--related" in log and f"--cpus {CORES}" in log, "Unexpected KING options"
    )
    require(f"{CORES} CPU cores are used" in log, "KING did not confirm the requested CPU count")
    if job["projection"]:
        require(
            f"Only pairs between the first {a} and the last {b} individuals are inferred." in log,
            "KING failed to confirm the cross-batch projection. Use KING 2.3.2",
        )
    else:
        require("Only pairs between" not in log, "Unexpected projection in within-batch KING")
    # KING 2.3.2 can return before creating .kin0 if no pairs pass screening.
    # KING 2.3.2 can report a relative count excluding fourth-degree
    # pairs, so the rows in .kin0 take precedence over the log count.
    return (
        "No close relatives are inferred." in log
        or "No cryptic relatedness (up to the 4-degree) is found." in log
    )


def inspect_pairs(path, job, membership, out=None, expected_header=None):
    """The same two IDs cannot pass two different block checks, even in opposite order."""
    seen = set()
    with path.open() as f:
        header = next(f, "").lstrip("#").split()
        keys = ("FID1", "ID1", "FID2", "ID2", "Kinship", "IBS0")
        require(set(keys) <= set(header) and len(set(header)) == len(header), f"Invalid header: {path}")
        require(expected_header is None or header == expected_header, f"Inconsistent header: {path}")
        if out is not None and expected_header is None:
            print(*header, sep="\t", file=out)
        indexes = [header.index(k) for k in keys]
        for num, row in enumerate(f, 2):
            v = row.split()
            require(len(v) == len(header), f"Malformed row {path}:{num}")
            f1, x, f2, y, k, ibs = [v[t] for t in indexes]
            require(
                f1 == x and f2 == y and x != y and math.isfinite(float(k)) and 0 <= float(ibs) <= 1,
                f"Bad KING pair at {path}:{num}",
            )
            require(
                sorted((membership.get(x, 0), membership.get(y, 0))) == [job["batch1"], job["batch2"]],
                f"Wrong KING batch at {path}:{num}",
            )
            pair = (x, y) if x < y else (y, x)
            require(pair not in seen, f"Duplicate KING pair at {path}:{num}")
            seen.add(pair)
            if out is not None:
                print(*v, sep="\t", file=out)
    return header, len(seen)


def checksum(path):
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
        return digest.hexdigest()


def compare(o, i, j):
    i, j = int(i), int(j)
    groups, variants = groups_from_chip(o)
    job = next(p for p in plan(groups) if (p["batch1"], p["batch2"]) == (i, j))
    ids = groups[i] + (groups[j] if i != j else [])
    root = o.w / "king"
    label = f"{i}.{j}"
    local = copy(o)
    local.threads, local.memory_gb = CORES, o.king_memory_gb
    scratch = os.environ.get("POE_KING_TMPDIR") or root
    with tempfile.TemporaryDirectory(dir=scratch, prefix=f"king.{label}.") as directory:
        temp = Path(directory).resolve()
        local.w = temp
        target = temp / "subset"
        keep = temp / "keep"
        write(keep, (f"{x} {x}" for x in ids))
        # Normalize once at cohort level. Recomputing major alleles on a subset
        # changes HomIBS0. Keep all markers, including A/T and C/G SNPs.
        plink(
            local,
            target,
            "--bfile",
            o.dir_king / "chip",
            "--keep",
            keep,
            "--indiv-sort",
            "file",
            keep,
            "--make-bed",
        )
        with target.with_suffix(".fam").open() as f:
            require([v.split()[:2] for v in f] == [[x, x] for x in ids], "KING FAM order mismatch")
        require(
            checksum(target.with_suffix(".bim")) == checksum(o.dir_king / "chip.bim"),
            "PLINK changed the marker list or allele orientation for this subset",
        )
        with target.with_suffix(".bed").open("rb") as bed:
            require(
                bed.read(3) == b"\x6c\x1b\x01"
                and os.fstat(bed.fileno()).st_size == 3 + variants * ((len(ids) + 3) // 4),
                "Invalid KING subset BED",
            )
        cmd = [
            tool("KING"),
            "-b",
            target.with_suffix(".bed"),
            "--related",
            "--degree",
            4,
            "--cpus",
            CORES,
            "--prefix",
            temp / "king",
        ]
        if job["projection"]:
            cmd.extend(["--projection", job["projection"]])
        logfile = root / f"{label}.log"
        print("KING progress:", logfile, flush=True)
        with logfile.open("w") as log:
            run(
                *cmd,
                env={**os.environ, "OMP_NUM_THREADS": str(CORES)},
                cwd=temp,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        text = logfile.read_text(errors="replace")
        empty_ok = check_log(text, job, variants)
        raw = temp / "king.kin0"
        artifact = root / f"{label}.kin0"
        # Copy and rename on the destination filesystem, even for node-local scratch.
        tmp = root / f"{label}.kin0.tmp"
        if raw.is_file() and raw.stat().st_size:
            shutil.copyfile(raw, tmp)
            _, rows = inspect_pairs(tmp, job, {x: b for b in {i, j} for x in groups[b]})
        else:
            require("No close relatives are inferred." in text, f"Missing .kin0 file. Inspect {logfile}")
            tmp.write_bytes(b"")
            rows = 0
        require(rows or empty_ok, f"No validated KING output. Inspect {logfile}")
        tmp.replace(artifact)
        result = dict(job, variants=variants, bim_matches_chip=True, rows=rows, digest=checksum(artifact))
        dump(root / f"{label}.json", result)
        print("Verified", label, rows, "KING rows", flush=True)


def merge(o):
    groups, variants = groups_from_chip(o)
    membership = {x: i for i, ids in groups.items() for x in ids}
    n = len(membership)
    expected = n * (n - 1) // 2
    root = o.w / "king"
    target = o.w / "king.kin0"
    tmp = o.w / "king.kin0.tmp"
    results = []
    header = None
    with tmp.open("w") as out:
        for job in plan(groups):
            label = f"{job['batch1']}.{job['batch2']}"
            data = root / f"{label}.kin0"
            record = json.loads((root / f"{label}.json").read_text())
            require(
                all(record[k] == v for k, v in job.items())
                and record["variants"] == variants
                and record["bim_matches_chip"] is True
                and record["digest"] == checksum(data),
                f"Wrong or changed KING result: {label}",
            )
            empty_ok = check_log((root / f"{label}.log").read_text(errors="replace"), job, variants)
            rows = 0
            if data.stat().st_size:
                header, rows = inspect_pairs(data, job, membership, out, header)
            require(rows == record["rows"] and (rows or empty_ok), f"Incomplete KING result: {label}")
            results.append(dict(job, variants=variants, bim_matches_chip=True, rows=rows))
    require(
        len(results) == 15 and sum(r["candidate_pairs"] for r in results) == expected,
        "Invalid KING pair partition",
    )
    require(header and sum(r["rows"] for r in results), "No KING relatives across the full cohort")
    report(root / "jobs.tsv", results)
    tmp.replace(target)
    print("KING candidate pairs:", expected, "reported pairs:", sum(r["rows"] for r in results))
    return target
