"""Export the haplotypes once. Audit the external gen/impute.sh release before reuse."""

import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

from poe import PHASE_CHRS, REF, SEX_CHRS, dump, require, table, write
from release import QC, commit, copy_product

EXT = (".pgen", ".pvar", ".psam")
DEFAULT_BATCH = 100000


def stamp(p):
    st = p.stat()
    require(not p.is_symlink() and p.is_file() and st.st_size, f"Not a complete regular file: {p}")
    return [str(p.resolve()), st.st_size, st.st_mtime_ns]


def file_set(root, c):
    return {ext: stamp(root / ("chr" + c + ext)) for ext in EXT}


def call_path(o, c):
    return o.dir_hap / "poe" / f"chr{c}.call.tsv"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def export_hap(o, c):
    from assoc import write_hap

    hand = o.dir_hap / "poe" / f"chr{c}.json"
    if hand.exists():
        read_hap(o, c)
        return
    sex = c in SEX_CHRS
    if sex:
        eligible = o.dir_hap / "poe/eligible" if o.extend_sex else o.w / "eligible"
        ids = eligible.read_text().split()
    else:
        call = o.w / "phase" / c / "call.tsv"
        rows = table(call)
        require(rows, "No high-confidence PofO for chr" + c)
        ids = [r["eid"] for r in rows]
    require(len(set(ids)) == len(ids), "Duplicate parent calls")
    prefix = "chr" + c
    targets = {(r["pos38"], r["A0"], r["A1"]): r["rsid"] for r in REF if r["chr"] == c}
    with tempfile.TemporaryDirectory(dir=o.w / "phase" / c, prefix="export.") as tmp:
        src = Path(tmp) / prefix
        extra = {}
        if sex:
            from sex_phase import export_sex

            extra = export_sex(o, c, src, ids)
            call = src.with_suffix(".call.tsv")
            transmissions = src.with_suffix(".transmissions.tsv.gz")
            extra["transmissions"] = digest(transmissions)
        else:
            write_hap(o, c, rows, src)
        seen = set()
        with src.with_suffix(".pvar").open() as f:
            for line in f:
                if line.startswith("#"):
                    continue
                _, bp, _, ref, alt = line.split()
                if rs := targets.get((bp, ref, alt)):
                    seen.add(rs)
        # Journal permits a safe retry after interruption during publication.
        journal = o.w / f"chr{c}.pending"
        if journal.exists():
            pending = json.loads(journal.read_text())
            for ext in EXT:
                dest = o.dir_hap / (prefix + ext)
                if dest.exists():
                    require(stamp(dest)[1:] == pending[ext], f"Preserving unrelated file {dest}")
                    dest.unlink()
        for ext in EXT:
            dest = o.dir_hap / (prefix + ext)
            require(not os.path.lexists(dest), f"Preserving existing file {dest}")
        dump(journal, {ext: stamp(src.with_suffix(ext))[1:] for ext in EXT})
        for ext in (".pvar", ".psam", ".pgen"):
            source, dest = src.with_suffix(ext), o.dir_hap / (prefix + ext)
            if source.stat().st_dev == o.dir_hap.stat().st_dev:
                source.rename(dest)
            else:
                copy_product(source, dest)
        report = {
            "files": file_set(o.dir_hap, c),
            "calls": digest(call),
            "n": len(ids),
            **extra,
            "typed": sorted(seen),
            "missing": sorted(set(targets.values()) - seen),
        }
        if sex:
            copy_product(transmissions, hand.with_suffix(".transmissions.tsv.gz"))
        copy_product(call, call_path(o, c))
        dump(hand, report)
        journal.unlink()
    print(prefix, "samples", len(ids), "Table 1 chip matches", len(seen), "/", len(targets))


def read_hap(o, c):
    hand = o.dir_hap / "poe" / f"chr{c}.json"
    manifest = json.loads(hand.read_text())
    require(manifest["files"] == file_set(o.dir_hap, c), "POE haplotypes changed on chr" + c)
    require(manifest["calls"] == digest(call_path(o, c)), "POE orientation changed on chr" + c)
    if c in SEX_CHRS:
        require(
            manifest["transmissions"] == digest(hand.with_suffix(".transmissions.tsv.gz")),
            f"Changed chr{c} transmissions",
        )
    return manifest


def batches(n):
    return (n + DEFAULT_BATCH - 1) // DEFAULT_BATCH


def summaries(o):
    summary = [
        "segment\tsamples\tmale\tfemale\tpedigree_children\tmarkers\thets\tinformative_hets\tmendel_errors"
    ]
    plan = ["chr\tn_samples\tbatches_100000\ttable1_snps\ton_chip\tmissing_on_chip"]
    counts = [0, 0]
    for c in PHASE_CHRS:
        r = read_hap(o, c)
        if c in SEX_CHRS:
            for seg, report in r["segments"].items():
                summary.append(
                    "\t".join(
                        map(
                            str,
                            [
                                seg,
                                r["n"],
                                r["male"],
                                r["female"],
                                r["pedigree_children"],
                                report["markers"],
                                report["hets"],
                                report["informative"],
                                report["mendel_errors"],
                            ],
                        )
                    )
                )
        n = r["n"]
        total = len(r["typed"]) + len(r["missing"])
        counts[0] += batches(n) if total else 0
        counts[1] += batches(n)
        plan.append(f"{c}\t{n}\t{batches(n)}\t{total}\t{len(r['typed'])}\t{','.join(r['missing']) or '.'}")
    write(o.w / "batches.tsv", plan)
    write(o.w / "sex.qc.tsv", summary)
    print("\n".join(plan))
    print("Table 1 batch tasks", counts[0], "total incl. X and XY", counts[1])


def ready(o):
    summaries(o)
    for name in QC + ["sex.qc.tsv"] + (["mt.qc.json"] if o.mt_vcf else []):
        copy_product(o.w / name, o.dir_hap / "poe" / name)
    commit(o)


def verify_input(o, c):
    require(c not in SEX_CHRS, "X/XY require ploidy- and site-specific association models")
    # INFO and GT alone cannot establish that HDS 0 refers to the correct haplotype.
    name = "chr" + c
    r = read_hap(o, c)
    rows = table(call_path(o, c))
    require(len(rows) == r["n"], name + " sample count changed")
    root = o.dir_hap if o.typed_only else o.dir_imp
    prefix = root / name
    if not o.typed_only:
        # The imputation work tree can be discarded after publication.
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "gen/f"))
        try:
            from impute_archive import load
        finally:
            sys.path.pop(0)
        phase = json.loads((o.dir_hap / "RELEASE.json").read_text())
        identity = {"phase_id": phase["id"], "king_id": phase["king_id"]}
        cfg, qc = load(o.dir_imp, name, o.dir_hap, identity)
        for path in r["files"].values():
            require(
                cfg["inputs"].get(path[0]) == path, name + " imputed from a different haplotype release"
            )
        require(qc["samples"] == len(rows), name + " imputed sample count differs from parent calls")
    # imputation.py preserves the source PSAM exactly for non-redacted autosomes.
    with prefix.with_suffix(".psam").open() as f:
        require(
            next(f, "").split() == ["#IID"] and [s.strip() for s in f] == [v["eid"] for v in rows],
            name + " ordered IID list differs from parent calls",
        )
    return prefix, rows


def check_extension(o):
    from release import stats, verify

    phase = verify(o.dir_hap, "phase")
    king = verify(o.dir_king, "king")
    require(
        king["id"] == phase["king_id"]
        and str(o.dir_in) == phase["dir_in"]
        and str(o.dir_hap) == phase["dir_hap"],
        "X/XY extension requires the original KING and phase inputs",
    )
    if o.mt_vcf:
        require(str(o.mt_vcf) == phase["mt_vcf"], "Different prior mtDNA input")
    for c in SEX_CHRS:
        for path, size, stamp_ns in file_set(o.dir_in, c).values():
            if c == "X":
                require(phase["sources"].get(path) == [size, stamp_ns], f"Changed X input: {path}")
    require(stats(o.dir_hap / "poe/eligible")[0] > 0, "Missing eligible cohort")


def extend_release(o):
    """Append only the two missing PFILEs. The previous READY and all autosomes stay valid until commit."""
    import fcntl

    from poe import inputs
    from release import read, sex_products, stats, verify
    from sex_phase import phase_sex

    flag = o.dir_hap / "READY.json"
    with (o.dir_hap / "RELEASE.json").open("rb") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        record = read(flag)
        if record.get("sex_chromosomes") == SEX_CHRS:
            verify(o.dir_hap, "phase")
            return
        check_extension(o)
        spec = read(o.w / "run.json")
        require(
            spec["sources"] == {str(p): stats(p) for p in inputs(o)},
            "Extension inputs changed since submission",
        )
        for c in SEX_CHRS:
            phase_sex(o, c)
            export_hap(o, c)
            require(read_hap(o, c)["source"] == file_set(o.dir_in, c), f"chr{c}: different phase inputs")
        summaries(o)
        copy_product(o.w / "sex.qc.tsv", o.dir_hap / "poe/sex.qc.tsv")
        copy_product(o.w / "batches.tsv", o.dir_hap / "poe/batches.all.tsv")
        verify(o.dir_hap, "phase")
        require(
            spec["sources"] == {str(p): stats(p) for p in inputs(o)},
            "Extension inputs changed during processing",
        )
        for rel in [*sex_products(), "poe/batches.all.tsv"]:
            record["files"][rel] = stats(o.dir_hap / rel)
            require(record["files"][rel][0] > 0, f"Empty product: {rel}")
        record.update(sex_chromosomes=SEX_CHRS, extended=True, extension_code=spec["code"])
        dump(flag, record)
        verify(o.dir_hap, "phase")
        print("Added chrX and chrXY to the verified autosomal release", flag)
