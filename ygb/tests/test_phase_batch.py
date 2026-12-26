"""Offline regression checks. Synthetic genotypes only; SHAPEIT is simulated."""

import contextlib
import csv
import gzip
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pgenlib as pg

F = Path(__file__).resolve().parents[1] / "f"
sys.path.insert(0, str(F))
import phase
import phase_data as batch
from phase_data import Samples, Typed, LENGTH

# Each row has 159 fields, with duplicate, unused PC headings like the source.
N = 1000
idx = np.arange(N)
batchcode = np.where(idx < 100, -1, np.where(idx < 150, 1, 2))
batchcode[-3:] = 0
g = (idx % 3).astype(np.int8)
g[-1] = 0


def manifest(folder, markers):
    qc = folder / "ygb_snp_qc.txt"
    with qc.open("w") as out:
        fields = [
            "rs_id",
            "affymetrix_snp_id",
            "affymetrix_probeset_id",
            "chromosome",
            "position",
            "allele1_ref",
            "allele2_alt",
            "strand",
            "array",
        ]
        fields += [x + "_qc" for x in batch.BATCHES[1:]]
        fields += ["in_HetMiss", "in_Relatedness", "in_PCA"] + ["PC9_loading"] * 40 + ["in_Phasing_Input"]
        assert len(fields) == 159
        print(*fields, file=out)
        for name, lab, bp, ref, alt, array, flag, bad in markers:
            flags = [int(i not in bad) for i in range(1, 107)]
            print(
                name,
                "Affx-" + name,
                "AX-" + name,
                lab,
                bp,
                ref,
                alt,
                "+",
                array,
                *flags,
                0,
                0,
                0,
                *(["NA"] * 40),
                flag,
                file=out,
            )
    return qc


def prep(d, lab, markers, gps):
    old = d / "37/typ" / ("chr" + lab + ".pvar")
    prefix = d / "38/typ" / ("chr" + lab)
    old.parent.mkdir(exist_ok=True, parents=True)
    prefix.parent.mkdir(exist_ok=True, parents=True)
    hdr = "#CHROM\tPOS\tID\tREF\tALT\n"
    with old.open("w") as o, prefix.with_suffix(".pvar").open("w") as f:
        o.write(hdr)
        f.write(hdr)
        for name, _, pos, ref, alt, *_ in markers:
            bp = batch.APOE[name][1] if name in batch.APOE else pos
            print(lab, pos, name, ref, alt, sep="\t", file=o)
            print(lab, bp, name, ref, alt, sep="\t", file=f)
    prefix.with_suffix(".psam").write_text(
        "#IID SEX\n" + "".join(f"S{i} {1 + i % 2}\n" for i in idx) + "redacted 0\n"
    )
    with pg.PgenWriter(os.fsencode(prefix.with_suffix(".pgen")), N + 1, variant_ct=len(gps)) as w:
        for r in gps:
            w.append_biallelic(np.r_[r, np.int8(-9)].astype(np.int8))
    return prefix


def run(d):
    b = d / "ygb.batch.tsv"
    b.write_text(
        "eid\tp22000\n" + "".join(f"S{i}\t{batchcode[i] or 'NA'}\n" for i in idx[::-1]) + "extra\tNA\n"
    )
    markers = [
        ("first", "19", 22, "A", "C", 2, 1, []),
        ("second", "19", 32, "A", "C", 0, 1, []),
        ("extra", "19", 40, "A", "C", 1, 0, []),
        ("high", "19", 45, "A", "C", 2, 1, []),
        ("small", "19", 48, "A", "C", 0, 1, []),
        ("onebad", "19", 51, "A", "C", 2, 1, [1]),
        ("rs429358", "19", 45411941, "T", "C", 1, 1, [1]),
        ("rs7412", "19", 45412079, "C", "T", 1, 0, []),
    ]
    a = g.copy()
    a[:100] = -9
    high = g.copy()
    high[:6] = -9
    few = g.copy()
    few[100:] = -9
    e4 = a.copy()
    e4[100:151] = -9
    prep(d, "19", markers, [g, g, a, high, few, g, e4, a])
    qc = manifest(d, markers)
    out2 = d / "38/hap.2"
    old = d / "38/hap"
    old.mkdir()
    (old / ".ygb_phase.json").write_text('{"work":"old"}')
    (old / "prior").write_text("kept")
    toolroot = d / "tools"
    tool = toolroot / "shapeit/bin/SHAPEIT5_phase_common"
    tool.parent.mkdir(parents=True)
    # This stand-in only tests the BCF contract and error guards. No phasing accuracy is estimated.
    tool.write_text(
        "#!"
        + sys.executable
        + """
import sys,pysam
def arg(x): return sys.argv[sys.argv.index(x)+1]
with pysam.VariantFile(arg("--input")) as src, pysam.VariantFile(arg("--output"),"wb",header=src.header) as out:
    for rec in src:
        for s in rec.samples.values():
            if None in s["GT"]: s["GT"]=(0,0)
            s.phased=True
        out.write(rec)
"""
    )
    tool.chmod(0o700)
    py = toolroot / "py/bin/python"
    py.parent.mkdir(parents=True)
    py.symlink_to(sys.executable)
    m = toolroot / "maps/chr19.b38.gmap.gz"
    m.parent.mkdir()
    m.write_bytes(b"fixture")
    n = LENGTH["19"]
    fa = d / "ref.fa"
    with fa.open("wb") as f:
        f.write(b">19\n" + b"A" * n + b"\n")
        for _, pos, ref, _ in batch.APOE.values():
            f.seek(4 + pos - 1)
            f.write(ref.encode())
    Path(str(fa) + ".fai").write_text(f"19\t{n}\t4\t{n}\t{n + 1}\n")

    def cli(action, *more, batch_mode=True):
        argv = [
            "phase.sh",
            *([action] if action else []),
            "--chr",
            "19",
            *(["--miss-filter", "2"] if batch_mode else []),
            "--ref-fasta",
            str(fa),
            "--dir-in",
            str(d / "38/typ"),
            "--dir-37",
            str(d / "37/typ"),
            "--dir-out",
            str(out2),
            "--dir-work",
            str(d / "work"),
            "--batch-file",
            str(b),
            "--snp-qc",
            str(qc),
            "--submit",
            "local",
            "--threads",
            "1",
            *more,
        ]
        with (
            patch.object(sys, "argv", argv),
            patch.object(phase, "SOFTWARE", toolroot),
            patch.dict(phase.PHASE_MAPS, {m.name: phase.sha(m)}),
        ):
            with contextlib.redirect_stdout(io.StringIO()) as capture:
                phase.main()
        return capture.getvalue()

    # Both pooled modes must work even with no 37/typ or Field 22000 / SNP QC files.
    for path in (qc, b, d / "37"):
        path.rename(path.with_name(path.name + ".hidden"))
    for label, opts, expected in [
        ("none", [], 8),
        ("cut", ["--miss-filter", "0.05"], 4),
    ]:
        folder = d / label
        paths = ["--dir-work", str(folder / "work"), "--dir-out", str(folder / "results")]

        def pooled(action, *args):
            return cli(action, *paths, *opts, *args, batch_mode=False)

        preview = pooled("check")
        assert ("rs429358\tkept" if label == "none" else "rs429358\thigh_missing") in preview
        pooled(None)
        plan = phase.read(folder / "work/chr19/plan.json")
        assert not set(plan).intersection({"pvar37", "batch_file", "snp_qc"})
        metrics = phase.read(folder / "work/chr19/qc.json")
        assert metrics["miss_filter"] == (1.0 if label == "none" else 0.05)
        assert metrics["markers_and_calls"]["output_variants"] == expected
        assert metrics["markers_and_calls"]["kept_missing_gt_80pct"] == (1 if label == "none" else 0)
        assert "DONE" in pooled("run")
        if label == "none":
            assert "DONE" in pooled("run", "--miss-filter", "1")
        assert not (folder / "work/chr19/apoe.batches.tsv").exists()
    for path in (qc, b, d / "37"):
        path.with_name(path.name + ".hidden").rename(path)
    for called, reason in [(950, ""), (949, "high_missing"), (0, "all_missing")]:
        v = batch.Site(0, "19", 22, "test", "A", "C", called=called, mac=1)
        assert batch.site_status({"miss_filter": 0.05, "mac": 1}, v, 1000, False, "") == reason
    for invalid in ("-1", "1.1", "3", "nan", "inf"):
        with contextlib.redirect_stderr(io.StringIO()):
            try:
                cli("check", "--miss-filter", invalid, batch_mode=False)
            except SystemExit as e:
                assert e.code == 2
            else:
                raise AssertionError(f"Invalid missing-rate option accepted: {invalid}")
    assert "rs429358\tkept" in cli("check")
    cli("prepare")
    assert (old / "prior").is_file()
    folder = d / "work/chr19"
    c = phase.read(folder / "plan.json")
    assert Path(c["out"]) == out2
    cli(None)
    assert "DONE" in cli("run")
    assert (old / "prior").is_file()
    assert len((out2 / "chr19.psam").read_text().splitlines()) == 1002
    stats = json.loads((folder / "qc.json").read_text())
    assert stats["samples"]["batch_unknown"] == 3
    assert stats["markers_and_calls"]["masked_qc0_calls"] == 50
    with gzip.open(folder / "sites.tsv.gz", "rt") as f:
        rows = {v["ID"]: v for v in csv.DictReader(f, delimiter="\t")}
    assert rows["rs429358"]["A_DEN"] == "847" and rows["rs429358"]["A_CALL"] == "846"
    assert rows["rs7412"]["B_DEN"] == "0"
    assert rows["rs7412"]["STATUS"] == rows["rs429358"]["STATUS"] == "kept"
    assert rows["first"]["UNKNOWN_CALL"] == "3"
    assert rows["second"]["ARRAY_CONFLICT"] == "1"
    assert rows["extra"]["STATUS"] == "outside_core"
    assert rows["high"]["STATUS"] == "high_chip_missing"
    assert rows["small"]["STATUS"] == "low_observed"
    assert rows["onebad"]["MASKED_QC0"] == "50"
    assert (folder / "apoe.batches.tsv").read_text().count("\n") == 215
    # Ensure an originally nonmissing but failed-batch GT really was masked in the emitted BCF.
    vlist = [line.split()[2] for line in (out2 / "chr19.pvar").read_text().splitlines() if line[0] != "#"]
    with pg.PgenReader(os.fsencode(out2 / "chr19.pgen")) as reader:
        arr = np.empty(N + 1, dtype=np.int8)
        reader.read(vlist.index("onebad"), arr)
        assert not arr[100:150].any() and arr[-1] == -9 and np.array_equal(arr[:100], g[:100])
    # Deliberately shuffle the reference, remove one person, change one double-het phase.
    other = d / "38/hap.LIFT"
    other.mkdir()
    base = other / "chr19"
    order = np.arange(N - 1, dtype=np.intp)[::-1]
    base.with_suffix(".psam").write_text("#IID SEX\n" + "".join(f"S{i} 2\n" for i in order))
    with (
        base.with_suffix(".pvar").open("w") as f,
        pg.PgenWriter(
            os.fsencode(base.with_suffix(".pgen")), N - 1, variant_ct=2, hardcall_phase_present=True
        ) as w,
    ):
        print("#CHROM", "POS", "ID", "REF", "ALT", sep="\t", file=f)
        for key, gt in (("rs429358", e4), ("rs7412", a)):
            _, pos, r, alt = batch.APOE[key]
            print("19", pos, key, r, alt, sep="\t", file=f)
            y = np.maximum(gt[order], 0)
            pairs = np.stack([y // 2, (y + 1) // 2], axis=1).astype(np.int32)
            if key == "rs7412":
                pairs[order == 151] = [1, 0]
            w.append_alleles(pairs.ravel(), all_phased=True)
    result = cli("audit", "--dir-lift", str(other))
    pooled_result = cli(
        "audit",
        "--dir-work",
        str(d / "none/work"),
        "--dir-out",
        str(d / "none/results"),
        "--dir-lift",
        str(other),
        batch_mode=False,
    )
    assert "rs429358\tfilled\t151\t151\t0\t1.0000000" in pooled_result
    assert "double_het_both_typed" in result
    assert "rs429358\tfilled_Axiom_qc0\t50\t50\t0\t1.0000000" in result
    assert "rs429358\ttyped_unknown\t3\t2\t0\t1.0000000" in result
    assert next(x for x in result.splitlines() if "double_het_both_typed" in x).split("\t")[4] == "1"
    assert "DONE" in cli("run")
    # Changing the panel must not mix previous and new results.
    try:
        cli("run", "--panel", "extended")
    except ValueError as e:
        assert "another input" in str(e)
    else:
        raise AssertionError("mixed panels")
    assert (old / "prior").read_text() == "kept"
    assert not (d / "38/hap.PHASE").exists()
    assert "DONE" in cli(None)

    def assess(cfg):
        folder = d / "probe"
        folder.mkdir(exist_ok=True)
        s = Samples(cfg)
        t = Typed(cfg, s)
        with contextlib.redirect_stdout(io.StringIO()):
            batch.attach(cfg, t)
            t.sample_qc(cfg, folder)
            t.marker_qc(cfg, folder)
        return t

    assert "extra" in {x.name for x in assess(dict(c, panel="extended")).groups["19"]}
    c["mind"] = 0.05
    assert assess(c).samples.counts["eligible"] == N - 1
    malformed = d / "mismatch"
    malformed.write_text("eid p22000\nunknown 1\n")
    try:
        Samples(dict(c, batch_file=str(malformed), inputs={str(malformed): phase.stamp(malformed)}))
    except ValueError as e:
        assert "Field 22000" in str(e)
    else:
        raise AssertionError("accepted wrong ID system")
    for lab, code, loc in [
        ("X", "23", [3000001, 3000012]),
        ("XY", "25", [10002, 10005, 155702313, 155702317]),
    ]:
        xmark = [(f"v{i}", code, p, "A", "C", 2, 0, []) for i, p in enumerate(loc)]
        calls = g.copy()
        if lab == "X":
            calls[::2] = 2
        path = prep(d, lab, xmark, [calls] * len(loc))
        manifest(d, xmark)
        cfg = dict(
            c,
            chrom=lab,
            src=str(path),
            pvar37=str(d / f"37/typ/chr{lab}.pvar"),
            segments=["X"] if lab == "X" else ["PAR1", "PAR2"],
            mind=1.0,
        )
        assert all(len(seg) == 2 for seg in assess(cfg).groups.values())
    try:
        phase.verify(c)
    except RuntimeError as e:
        assert "changed" in str(e)
    else:
        raise AssertionError("did not catch changed marker QC")
    print(
        "PASS: no cutoff, pooled cutoff, batch QC, APOE, X/PAR, PGEN-BCF round trip, direct output, repeat and stale input"
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp))
