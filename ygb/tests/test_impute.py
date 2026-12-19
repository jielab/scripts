"""Synthetic integration tests. No impute5, PLINK executable or private data required."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pgenlib
import pysam

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "f"))
import imputation as imp
from impute_order import OrderedBatch, write_order


def header(ids, tag, chrom="chr1"):
    h = pysam.VariantHeader()
    h.contigs.add(chrom, length=200000000)
    for k, n, t in [("GT", 1, "String"), (tag, ".", "Float"), ("DS", 1, "Float")]:
        h.formats.add(k, n, t, "test")
    if tag == "AP":
        h.info.add("INFO", 1, "Float", "test")
    for s in ids:
        h.add_sample(s)
    return h


def bcf(path, ids, calls, tag="AP", chrom="chr1", start=10, haploid=False):
    h = header(ids, tag, chrom)
    with pysam.VariantFile(path, "wb", header=h) as dst:
        for i, row in enumerate(calls):
            pos = start + 10 * i
            r = h.new_record(contig=chrom, start=pos - 1, alleles=("A", "C"), id=f"{pos}@rs{i}")
            if tag == "AP":
                r.info["INFO"] = 0.85
            for sid, g in zip(ids, row, strict=True):
                sample = r.samples[sid]
                sample["GT"] = (
                    ((None,) if haploid else (None, None))
                    if g < 0
                    else ((g // 2,) if haploid else [(0, 0), (1, 0), (1, 1)][g])
                )
                sample.phased = True
                sample["DS"] = None if g < 0 else float(g / (2 if haploid else 1))
                sample[tag] = (
                    ((None,) if haploid else (None, None))
                    if g < 0
                    else ((g / 2.0,) if haploid else [(0.05, 0.05), (0.92, 0.08), (0.95, 0.95)][g])
                )
            dst.write(r)
    imp.index(path)


def pfile(prefix, ids, calls, sites):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.with_suffix(".psam").write_text("#FID IID SEX\n" + "".join(f"0 {s} 2\n" for s in ids))
    prefix.with_suffix(".pvar").write_text(
        "#CHROM POS ID REF ALT\n"
        + "".join(f"{ch} {pos} x{i} {a} {b}\n" for i, (ch, pos, a, b) in enumerate(sites))
    )
    with pgenlib.PgenWriter(
        os.fsencode(prefix.with_suffix(".pgen")), len(ids), variant_ct=len(sites), dosage_present=True
    ) as w:
        for row in calls:
            w.append_dosages(np.array(row, dtype="f4"))


def fixture(root):
    base = root / "work/chr1"
    ready = base / "1/prepared"
    ready.mkdir(parents=True)
    out = root / "imp1"
    out.mkdir()
    ids = list("ABCDEF")
    labels = ["s1", "s3", "s4", "s5", "s6", "s7"]
    calls = [
        [0, 0, 0, 0, 1, 2],
        [0, 1, 2, 0, 1, 0],
        [0, 0, 0, 1, 1, 2],
        [1, 2, 0, 1, 2, 0],
        [0, 0, 0, 0, 0, 0],
        [2, 2, 2, 2, 2, 2],
        [1, 0, -9, 2, 1, 1],
    ]
    for f, names in [("release", ids), ("cohort", labels)]:
        (base / (f + ".psam")).write_text("#IID SEX\n" + "".join(s + " 2\n" for s in names))
    bcf(ready / "ref.bcf", ["ref"], [[1] for _ in calls])
    (ready / "anchors.pvar").write_text("#CHROM POS ID REF ALT\n1 10 a A C\n")
    (ready / "qc.json").write_text('{"retained_panel":7,"anchors":1}')
    write_order(ready, list(range(10, 80, 10)))
    tasks = []
    for j, (a, b) in enumerate(((0, 2), (2, 6))):
        batch = f"batch{j + 1:03d}.diploid"
        dst = base / "1" / batch
        dst.mkdir()
        imp.write_ids(base / "1" / (batch + ".ids"), labels[a:b])
        bcf(dst / "result.bcf", labels[a:b], [row[a:b] for row in calls])
        (dst / "qc.json").write_text('{"sites":7}')
        tasks.append(["1", batch, "diploid"])
    old = root / "imp/chr1"
    alleles = [
        (-1, "A", "C"),
        (30, "A", "C"),
        (10, "A", "C"),
        (20, "C", "A"),
        (40, "A", "G"),
        (50, "A", "C"),
        (60, "A", "C"),
        (60, "A", "C"),
        (70, "A", "C"),
    ]
    # Old samples are E,B,A,D,C,redacted,other. F is absent.
    rows = [
        [0] * 7,
        [2, 0, 0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 1, 2, 2, 0, 0, 0],
        [0] * 7,
        [0] * 7,
        [2] * 7,
        [2] * 7,
        [1, 0, 1, -9, 2, 0, 0],
    ]
    pfile(old, ["E", "B", "A", "D", "C", "redacted1", "other"], rows, [("1", *v) for v in alleles])
    conf = dict(
        names=["chr1"],
        output=str(out),
        tasks=tasks,
        segments=["1"],
        batch_jobs=[[0], [1]],
        tools={},
        inputs={},
        memory_gb=16,
        threads=8,
        parallel=1,
        queue="33",
        hours=1,
    )
    imp.atomic_json(base / "config.json", conf)
    bcf(out / "chr1.bcf", ids, calls, "HDS")
    shutil.copy(base / "release.psam", out / "chr1.psam")
    (out / "chr1.pvar").write_text(
        "#CHROM POS ID REF ALT\n" + "".join(f"1 {i} . A C\n" for i in range(10, 80, 10))
    )
    return base, conf


class ImputeTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.env = dict(
            os.environ,
            IMP_WORK=str(self.root / "work"),
            IMP_DATA=str(self.root),
            IMP_ENV=os.environ.get("IMP_ENV", sys.prefix),
            IMP_CONC_PYTHON=os.environ.get("IMP_CONC_PYTHON", sys.executable),
        )

    def conc(self, *args, check=True):
        return subprocess.run(
            [
                "bash",
                HERE / "impute.sh",
                "conc",
                "--submit",
                "local",
                "--dir-conc",
                self.root / "imp/chr",
                "--format-conc",
                "pgen",
                *args,
            ],
            env=self.env,
            check=check,
        )

    def test_compare(self):
        base, conf = fixture(self.root)
        self.conc()
        data = json.loads((base / "conc/qc.json").read_text())
        self.assertEqual(data["source"], "batches")
        self.assertEqual(data["segments"]["1"]["matched_samples"], 5)
        self.assertEqual(data["segments"]["1"]["matched_sites"], 5)
        self.assertEqual(data["segments"]["1"]["swapped_sites"], 1)
        self.assertEqual((data["called_pairs"], data["equal_pairs"]), (23, 22))
        self.assertEqual(data["concordance"], 22 / 23)
        self.assertEqual(data["plotted_group"], "imputed_only")
        before = (base / "conc/concordance_by_maf.tsv").read_text()
        for plot in ("concordance_by_maf.png", "info_distribution.png"):
            self.assertEqual((base / "conc" / plot).read_bytes()[:4], b"\x89PNG")
        self.conc("--chr", "1")
        (base / "conc").rename(base / "saved")
        for seg, b, _ in conf["tasks"]:
            (base / seg / b / "result.bcf").unlink()
        self.conc("--chr", "1", "--dir-out", conf["output"])
        after = (base / "conc/concordance_by_maf.tsv").read_text()
        self.assertEqual(before, after)
        data = json.loads((base / "conc/qc.json").read_text())
        self.assertEqual(data["source"], "release")
        self.assertEqual(data["original_info_missing"], 7)
        self.assertEqual(data["called_pairs"], 23)

    def test_integrated(self):
        base, c = fixture(self.root)
        c.update(
            source=str(self.root / "hap"), pilot_samples=0, keep_batches=False,
            output=str(self.root / "automatic"),
            code={f: imp.hashfile(HERE / f) for f in imp.WORKFLOW_FILES},
            conc=dict(prefix=str(self.root / "imp/chr1"), python=self.env["IMP_CONC_PYTHON"], inputs={}),
        )
        imp.freeze_workflow(base, c["code"])
        imp.atomic_json(base / "config.json", c)
        imp.claim(base, c)
        # Keep bcftools merging and PGEN I/O real. Only stand in for the PLINK CLI.
        mock = self.root / "bin"
        mock.mkdir()
        plink = mock / "plink2"
        plink.write_text(r"""#!/usr/bin/env python3
import sys, os, shutil
from pathlib import Path
import numpy as np, pgenlib, pysam
args = sys.argv
out = Path(args[args.index("--out")+1])
assert (Path(os.environ["IMP_WORK"])/"chr1/conc/info_distribution.png").is_file()
shutil.copyfile(args[args.index("--psam")+1],str(out)+".psam")
with pysam.VariantFile(args[args.index("--bcf")+1]) as f:
    records = list(f)
    with pgenlib.PgenWriter(os.fsencode(str(out)+".pgen"), len(f.header.samples), variant_ct=len(records), dosage_present=True) as w, open(str(out)+".pvar","w") as tab:
        print("#CHROM","POS","ID","REF","ALT",sep="\t",file=tab)
        for v in records:
            ds = [s["DS"] if s["DS"] is not None else -9.0 for s in v.samples.values()]
            w.append_dosages(np.array(ds,dtype=np.float32))
            print(1,v.pos,v.id,v.ref,v.alts[0],sep="\t",file=tab)
""")
        plink.chmod(0o755)
        py = Path(self.env["IMP_ENV"]) / "bin/python"
        mock_env = self.root / "test-environment/bin"
        mock_env.mkdir(parents=True)
        (mock_env/"python").symlink_to(py)
        self.env["PATH"] = str(mock) + ":" + str(py.parent) + ":" + self.env["PATH"]
        self.env["IMP_ENV"] = str(mock_env.parent)

        def step(action, i):
            subprocess.run(
                ["bash", base / "workflow/impute.sh", "worker", base, action, str(i)],
                check=True,
                env=dict(self.env, LSB_JOBINDEX="1"),
            )

        step("prepare", 0)
        for i in [1, 0]:
            step("batch", i)
        self.assertFalse(list((base / "1/conc_ref").glob("*.blocks")))
        self.assertFalse((base / "chr1.finished").exists())
        step("finish", 0)
        self.assertTrue(imp.published(base, "chr1"))
        before = imp.stamp(Path(c["output"])/"chr1.bcf")
        step("finish", 0)
        self.assertEqual(before, imp.stamp(Path(c["output"])/"chr1.bcf"))
        qc = json.loads((base / "conc/qc.json").read_text())
        self.assertEqual((qc["called_pairs"], qc["equal_pairs"]), (23, 22))
        self.assertFalse((base / "1/batch001.diploid/result.bcf").exists())
        self.assertTrue((base / "chr1.finished").is_dir())
        with pgenlib.PgenReader(os.fsencode(Path(c["output"])/"chr1.pgen")) as pgen:
            self.assertEqual((pgen.get_raw_sample_ct(),pgen.get_variant_ct()), (6,7))
        (base / "conc/info_distribution.png").unlink()
        with self.assertRaisesRegex(RuntimeError, "Incomplete concordance report"):
            imp.verify_concordance(base, c)

    def test_order(self):
        for limit in (0, 100):
            with self.subTest(limit=limit):
                out = self.root / str(limit)
                out.mkdir()
                (out / "grch38.bcf.fai").write_text("chr1 123456 0 30 31\n")
                write_order(out, [4, 8, 25, 10, 1])
                with OrderedBatch(out, out, out, "chr1", ["A"], dict(threads=8, memory_gb=1)) as stream:
                    stream.limit = limit
                    for j, coords in enumerate(([4, 8, 25], [10, 1])):
                        path = out / f"{j}.bcf"
                        bcf(path, ["A"], [[i % 3] for i in coords])
                        with pysam.VariantFile(path) as ref:
                            rows = list(ref)
                        for r, pos in zip(rows, coords, strict=True):
                            r.id = f"{pos}@."
                        stream.add(path, iter(rows))
                self.assertEqual(imp.index(out / "result.bcf"), 5)
                with pysam.VariantFile(out / "result.bcf") as v:
                    self.assertEqual(v.header.contigs["chr1"].length, 123456)
                    for x, r in zip([1, 4, 8, 10, 25], v, strict=True):
                        self.assertEqual(r.pos, x)
                        self.assertEqual(sum(r.samples["A"]["GT"]), x % 3)
                        self.assertTrue(r.samples["A"].phased)

    def test_merge(self):
        base, c = fixture(self.root)
        d = self.root / "merge"
        d.mkdir()
        files = [base / s / b / "result.bcf" for s, b, _ in c["tasks"]]
        for i, order in enumerate(
            (["s1", "s3", "s4", "s5", "s6", "s7"], ["s7", "s6", "s5", "s4", "s3", "s1"])
        ):
            target = d / f"out{i}.bcf"
            names = list("ABCDEF")[:: (1 if not i else -1)]
            imp.write_ids(d / "ids", names)
            imp.merge_segment(base, c, "1", files, d, order, names, d / "ids", target)
            self.assertEqual(imp.index(target), 7)
            with pysam.VariantFile(target) as v:
                self.assertEqual(list(v.header.samples), names)
                first = next(v)
                self.assertFalse(list(first.info))
                self.assertEqual(first.samples["F"]["GT"], (1, 1))
                self.assertAlmostEqual(first.samples["E"]["HDS"][0], 0.92, places=6)
                self.assertTrue(first.samples["E"].phased)

    def test_input_guards(self):
        from argparse import Namespace

        base, c = fixture(self.root)
        with self.assertRaisesRegex(ValueError, "Preserving comparator"):
            imp.comparison(
                Namespace(dir_conc=self.root / "imp/chr", qc_python=sys.executable), "1", self.root / "imp"
            )
        (base / "grch38.bcf.fai").write_text("chr1 123456 0 30 31\n")
        with self.assertRaisesRegex(ValueError, "Incomplete GRCh38"):
            with OrderedBatch(base, base / "1/prepared", base, "chr1", ["A"], c):
                pass

    def test_sample_and_allele_errors(self):
        base, c = fixture(self.root)
        name = "batch001.diploid"
        # Keep the release data intact. Only damage the synthetic staging files.
        old = base / "1" / name / "result.bcf"
        wrong = self.root / "wrong.bcf"
        bcf(wrong, ["s3", "s1"], [[0, 1] for _ in range(7)])
        wrong.replace(old)
        result = subprocess.run(
            [
                "bash",
                HERE / "impute.sh",
                "conc",
                "--submit",
                "local",
                "--chr",
                "1",
                "--dir-conc",
                self.root / "imp",
            ],
            env=self.env,
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Wrong BCF sample order", result.stderr)
        self.assertFalse((base / "conc/qc.json").exists())

    def test_x_nonpar(self):
        prefix = self.root / "imp/chrX"
        pfile(
            prefix,
            ["B", "C", "A"],
            [[2, 1, 0], [0, 1, 2]],
            [("X", 8000001, "A", "T"), ("X", 8000002, "A", "T")],
        )
        prefix.with_suffix(".psam").write_text("#IID SEX\nB 1\nC 2\nA 1\n")
        output = self.root / "imp1"
        output.mkdir()
        (output / "chrX.psam").write_text("#IID SEX\nA 1\nB 1\nC 2\n")
        (output / "chrX.pvar").write_text("#CHROM POS ID REF ALT\nX 8000001 a A T\nX 8000002 b A T\n")
        h = header(list("ABC"), "HDS", "chrX")
        with pysam.VariantFile(output / "chrX.bcf", "wb", header=h) as f:
            for j in (0, 1):
                r = h.new_record(contig="chrX", start=8000000 + j, alleles=("A", "T"))
                for i, sid in enumerate("ABC"):
                    r.samples[sid]["GT"] = [(j,), (1 - j,), (1, 0)][i]
                    r.samples[sid]["HDS"] = [(float(j),), (float(1 - j),), (0.99, 0.01)][i]
                    r.samples[sid]["DS"] = [float(j), float(1 - j), 1.0][i]
                f.write(r)
        self.conc("--chr", "X", "--dir-out", output)
        qc = json.loads((self.root / "work/chrX/conc/qc.json").read_text())
        self.assertEqual(qc["called_pairs"], 6)
        self.assertEqual(qc["mean_dosage_r2"], 1)
        self.assertEqual(qc["concordance"], 1)


    def test_default_run(self):
        from unittest.mock import patch
        def fake_plan(args, ch, work):
            self.assertEqual(ch, "2")
            self.assertEqual(Path(args.dir_conc), self.root / "38/imp/chr")
            self.assertEqual(args.format_conc, "pgen")
            self.assertEqual(Path(args.dir_out), self.root / "38/imp1")
            self.assertEqual(Path(args.dir_in), self.root / "38/hap")
            return work/"chr2", dict(names=["chr2"], output=str(args.dir_out),
                                     batch_jobs=[[0]], batch=args.batch, conc={"prefix":args.dir_conc})
        with (patch.dict(os.environ, self.env), patch.object(sys,"argv",["impute.sh","run","--chr","2"]),
              patch.object(imp,"gen_plan",side_effect=fake_plan), patch.object(imp,"claim"),
              patch.object(imp,"submit") as submit):
            os.environ.pop("IMP_OUT_DIR",None)
            os.environ.pop("IMP_LOCAL",None)
            imp.main()
            submit.assert_called_once()

    def test_scheduler(self):
        # Exercise real 0f submission code against a local acknowledgement fixture.
        mock = self.root / "bin"
        mock.mkdir()
        bsub = mock / "bsub"
        bsub.write_text("""#!/usr/bin/env bash
set -eu
echo "$*" >> "$JOURNAL"
cat >> "$SCRIPTS"
echo "Job <$((100+$(wc -l < "$JOURNAL")))> is submitted to queue <33>."
""")
        bsub.chmod(0o755)
        from unittest.mock import patch

        with patch.dict(
            os.environ,
            {
                "PATH": str(mock) + ":" + os.environ["PATH"],
                "JOURNAL": str(self.root / "journal"),
                "SCRIPTS": str(self.root / "scripts"),
                "IMP_ENV": self.env["IMP_ENV"],
            },
        ):
            base, c = fixture(self.root)
            c["batch_jobs"] = [[i] for i in range(49)]
            c["parallel"] = 8
            c["conc"] = {"prefix": "chr1"}
            (base / "logs").mkdir()
            self.assertEqual(str(imp.submit(base, c)), "103")
            calls = (self.root / "journal").read_text().splitlines()
            self.assertEqual(len(calls), 3)
            self.assertIn("batch[1-49]%8", calls[1])
            self.assertIn("done(101)", calls[1])
            self.assertIn("finish[1]", calls[2])
            self.assertIn("done(102)", calls[2])
            self.assertIn("finish", (self.root/"scripts").read_text())


if __name__ == "__main__":
    unittest.main()
