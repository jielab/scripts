"""Synthetic integration tests. No impute5, PLINK executable or private data required."""

import gzip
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
from impute_info import OrderedBatch, write_order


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
            vid = f"{chrom}:{pos}:A:C" if path.name == "result.bcf" else f"{pos}@rs{i}"
            r = h.new_record(contig=chrom, start=pos - 1, alleles=("A", "C"), id=vid)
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
    (ready / "anchors.pvar").write_text("#CHROM POS ID REF ALT\n1 10 a A C\n1 20 b A C\n")
    (ready / "anchors.pgen").write_bytes(b"fixture")
    shutil.copy(base / "cohort.psam", ready / "anchors.psam")
    shutil.copy(base / "cohort.psam", base / "source.psam")
    (base / "grch38.bcf.fai").write_text("chr1\t100\t6\t100\t101\n")
    (ready / "windows.json").write_text("[[1, 100, 1, 100]]")
    (ready / "qc.json").write_text('{"retained_panel":7,"anchors":2,"verified_anchors":2}')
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
    fasta = root / "grch38.fa"
    fasta.write_text(">chr1\n" + "A" * 100 + "\n")
    pysam.faidx(str(fasta))
    conf = dict(
        fasta=str(fasta),
        names=["chr1"],
        output=str(out),
        tasks=tasks,
        segments=["1"],
        batch_jobs=[[0], [1]],
        tools={},
        inputs={},
        memory_gb=16,
        threads=8,
        queue="33",
        hours=1,
    )
    imp.atomic_json(base / "config.json", conf)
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
        )

    def test_ref_checks(self):
        p = self.root / "anchors.pvar"
        p.write_text("#CHROM POS ID REF ALT\n1 11 v2 A C\n1 19 v1 T G\n")
        keys, native = ["v1", "v2"], {0: (19, "T"), 1: (11, "A")}
        rows = [("G", "T"), ("A", "C")]
        self.assertEqual(imp.check_anchor_pvar(p, "1", keys, native, rows), 1)
        p.write_text(p.read_text().replace("T G", "G T"))
        with self.assertRaisesRegex(ValueError, "differs from panel"):
            imp.check_anchor_pvar(p, "1", keys, native, rows)
        site = ["PAR1", "2", "chrX:2:AC:A", "AC", "A"]
        imp.check_release_site(site, "chrX", b"TACG")
        with self.assertRaisesRegex(ValueError, "BCF ID"):
            imp.check_release_site([*site[:3], "A", "AC"], "chrX", b"TACG")
        with self.assertRaisesRegex(ValueError, "GRCh38"):
            imp.check_release_site(site, "chrX", b"TAGG")

    def test_target_bcf(self):
        p, v = self.root / "anchors.pvar", self.root / "target.bcf"
        p.write_text("#CHROM POS ID REF ALT\n1 10 10@rs0 A C\n")
        bcf(v, ["A", "B"], [[1, 2]])
        imp.check_batch_anchors(p, v, "chr1", "diploid")
        with self.assertRaisesRegex(ValueError, "ploidy"):
            imp.check_batch_anchors(p, v, "chr1", "male")
        p.write_text(p.read_text().replace("A C", "C A"))
        with self.assertRaisesRegex(ValueError, "differs from PVAR"):
            imp.check_batch_anchors(p, v, "chr1", "diploid")
        p.write_text("#CHROM POS ID REF ALT\nX 10 10@rs0 A C\n")
        bcf(v, ["A", "B"], [[0, 2]], chrom="chrX", haploid=True)
        imp.check_batch_anchors(p, v, "chrX", "male")
        with self.assertRaisesRegex(ValueError, "ploidy"):
            imp.check_batch_anchors(p, v, "chrX", "diploid")

    def test_integrated(self):
        base, c = fixture(self.root)
        c.update(
            source=str(self.root / "hap"), pilot_samples=0, keep_batches=False,
            sample_counts=dict(source=6, redacted=0, eligible=6, selected=6),
            output=str(self.root / "automatic"),
            code={f: imp.hashfile(imp.workflow_source(f)) for f in imp.WORKFLOW_FILES},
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
shutil.copyfile(args[args.index("--psam")+1],str(out)+".psam")
with pysam.VariantFile(args[args.index("--bcf")+1]) as f:
    records = list(f)
    with pgenlib.PgenWriter(os.fsencode(str(out)+".pgen"), len(f.header.samples), variant_ct=len(records), dosage_present=True) as w, open(str(out)+".pvar","w") as tab:
        print("#CHROM","POS","ID","REF","ALT","INFO",sep="\t",file=tab)
        for v in records:
            ds = [s["DS"] if s["DS"] is not None else -9.0 for s in v.samples.values()]
            w.append_dosages(np.array(ds,dtype=np.float32))
            print(1,v.pos,v.id,v.ref,v.alts[0],str(v).split("\t")[7],sep="\t",file=tab)
""")
        plink.chmod(0o755)
        py = Path(self.env["IMP_ENV"]) / "bin/python"
        mock_env = self.root / "test-environment/bin"
        mock_env.mkdir(parents=True)
        (mock_env/"python").symlink_to(py)
        self.env["PATH"] = str(mock) + ":" + str(py.parent) + ":" + self.env["PATH"]
        self.env["IMP_ENV"] = str(mock_env.parent)

        def step(action):
            subprocess.run(
                ["bash", base / imp.SNAPSHOT / "impute.sh", "worker", base, action,
                 *(["1"] if action == "impute" else [])],
                check=True,
                env=dict(self.env, LSB_JOBINDEX="1"),
            )

        step("prepare")
        self.assertEqual(set(imp.checkpoints(base, c)), {"prepare", "impute", "merge"})
        self.assertTrue(all(imp.checkpoints(base, c)["prepare"]))
        step("impute")
        self.assertFalse((base / "chr1.finished").exists())
        step("merge")
        self.assertTrue(imp.published(base, "chr1"))
        before = imp.stamp(Path(c["output"])/"chr1.bcf")
        step("merge")
        self.assertEqual(before, imp.stamp(Path(c["output"])/"chr1.bcf"))
        qc = json.loads((base / "chr1.finished/qc.json").read_text())
        self.assertEqual(qc["samples"], 6)
        self.assertEqual(qc["variants"], qc["verified_ref_alt"])
        self.assertEqual(qc["verified_info_rows"], 7)
        self.assertEqual(qc["native_info_columns"], ["batch001.diploid","batch002.diploid"])
        with gzip.open(Path(c["output"])/"chr1.info.tsv.gz", "rt") as handle:
            rows = [r.split() for r in handle]
        self.assertEqual(len(rows), 8)
        self.assertEqual(rows[0][8:], ["IMP5_batch001.diploid","IMP5_batch002.diploid"])
        self.assertEqual(rows[-1][7], "10")
        self.assertIn("IMP5_BATCH=", (Path(c["output"])/"chr1.pvar").read_text())
        self.assertFalse((base / "1/batch001.diploid/result.bcf").exists())
        self.assertTrue((base / "chr1.finished").is_dir())
        with pgenlib.PgenReader(os.fsencode(Path(c["output"])/"chr1.pgen")) as pgen:
            self.assertEqual((pgen.get_raw_sample_ct(),pgen.get_variant_ct()), (6,7))
        shutil.rmtree(c["output"])
        self.assertFalse(imp.published(base, "chr1"))
        self.assertTrue(all(imp.checkpoints(base, c)["impute"]))
        imp.claim(base, c)
        step("merge")
        self.assertTrue(imp.published(base, "chr1"))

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
                self.assertEqual(len(first.info["IMP5_BATCH"]), 2)
                for val in first.info["IMP5_BATCH"]:
                    self.assertAlmostEqual(val, .85, places=6)
                self.assertEqual(first.info["NHAP"],12)
                self.assertAlmostEqual(first.info["AF"][0],.275,places=6)
                self.assertAlmostEqual(first.info["INFO"],.739937305,places=6)
                self.assertEqual(first.samples["F"]["GT"], (1, 1))
                self.assertAlmostEqual(first.samples["E"]["HDS"][0], 0.92, places=6)
                self.assertTrue(first.samples["E"].phased)

    def test_input_guards(self):
        base, c = fixture(self.root)
        self.assertTrue(all(imp.checkpoints(base,c)["prepare"]))
        ready = base / "1/prepared"
        idx = ready / "ref.bcf.csi"
        idx.rename(self.root / "held")
        with self.assertRaisesRegex(ValueError, "Incomplete preparation"):
            imp.checkpoints(base,c)
        (self.root / "held").rename(idx)
        (base / "1/batch002.diploid/result.bcf.csi").unlink()
        with self.assertRaisesRegex(ValueError, "Partial batch"):
            imp.checkpoints(base,c)
        (base / "grch38.bcf.fai").write_text("chr1 123456 0 30 31\n")
        with self.assertRaisesRegex(ValueError, "Incomplete GRCh38"):
            with OrderedBatch(base, base / "1/prepared", base, "chr1", ["A"], c):
                pass

    def test_chromosome_selection(self):
        autosomes = list(map(str, range(1, 23)))
        self.assertEqual(imp.chromosomes("autosome"), autosomes)
        self.assertEqual(imp.chromosomes("autosome,X,XY"), autosomes + ["X","XY"])
        self.assertEqual(imp.chromosomes("1-22,X,XY"), autosomes + ["X","XY"])
        self.assertEqual(imp.chromosomes("chr21-chr22,chrX"), ["21","22","X"])
        for bad in ("all", "autosome,22", "1-3,3", "autosome,X,X", "1-23", "autosome,"):
            with self.subTest(bad=bad), self.assertRaises(SystemExit):
                imp.chromosomes(bad)

    def test_plan_isolation(self):
        from unittest.mock import patch
        panel = self.root / "panel"
        (panel/"vcf").mkdir(parents=True)
        maps = panel/"recomb_maps/t2t_native_scaled_maps"
        maps.mkdir(parents=True)
        (maps/"chr1.t2t.scaled.gmap.gz").write_bytes(b"map fixture")
        (self.root/"hs1ToHg38.over.chain.gz").write_bytes(b"chain fixture")
        fasta = self.root/"ref.fa"
        fasta.write_text(">chr1\n"+"A"*100+"\n")
        pysam.faidx(str(fasta))
        path = panel/"vcf/chr1.vcf.bgz"
        h = header([f"p{i}" for i in range(2504)], "AP")
        h.info.add("AC","A","Integer","count")
        h.info.add("AN",1,"Integer","total")
        with pysam.VariantFile(path,"wz",header=h) as f:
            v = h.new_record(contig="chr1",start=9,alleles=("A","C"))
            v.samples[0]["GT"] = (0,1)
            f.write(v)
        imp.run("bcftools","index",path)
        env = dict(self.env, IMP_BATCH="10000", IMP_REF=str(panel), IMP_FASTA38=str(fasta), IMP_CHAIN_DIR=str(self.root))
        with (patch.dict(os.environ,env), patch.object(imp.shutil,"which",return_value=sys.executable),
              patch.object(imp,"dispatch") as submit):
            for suffix in ("", ".SELF"):
                src = self.root/("38/hap"+suffix)
                pfile(src/"chr1",["A","B"],[[0,2]],[("1",10,"A","C")])
                work = self.root/("impute"+(suffix or ".hap"))
                out = self.root/("38/imp"+suffix)
                opts = ["--chr","1,X,XY,Y,MT","--dir-in",str(src),"--dir-out",str(out),
                        "--dir-work",str(work)]
                with patch.object(sys,"argv",["impute.sh","prepare",*opts]):
                    imp.main()
                plan = work/"chr1"
                self.assertEqual(submit.call_args.args[0][0][0],plan)
                self.assertEqual(submit.call_args.args[1],"prepare")
                saved = json.loads((plan/"config.json").read_text())
                self.assertNotIn("imp.LIFT", str(saved))
                self.assertEqual(saved["batch"],100_000)
                self.assertEqual(set(saved["code"]), set(imp.WORKFLOW_FILES))
                with patch.object(sys,"argv",["impute.sh","run",*opts]):
                    imp.main()
                    self.assertEqual(json.loads((plan/"config.json").read_text()), saved)
                    self.assertEqual(submit.call_args.args[0][0][1]["batch"],100_000)
                    self.assertEqual(submit.call_args.args[1],"run")
            self.assertFalse(Path(self.env["IMP_WORK"]).exists())

    def test_upgrade_preserves_preparation(self):
        base, c = fixture(self.root)
        c["code"] = {f: imp.hashfile(imp.workflow_source(f)) for f in imp.WORKFLOW_FILES}
        imp.freeze_workflow(base, c["code"])
        old_dir = base / "workflow"
        (base / imp.SNAPSHOT).rename(old_dir)
        entry = old_dir / "f/imputation.py"
        entry.write_text(entry.read_text() + "\n# Previous scheduler\n")
        old = dict(c, code=dict(c["code"]), obsolete={"prefix": "/unavailable"})
        old["code"]["f/imputation.py"] = imp.hashfile(entry)
        imp.atomic_json(base / "config.json", old)
        prep = base / "1/prepared"
        before = {p: imp.stamp(p) for p in prep.iterdir()}
        with self.assertRaisesRegex(RuntimeError, "previous jobs"):
            imp.workflow(base, c, {"100"})
        self.assertEqual(json.loads((base / "config.json").read_text()), old)
        self.assertFalse((base / imp.SNAPSHOT).exists())
        # A changed historical copy never blocks reuse or gets executed.
        entry.write_text("raise AssertionError('do not execute old code')\n")
        imp.workflow(base, c, set())
        self.assertEqual(json.loads((base / "config.previous.json").read_text()), old)
        self.assertEqual(json.loads((base / "config.json").read_text()), c)
        self.assertTrue((base / imp.SNAPSHOT / "impute.sh").is_file())
        self.assertNotEqual(old["code"]["f/imputation.py"], imp.hashfile(entry))
        (base/imp.SNAPSHOT/"impute.sh").unlink()
        with imp.lock(base/".worker.lock", shared=True):
            with self.assertRaisesRegex(RuntimeError, "previous jobs"):
                imp.workflow(base, c, set())
        imp.workflow(base, c, set())
        self.assertEqual(imp.hashfile(base/imp.SNAPSHOT/"impute.sh"), c["code"]["impute.sh"])
        self.assertEqual({p: imp.stamp(p) for p in prep.iterdir()}, before)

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
            c["code"] = {f: imp.hashfile(imp.workflow_source(f)) for f in imp.WORKFLOW_FILES}
            imp.freeze_workflow(base, c["code"])
            c.update(batch=100000, queue="38", threads=32, memory_gb=224, request_memory=False, hours=None,
                     pilot_samples=0, sample_counts=dict(source=488377,selected=488377))
            for seg, name, _ in c["tasks"]:
                shutil.rmtree(base/seg/name)
                (base/seg/(name+".ids")).unlink()
            groups = {(i+1, "diploid"): [f"s{j}" for j in range(i*100000+1, min((i+1)*100000,488377)+1)]
                      for i in range(5)}
            imp.write_batches(base, c, groups)
            self.assertEqual([len(imp.read_ids(base/s/(b+".ids"))) for s,b,_ in c["tasks"]],
                             [100000,100000,100000,100000,88377])
            self.assertEqual(len(list((base/"1").glob("batch*.ids"))), 5)
            self.assertEqual(imp.batch_indices([1, 2, 3, 4, 5]), "1-5")
            self.assertEqual(imp.batch_indices([2, 4, 5]), "2,4-5")
            self.assertEqual(imp.batch_indices([2]), "2")
            (base/"logs").mkdir()
            imp.atomic_json(base/"config.json",c)
            imp.dispatch([(base,c)],"run",False)
            calls = (self.root/"journal").read_text().splitlines()
            self.assertEqual(len(calls),1)
            self.assertIn("-J impute.chr1.batch[1-5] ", calls[0])
            self.assertIn("-q 38 -n 32",calls[0])
            self.assertIn("%J.%I.out",calls[0])
            for opt in ("rusage[", " -W ", " -w ", "]%"):
                self.assertNotIn(opt, calls[0])
            payload = (self.root/"scripts").read_text()
            self.assertIn("cd -- " + imp.shlex.quote(str(base.resolve())), payload)
            self.assertEqual(payload.count(" worker "),1)
            self.assertIn("LSB_JOBINDEX", payload)
            before = imp.stamp(base/"config.json")
            with patch.object(imp,"lsf_states",return_value=["RUN"]):
                self.assertFalse(imp.select_work(base, dict(c, queue="other", code={}), "run"))
                with self.assertRaisesRegex(RuntimeError,"previous jobs"):
                    imp.dispatch([(base,dict(c,batch=200000))],"run",False)
            self.assertEqual(imp.stamp(base/"config.json"),before)
            self.assertEqual(len((self.root/"journal").read_text().splitlines()),1)

            # A retry keeps the original indices. Do not schedule a separate merge.
            with patch.object(imp,"lsf_states",return_value=["EXIT"]):
                for i in [1,3,5]:
                    seg, name, _ = c["tasks"][i-1]
                    d = base / seg / name
                    d.mkdir()
                    for fname in ("qc.json","result.bcf","result.bcf.csi"):
                        (d / fname).write_bytes(b"fixture")
                imp.dispatch([(base,c)], "run", False)
                calls = (self.root/"journal").read_text().splitlines()
                self.assertEqual(len(calls), 2)
                self.assertIn("-J impute.chr1.batch[2,4] ", calls[1])

    def test_rebuild_without_touching_external_prepare(self):
        base, c = fixture(self.root)
        cache = self.root / "impute-prepare"
        base.parent.rename(cache)
        frozen = cache / "chr1"
        c = dict(c, prepare_root=str(cache))
        before = {p:imp.stamp(p) for p in cache.rglob("*") if p.is_file()}
        for _ in range(2):
            shutil.copytree(frozen, base, ignore=shutil.ignore_patterns("prepared"))
            imp.attach_preparation(base, c)
            self.assertTrue(imp.prepared(base, c, "1"))
            self.assertFalse(os.path.lexists(base / "1/prepared"))
            self.assertEqual(imp.quality.prepared_dir(base,c,"1"), frozen/"1/prepared")
            with self.assertRaisesRegex(ValueError, "incompatible"):
                imp.attach_preparation(base, dict(c, source="different"))
            shutil.rmtree(base.parent)
            self.assertEqual(before, {p:imp.stamp(p) for p in cache.rglob("*") if p.is_file()})

    def test_single_prepare_producer(self):
        import concurrent.futures
        import time
        from unittest.mock import patch
        base, c = fixture(self.root)
        dst = base / "1/prepared"
        saved = self.root / "saved"
        dst.rename(saved)
        writes = []
        def produce(plan, cfg, seg, stage):
            writes.append(seg)
            time.sleep(0.1)
            shutil.copytree(saved, stage, dirs_exist_ok=True)
        with patch.object(imp, "prepare", produce), concurrent.futures.ThreadPoolExecutor(5) as pool:
            tasks = [pool.submit(imp.run_stage, base, c, "1", dst, produce) for _ in range(5)]
            for task in tasks:
                task.result()
        self.assertEqual(writes, ["1"])
        self.assertTrue(imp.prepared(base, c, "1"))

    def test_run_dependencies(self):
        from unittest.mock import patch
        sys.path.insert(0, str(HERE.parent / "0f"))
        import lsf_submit
        c = dict(queue="38", threads=24, memory_gb=168, request_memory=False,
                 output=str(self.root / "imp"), hours=None)
        calls = []
        def submit(argv, *, script, persist):
            calls.append((argv, script))
            result = dict(status="submitted", job_id=str(100 + len(calls)))
            persist(result)
            return result
        with patch.dict(os.environ, self.env), patch.object(lsf_submit, "submit_attempt", submit), \
                patch.object(imp, "checkpoints", return_value={"prepare":[False],"impute":[False]*5}):
            for spec, n in [("1-2",2), ("1-22,X,XY,Y",24)]:
                calls.clear()
                for ch in imp.chromosomes(spec):
                    p = self.root / ("chr" + ch)
                    p.mkdir(exist_ok=True)
                    imp.submit_group([(p,c)], "run")
                self.assertEqual(len(calls), 2*n)
                for i in range(0,len(calls),2):
                    prep, array = calls[i][0], calls[i+1][0]
                    for argv in (prep, array):
                        self.assertEqual(argv[argv.index("-n")+1], "24")
                    self.assertNotIn("-w", prep)
                    self.assertTrue(prep[prep.index("-J")+1].endswith(".prepare"))
                    self.assertEqual(array[array.index("-w")+1], f"done({101+i})")
                    self.assertTrue(array[array.index("-J")+1].endswith(".batch[1-5]"))

    def test_merge_once(self):
        from unittest.mock import patch
        base, c = fixture(self.root)
        missing = base / "1" / c["tasks"][0][1]
        saved = self.root / "pending"
        missing.rename(saved)
        with patch.object(imp, "run_stage") as stage, patch.object(imp, "publish") as publish:
            imp.finish_chromosome(base, c, required=False)
            stage.assert_not_called()
            saved.rename(missing)
            with imp.lock(base / ".merge.lock"):
                imp.finish_chromosome(base, c, required=False)
            stage.assert_not_called()
            imp.finish_chromosome(base, c, required=False)
            stage.assert_called_once()
            publish.assert_called_once()

    def test_one_prepare_per_chromosome(self):
        from unittest.mock import patch
        plans = [(self.root/f"chr{i}",{}) for i in range(1,23)]
        with patch.object(imp,"select_work",return_value=True), patch.object(imp,"submit_group") as group:
            imp.dispatch(plans,"prepare",False)
            self.assertEqual(group.call_count,22)
            self.assertTrue(all(len(call.args[0])==1 for call in group.call_args_list))
            selected = [p for call in group.call_args_list for p,_ in call.args[0]]
            self.assertCountEqual(selected, [p for p,_ in plans])

    def test_run_chr_ranges_queue38(self):
        from unittest.mock import patch
        env = {k: v for k, v in self.env.items() if not k.startswith("IMP_")}
        env.update(IMP_ENV=self.env["IMP_ENV"], IMP_WORK=self.env["IMP_WORK"],
                   IMP_DATA=str(self.root))
        def plan(a, ch, work):
            self.assertEqual((a.queue, a.batch, a.submit), ("38", 100000, "hpc"))
            self.assertEqual((a.request_memory, a.hours), (False, None))
            conf = dict(queue=a.queue, threads=a.threads,
                        memory_gb=a.memory_gb, request_memory=a.request_memory,
                        output=str(a.dir_out), hours=a.hours)
            return work / ("chr"+ch), conf

        with (patch.dict(os.environ, env, clear=True), patch.object(imp, "gen_plan", side_effect=plan),
              patch.object(imp, "claim"), patch.object(imp, "select_work", return_value=True),
              patch.object(imp, "submit_group") as group):
            for chrom, expected in [("1-10", list(range(1,11))),
                                    ("11-22,X,XY,Y", [*range(11,23),"X","XY"])]:
                group.reset_mock()
                with patch.object(sys, "argv", ["impute.sh","run","--chr",chrom,"--queue","38"]):
                    imp.main()
                self.assertEqual(group.call_count, len(expected))
                for call, c in zip(group.call_args_list, expected, strict=True):
                    [(folder, conf)] = call.args[0]
                    self.assertEqual(folder.name, f"chr{c}")
                    self.assertEqual(call.args[1:], ("run",False))
                    self.assertEqual((conf["threads"],conf["memory_gb"]), (24,168))

    def test_group_worker_status(self):
        marker = self.root / ".worker.lock"
        self.assertFalse(imp.worker_running(self.root))
        self.assertFalse(marker.exists())
        with imp.lock(marker, shared=True), imp.lock(marker, shared=True):
            self.assertTrue(imp.worker_running(self.root))
        self.assertFalse(imp.worker_running(self.root))

    def test_partial_repartition(self):
        base, c = fixture(self.root)
        ids = ["s1","s3","s4","s5","s6","s7"]
        prior = c["tasks"][0]
        folder = base / "1" / prior[1]
        (folder/"qc.json").write_text('{"sites":7,"samples":2}')
        c.update(batch=10,pilot_samples=0,sample_counts=dict(source=7,selected=6))
        imp.write_batches(base,c,{(1,"diploid"):ids},[prior])
        self.assertEqual(c["batch_jobs"],[[0,1]])
        self.assertEqual(c["tasks"][0],prior)
        self.assertEqual(imp.read_ids(base/"1"/(c["tasks"][1][1]+".ids")),ids[2:])
        with self.assertRaisesRegex(ValueError,"overlap"):
            imp.write_batches(base,c,{(1,"diploid"):ids},[prior,prior])


if __name__ == "__main__":
    unittest.main()
