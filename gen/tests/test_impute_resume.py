"""Small real BCF/PLINK round trip, with failures at each restart boundary."""
import hashlib
import json
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
import imputation as imp


def fixture(plan):
    fa = plan / "tiny.fa"
    fa.write_text(">chr2\n" + "A" * 64 + "\n")
    imp.pysam.faidx(str(fa))
    for label in ("cohort", "release"):
        (plan / (label + ".psam")).write_text("#IID SEX\nS1 1\nS2 2\n")
    prepared = plan / "2/prepared"
    prepared.mkdir(parents=True)
    (prepared / "qc.json").write_text('{"retained_panel":64}')
    tasks = []
    for i in (1, 2):
        batch = f"batch{i}"
        tasks.append(["2", batch, "diploid"])
        folder = plan / "2" / batch
        folder.mkdir()
        data = b"".join(imp.quality.ROW.pack(pos, 0.8) for pos in range(1, 65))
        (folder / imp.quality.SCORES).write_bytes(data)
        (folder / "qc.json").write_text(json.dumps(dict(native_info_valid=64,
            native_info_missing=0, native_info_sha256=hashlib.sha256(data).hexdigest())))
        header = imp.pysam.VariantHeader()
        header.contigs.add("chr2", length=64)
        header.add_line(imp.quality.INFO_HEADER)
        header.add_line('##FORMAT=<ID=AP,Number=2,Type=Float,Description="Allele probability">')
        header.add_sample(f"S{i}")
        path = folder / "result.bcf"
        with imp.pysam.VariantFile(str(path), "wb", header=header) as dest:
            for pos in range(1, 65):
                rec = dest.new_record(contig="chr2", start=pos-1, alleles=("A", "C"),
                                      id=f"chr2:{pos}:A:C")
                rec.samples[0]["AP"] = (0.25, 0.75)
                dest.write(rec)
        imp.index(path)
    return dict(tasks=tasks, batch_jobs=[[0], [1]], threads=24, memory_gb=64,
                segments=["2"], sample_counts={"redacted":0}, fasta=str(fa))


class Restart(unittest.TestCase):
    def test_incomplete_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outputs = [root / "data", root / "table"]
            marker = root / "pair.json"
            with imp.checkpoint(marker, outputs) as build:
                self.assertTrue(build)
                for path in outputs:
                    path.write_bytes(b"complete")
            outputs[1].write_bytes(b"")
            with self.assertRaises(InterruptedError):
                with imp.checkpoint(marker, outputs) as build:
                    self.assertTrue(build)
                    self.assertFalse(marker.exists())
                    outputs[0].write_bytes(b"partial")
                    raise InterruptedError()
            self.assertFalse(marker.exists())

    def test_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            plan = Path(tmp)
            cfg = fixture(plan)
            dst = plan / "chr2.finished"
            def attempt():
                imp.run_stage(plan, cfg, "chr2", dst, imp.finalize)

            calls = Counter()
            pipe, run = imp.pipe, imp.run
            def interrupt_pipe(cmds, output):
                region = cmds[0][-1]
                calls[region] += 1
                if region == "chr2:1-2" and calls[region] == 1:
                    raise InterruptedError(region)
                return pipe(cmds, output)

            def interrupt_run(*args, **kw):
                key = args[0] if args[0] == "plink2" else args[1]
                if key in ("concat", "plink2") or args[1:3] == ("index", "-f"):
                    calls[key] += 1
                    if calls[key] == 1:
                        raise InterruptedError(key)
                return run(*args, **kw)

            with patch.object(imp, "pipe", interrupt_pipe), patch.object(imp, "run", interrupt_run):
                for stage in ("chr2:1-2", "concat", "index", "plink2"):
                    with self.assertRaisesRegex(InterruptedError, stage):
                        attempt()
                    self.assertFalse(dst.exists())
                with patch.object(imp, "check_release_site", side_effect=InterruptedError("QC")):
                    with self.assertRaisesRegex(InterruptedError, "QC"):
                        attempt()
                attempt()
                attempt()
            self.assertEqual(json.loads((dst / "qc.json").read_text())["variants"], 64)
            self.assertEqual(sum(n for k,n in calls.items() if k.startswith("chr2:")), 33)
            for key in ("concat", "index", "plink2"):
                self.assertEqual(calls[key], 2)
            clean = plan / "clean"
            clean.mkdir()
            fresh = clean / "chr2.finished"
            imp.run_stage(clean, fixture(clean), "chr2", fresh, imp.finalize)
            for ext in (".pgen", ".psam", ".pvar"):
                self.assertEqual((dst / ("chr2"+ext)).read_bytes(), (fresh / ("chr2"+ext)).read_bytes())
            original = imp.finalize_identity(plan, cfg, "chr2")
            (plan / "release.psam").write_text("#IID SEX\nS2 2\n")
            self.assertNotEqual(original, imp.finalize_identity(plan, cfg, "chr2"))


if __name__ == "__main__":
    unittest.main()
