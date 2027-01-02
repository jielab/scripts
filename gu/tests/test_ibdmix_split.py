"""Exercise split IBDmix runs without cluster jobs or real genotype data."""
import contextlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
import main as m
from common import dump, stamp


class SplitRun(unittest.TestCase):
    def test_computation_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "main.py"
            path.write_text("def worker(): return 1\ndef dispatch(): return 'label'\n")
            original = m.computation_source(path)
            path.write_text("# note\ndef worker(): return 1\ndef dispatch(): return 'new'\n")
            self.assertEqual(original, m.computation_source(path))
            path.write_text("def worker(): return 2\n")
            self.assertNotEqual(original, m.computation_source(path))

    def test_incremental(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()) as log:
            base = Path(tmp)
            dest = base / "permanent"
            work = base / "analysis"
            (work / "jobs").mkdir(parents=True)
            args = m.parser("ibdmix").parse_args([])
            chroms = list(m.ibd.LENGTH)

            def config(selected):
                cfg = dict(target="ygb", grch="38", mode="ibdmix", out=str(work),
                           publish=str(dest), refs=["Altai"], mask_mode="test", series="test",
                           lod=4, min_length=1, batch_size=10, keep_shards=False, chroms=selected,
                           memory_gb=None, common_files=[], stamps={}, inputs={c: {"files": []} for c in selected},
                           keys={c: "key" + c for c in selected}, batches={c: [1, 2] for c in selected})
                cfg["saved"] = [c for c in chroms if m.ibd.saved(cfg, c)]
                return cfg

            def fake_merge(cfg, c, folder):
                tag = "chr" + c
                name = tag + ".Altai.txt.gz"
                meta = dict(n=20, files=[name], stats=[[name, 1, 1]])
                for rel in m.ibd.chromosome_files(c, meta):
                    if rel.startswith("work/"):
                        continue
                    path = work / rel
                    path.parent.mkdir(exist_ok=True)
                    dump(path, {"n": 20})
                meta["raw_stamps"] = {name: stamp(work / "raw" / name)}
                dump(folder / "published.json", meta)

            with patch.object(m, "check_files"), patch.object(m.ibd, "prepare") as prep, \
                    patch.object(m.ibd, "score") as score, patch.object(m.ibd, "merge", fake_merge):
                first = config(chroms[:10])
                with patch.object(m.subprocess, "run", return_value=subprocess.CompletedProcess(
                        [], 0, "Job <123>", "")) as calls:
                    m.dispatch(args, first, True)
                    self.assertEqual(calls.call_count, 30)
                    tags = []
                    for call in calls.call_args_list:
                        cmd = call.args[0]
                        tags.append(cmd[cmd.index("-J") + 1])
                        self.assertEqual(cmd[cmd.index("-R") + 1], "span[hosts=1]")
                    self.assertEqual(tags[:3], ["gu.ibdmix.ygb.chr1." + suffix
                                                for suffix in ("prepare", "batch[1-2]%2", "merge")])
                    self.assertIn("ended(123)", calls.call_args_list[2].args[0])
                score.side_effect = [None, RuntimeError("interrupted")]
                with self.assertRaisesRegex(RuntimeError, "interrupted"):
                    m.dispatch(args, first, False)
                score.side_effect = None
                m.dispatch(args, first, False)
                self.assertEqual(prep.call_count, 10)
                self.assertEqual(score.call_count, 21)
                self.assertIn("chr 11-22,X,XY are still needed, in order to merge.", log.getvalue())
                self.assertFalse((dest / "READY.json").exists())
                self.assertTrue((dest / "chr1/chr1.Altai.txt.gz").exists())
                second = config(chroms[9:22])
                m.dispatch(args, second, False)
                self.assertEqual(prep.call_count, 22)
                self.assertIn("chr X,XY are still needed, in order to merge.", log.getvalue())
                final = config(["X", "XY"])
                final["batches"] = {"X": [1], "XY": [1]}
                with patch.object(m.subprocess, "run", return_value=subprocess.CompletedProcess(
                        [], 0, "Job <123>", "")) as calls:
                    m.dispatch(args, final, True)
                    self.assertEqual(calls.call_count, 3)
                    self.assertIn("gu.ibdmix.ygb.chrall.merge", calls.call_args.args[0])
                m.dispatch(args, final, False)
                self.assertTrue(m.ibd.published(final))
                self.assertEqual(len((dest / "summary.tsv").read_text().splitlines()), 25)
                self.assertTrue((dest / "raw/chr1.Altai.txt.gz").samefile(dest / "chr1/chr1.Altai.txt.gz"))
                (dest / "chr1/chr1.Altai.txt.gz").write_text("changed")
                with self.assertRaisesRegex(ValueError, "Changed result"):
                    config(["XY"])


if __name__ == "__main__":
    unittest.main()
