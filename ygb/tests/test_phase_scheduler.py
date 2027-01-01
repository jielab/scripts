"""Offline tests for chromosome-level LSF submission and receipt lookup."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
import phase
import phase_submit
from qiming_resources import cpu_slots


class PhaseSchedulerTest(unittest.TestCase):
    def test_default_resources(self):
        selected = {}
        def capture():
            a = phase.arguments()
            for ch in phase.chromosomes(a.chr):
                self.assertIsNone(a.memory_gb)
                expected = 32 if ch in ("XY","Y","MT") else 128 if ch in ("20","21","22") else 192
                self.assertEqual(phase.default_memory_gb(ch), expected)
                self.assertNotIn(ch, selected)
                selected[ch] = (a.threads, *cpu_slots(a.queue, a.threads, phase.default_memory_gb(ch), a.hours))
        with patch.object(phase, "locate", return_value=True), patch.object(phase, "main", capture):
            with patch.object(sys, "argv", ["phase.sh", "--miss-filter", "1"]):
                phase_submit.main()
            self.assertEqual(len(selected), 26)
            for ch, (threads, queue, slots) in selected.items():
                self.assertEqual(threads, 16 if ch in phase.AUTOSOMES[:9] else 8)
                self.assertEqual(slots, threads)
            selected.clear()
            with patch.object(sys, "argv", ["phase.sh", "run", "--chr=9-10,X", "--cores=8", "--queue", "v3-6t"]):
                phase_submit.main()
            self.assertEqual(selected, {ch: (8, "v3-6t", 8) for ch in ("9", "10", "X")})

    def test_memory_requests(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = argparse.Namespace(dir_work=root, queue="38", threads=8, memory_gb=None,
                                      hours=168, miss_filter=2, keep_bcf=False)
            plans = [root / name / "plan.json" for name in ("chr10", "chr21", "chrXY")]
            for plan in plans:
                plan.parent.mkdir()
            with patch("lsf_submit.run_bsub", return_value=subprocess.CompletedProcess(
                    [], 0, "Job <101> is submitted.", "")) as submit:
                phase.dispatch(args, plans)
            self.assertEqual(submit.call_count, 3)
            for call, gb in zip(submit.call_args_list, (192, 128, 32)):
                argv = call.args[0]
                self.assertIn(f"mem={gb}GB/host", argv[argv.index("-R") + 1])

    def test_independent_jobs(self):
        with tempfile.TemporaryDirectory(prefix="phase work ") as tmp:
            root = Path(tmp)
            args = argparse.Namespace(dir_work=root, queue="38", threads=32, memory_gb=224,
                                      hours=168, miss_filter=1, keep_bcf=False)
            plans = [root / f"chr{ch}" / "plan.json" for ch in [*range(1, 23), "X", "XY"]]
            for plan in plans:
                plan.parent.mkdir()
                plan.write_text("{}")
            replies = [subprocess.CompletedProcess([], 0, f"Job <{i}> is submitted.", "")
                       for i in range(101, 125)]
            with patch("lsf_submit.run_bsub", side_effect=replies) as submit:
                phase.dispatch(args, plans)
            self.assertEqual(submit.call_count, 24)
            for i, (plan, call) in enumerate(zip(plans, submit.call_args_list), 101):
                argv = call.args[0]
                self.assertEqual(argv[argv.index("-J") + 1], "phase.1." + plan.parent.name)
                self.assertIn("mem=224GB/host", argv[argv.index("-R") + 1])
                self.assertNotIn("%I", " ".join(argv))
                script = call.kwargs["input"]
                self.assertNotIn("LSB_JOBINDEX", script)
                self.assertIn(str(plan), script)
                self.assertIn("cd -- ", script)
                subprocess.run(["bash", "-n"], input=script, text=True, check=True)
                rec = json.loads((plan.parent / "submission.json").read_text())
                self.assertEqual(str(rec["job_id"]), str(i))
                self.assertNotIn("index", rec)

    def test_existing_receipts(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for extra, key in [({}, "123"), ({"index": 3}, "123[3]")]:
                (folder / "submission.json").write_text(json.dumps(
                    dict(status="submitted", job_id="123", **extra)))
                with patch.object(phase.sp, "run", return_value=subprocess.CompletedProcess(
                        [], 0, "RUN", "")) as query:
                    self.assertEqual(phase.lsf_state(folder), key + " RUN")
                    self.assertEqual(query.call_args.args[0][-1], key)
