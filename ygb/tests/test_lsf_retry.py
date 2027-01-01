"""No live job submissions. Exercise both planners with simulated LSF replies."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
import imputation
import phase
import phase_submit
import ygb_lsf_retry as retry


class RetryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.plan = Path(tmp.name) / "chr8"
        self.plan.mkdir()
        self.path = self.plan / "submission.json"
        self.record = dict(status="submitting", job_id=None, range=["run", 0, 5],
                           argv=["bsub", "-J", "impute.chr8.batch[1-5]", "-o", "/logs/%J.%I.out"])
        self.path.write_text(json.dumps(self.record))

    def query(self, text, rc=0):
        return patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], rc, text, ""))

    def test_array_recover_once(self):
        with self.query("77|RUN|impute.chr8.batch[1]|/logs/77.1.out\n77|PEND|impute.chr8.batch[3]|/logs/77.3.out"):
            for _ in range(2):
                self.assertEqual(imputation.resume_journal(self.plan), [["77", "run", "0", "5"]])

    def test_retry_when_absent(self):
        for status in ("submitting", "unknown", "failed"):
            self.path.write_text(json.dumps(dict(self.record, status=status)))
            with self.query("76|EXIT|impute.chr8.batch[1]|/logs/76.1.out"):
                self.assertEqual(imputation.resume_journal(self.plan), [])
            self.assertFalse(self.path.exists())
        self.assertEqual(len(list(self.plan.glob("*.bak"))), 3)

    def test_phase_recovery(self):
        self.record.update(argv=["bsub", "-J", "phase.1.chr8", "-o", "/logs/%J.out"])
        self.path.write_text(json.dumps(self.record))
        argv = ["phase.sh", "run", "--chr", "8", "--dir-work", str(self.plan.parent)]
        with patch.object(sys, "argv", argv), patch.object(phase, "locate", return_value=True), \
                patch.object(phase, "main"), self.query("42|PEND|phase.1.chr8|/logs/42.out"):
            phase_submit.main()
        with self.query("PEND"):
            self.assertEqual(phase.lsf_state(self.plan), "42 PEND")

    def test_ambiguous_or_unavailable(self):
        for output, rc in [("scheduler offline", 1), ("garbage", 0),
                           ("1|RUN|impute.chr8.batch[1]|/logs/1.1.out\n2|PEND|impute.chr8.batch[2]|/logs/2.2.out", 0)]:
            with self.query(output, rc), self.assertRaises(RuntimeError):
                retry.reconcile(self.path)
            self.assertEqual(json.loads(self.path.read_text()), self.record)


if __name__ == "__main__":
    unittest.main()
