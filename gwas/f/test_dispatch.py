"""Dispatch regression checks: no scientific work or scheduler submissions."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dispatch


class FormatDispatchTests(unittest.TestCase):
    def build(self, mode="local", extra=(), **env):
        defaults = dict(submit=mode, WORKFLOW_CORES="16" if mode == "local" else "20",
                        MEMORY_DEFAULT_GIB="32" if mode == "local" else "80")
        defaults.update(env)
        with patch.dict(os.environ, defaults, clear=True):
            return dispatch.build("format.sh", ["lead,mplot,h2", *extra])

    def test_default_executes_on_both_environments(self):
        for mode in ("local", "hpc"):
            with self.subTest(mode=mode):
                actual, dry, job = self.build(mode)
                self.assertEqual(actual, mode)
                self.assertFalse(dry)
                self.assertEqual(dispatch.option(job.argv, "--run-cmd"), "TRUE")

    def test_user_command_caps_parallelism_without_losing_traits(self):
        traits = "ad,anxiety,bald0,ces,dementia,edu,mdd,sleep,stroke,svs"
        for mode in ("local", "hpc"):
            with self.subTest(mode=mode):
                _, dry, job = self.build(mode, ["--jobs", "10", "--gwas", traits,
                                                "--foreground", "TRUE", "--run-cmd", "TRUE"])
                count = int(dispatch.option(job.argv, "--jobs"))
                self.assertLessEqual(count * int(job.env["GWAS_PROCESS_THREADS"]), job.resources["cores"])
                self.assertLessEqual(count * 8 + 4, job.resources["memory_gib"])
                self.assertEqual(dispatch.option(job.argv, "--gwas"), traits)
                self.assertFalse(dry)

    def test_explicit_preview_still_works(self):
        self.assertTrue(self.build(extra=["--run-cmd", "FALSE"])[1])
        self.assertTrue(self.build(GWAS_PLAN_ONLY="TRUE")[1])

    def test_hpc_trait_jobs_are_isolated(self):
        _, _, job = self.build("hpc", ["--gwas", "ad,anxiety"])
        jobs = dispatch.format_jobs(job)
        self.assertEqual(len(jobs), 2)
        self.assertEqual([dispatch.option(j.argv, "--gwas") for j in jobs], ["ad", "anxiety"])
        self.assertEqual(len({j.env["GWAS_TRAIT_SCOPE"] for j in jobs}), 2)
        self.assertTrue(all(dispatch.option(j.argv, "--jobs") == "1" for j in jobs))

    def test_header_preflight_does_not_scan_rows(self):
        import gzip
        import format as formatter
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "trait.gz"
            with gzip.open(source, "wt") as f:
                f.write("SNP N\nrs1 INVALID\n")
            self.assertIsNone(formatter.resolve_h2_n(source, header_only=True))
            with patch.object(formatter, "open", side_effect=OSError("no terminal"), create=True):
                with self.assertRaises(formatter.SampleSizeRequired):
                    formatter.resolve_h2_n(source)

    def test_single_worker_budget_error_is_clear(self):
        with self.assertRaisesRegex(ValueError, "budget: 1"):
            self.build(WORKFLOW_CORES="1")

    def test_main_runs_without_manual_plan_step(self):
        for mode in ("local", "hpc"):
            with tempfile.TemporaryDirectory() as tmp:
                env = dict(submit=mode, WORKFLOW_CORES="20", MEMORY_DEFAULT_GIB="80",
                           GWAS_ANALYSIS_ROOT=tmp)
                with patch.dict(os.environ, env, clear=True),                      patch.object(dispatch.workflow, "run_plan") as run,                      patch.object(dispatch.workflow, "relay_local_logs"):
                    self.assertEqual(dispatch.main(["format.sh", "lead,mplot"]), 0)
                    run.assert_called_once()
                    self.assertEqual(run.call_args.kwargs["submit"], mode)


if __name__ == "__main__":
    unittest.main()
