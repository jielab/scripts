"""Regression checks for explicit GWAS roots, selection and frozen run design."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"0f"))
from gwas_inputs import adjustments, gwas_path, outcomes, resolve_common
from run_paths import bind_run

CONFIG = Path(__file__).resolve().parents[1]/"config"


class GwasSelectionTests(unittest.TestCase):
    def setUp(self):
        self.env = dict(FLT_CONFIG=str(CONFIG), FLT_GWAS="/data/gwas",
                        FLT_PANEL="available", FLT_DESIGN="gwas",
                        FLT_GWAS_Y="anxiety,bald0,bmi,edu,mdd",
                        FLT_GWAS_COV="income,physical_activity",
                        FLT_EXPOSURE_COMMON="/inputs/X", FLT_OUTCOME_COMMON="/inputs/Y",
                        FLT_COVARIATE_COMMON="/inputs/cov")

    def test_selection_is_exact_and_ordered(self):
        self.assertEqual([r["id"] for r in outcomes(self.env)],
                         ["anxiety", "bald0", "bmi", "edu", "mdd"])
        self.assertEqual([r["id"] for r in adjustments(self.env)],
                         ["income", "physical_activity"])
        self.assertEqual([r["id"] for r in outcomes(dict(self.env, FLT_GWAS_Y="edu,anxiety"))],
                         ["edu", "anxiety"])

    def test_mdd_release_and_phenotype(self):
        row = outcomes(self.env)[-1]
        self.assertEqual((row["id"], row["release_id"], row["cohort"]),
                         ("mdd", "mdd_2025", "mdd"))
        self.assertEqual(gwas_path(self.env["FLT_GWAS"], "brain", row["id"],
                                   self.env["FLT_OUTCOME_COMMON"]), Path("/inputs/Y/mdd/gwas/mdd.gz"))

    def test_bad_selection_fails(self):
        for value in ("anxiety,anxiety", "anxiety,missing", "../anxiety", "anxiety,"):
            with self.assertRaises(ValueError):
                outcomes(dict(self.env, FLT_GWAS_Y=value))
        with self.assertRaises(ValueError):
            adjustments(dict(self.env, FLT_GWAS_COV="edu"))

    def test_paths_and_auxiliary_names(self):
        self.assertEqual(resolve_common("data/gwas/brain/common", "/detected/gwas"),
                         "/detected/gwas/brain/common")
        self.assertEqual(resolve_common("/custom/Y", "/detected/gwas"), "/custom/Y")
        for group, root in (("flt", "/inputs/X"), ("brain", "/inputs/Y"), ("covs", "/inputs/cov")):
            self.assertEqual(gwas_path("/unused", group, "trait", "/inputs/Y", "/inputs/X", "/inputs/cov"),
                             Path(root)/"trait/gwas/trait.gz")

    def test_single_current_generation(self):
        from run_paths import activate
        from provenance import verify
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            def start(preview=False):
                env=dict(self.env)
                bind_run(root, env, True, False, preview, outcomes(env))
                return env
            first=start()
            main=root/"main"
            self.assertEqual(Path(first["FLT_OUT"]),main)
            self.assertEqual(Path(first["FLT_REPORTS"]),main)
            self.assertEqual(Path(first["FLT_TMP"]),root/"tmp")
            activate(first,root/"jobs/run/plan.json")
            (main/"old.tsv").touch()
            (root/"cache").mkdir()
            (root/"cache/verified").touch()
            start(True)
            self.assertTrue((main/"old.tsv").exists())
            other=dict(self.env,FLT_PANEL="primary")
            with self.assertRaises(ValueError):
                bind_run(root,other,False,False,False,[])
            broken=dict(self.env,FLT_PROXIES=str(root/"missing.tsv"))
            with self.assertRaises(FileNotFoundError):
                bind_run(root,broken,True,False,False,outcomes(broken))
            self.assertTrue((main/"old.tsv").is_file())
            second=start()
            self.assertNotEqual(first["FLT_RUN_ID"],second["FLT_RUN_ID"])
            self.assertEqual(verify(main)["generation"],second["FLT_RUN_ID"])
            self.assertFalse((main/"old.tsv").exists())
            self.assertTrue((root/"cache/verified").exists())
            self.assertFalse((main/"active.json").exists())

    def test_unmanaged_output_is_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            (root/"main").mkdir()
            (root/"main/user.tsv").touch()
            with self.assertRaises(ValueError):
                bind_run(root,dict(self.env),True,False,False,outcomes(self.env))
            self.assertTrue((root/"main/user.tsv").exists())

    def test_frozen_design_preserves_selection(self):
        with tempfile.TemporaryDirectory() as temp:
            env = dict(self.env)
            bind_run(Path(temp), env, True, False, False, outcomes(env))
            saved = json.loads((Path(env["FLT_OUT"])/"design/environment.json").read_text())
            self.assertEqual(saved["FLT_GWAS_Y"], self.env["FLT_GWAS_Y"])
            for key in ("FLT_EXPOSURE_COMMON", "FLT_OUTCOME_COMMON", "FLT_COVARIATE_COMMON"):
                self.assertEqual(saved[key], self.env[key])
            self.assertEqual([r["id"] for r in adjustments(env)], ["income", "physical_activity"])
            self.assertEqual(len(Path(env["FLT_ADJUST"]).read_text().splitlines()), 3)


if __name__ == "__main__":
    unittest.main()
