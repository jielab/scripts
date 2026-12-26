"""Regression checks for explicit GWAS roots, selection and frozen run design."""

# Test gwas inputs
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

    def test_dementia_is_shared(self):
        row = outcomes(dict(self.env, FLT_GWAS_Y="dementia"))[0]
        self.assertEqual((row["id"], row["cohort"]), ("dementia", "dementia"))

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


# Cache invalidation and interrupted-build regression checks without patient data.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"0f"))
from prepare_cache import cached_step, prepare


class PreparationCacheTests(unittest.TestCase):
    def test_parallel_inputs_and_early_cohort(self):
        import threading
        starting = threading.Barrier(3, timeout=10)
        cohort = threading.Event()
        def invoke(script, env):
            if script.startswith("s0_4"):
                self.assertIn("s0_1_flt.R", self.calls)
                self.assertIn("s0_2_outcome.R", self.calls)
                self.assertEqual(env["WORKFLOW_CORES"], "8")
                cohort.set()
            else:
                self.assertEqual(env["WORKFLOW_CORES"], "4")
                starting.wait()
                if script.startswith("s0_3"):
                    self.assertTrue(cohort.wait(10))
            self.invoke(script, env)
        prepare(dict(self.env, WORKFLOW_CORES="12"), invoke)
        self.assertEqual(len(self.calls), 4)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        code = self.root/"code"; shared = self.root/"shared"; ygb = self.root/"ygb"
        for folder, names in (
            (code, ["s0_1_flt.R", "s0_2_outcome.R", "s0_3_lifestyle_36vars.R", "s0_4_prepare_data.R", "runtime.R", "r_runtime.sh", "extract_tab.py"]),
            (shared, ["pheno.R", "0os.sh", "0os.R"]),
            (ygb/"Rdata", ["all.rds", "icd10.code0.rds", "icd10.date0.rds"]),
            (ygb/"rap", ["flt.tab.gz", "behavioral.tab.gz", "xx.life.tab.gz"]),
            (ygb/"common", ["flt.lst", "behavioral.lst", "xx.life.lst", "icd10.lst"])):
            folder.mkdir(parents=True)
            for name in names: (folder/name).write_text("fixture:"+name)
        dictionary = self.root/"dictionary.xlsx"; dictionary.write_text("metadata")
        self.env = dict(FLT_CODE=str(code), FLT_SHARED=str(shared), FLT_YGB=str(ygb),
                        FLT_DICTIONARY=str(dictionary), FLT_CONFIG=str(Path(__file__).resolve().parents[1]/"config"),
                        FLT_PANEL="available", FLT_GWAS="/unused", FLT_GWAS_Y="anxiety,bmi",
                        FLT_CACHE=str(self.root/"cache"), FLT_PREP=str(self.root/"run/prepared"),
                        FLT_COHORT=str(self.root/"run/cohort"), FLT_REPORTS=str(self.root/"run/reports"))
        self.calls = []

    def invoke(self, script, env):
        self.calls.append(script)
        products = {
            "s0_1_flt.R": ("FLT_PREP", ["flt.rds", "phe.flt0.rds"]),
            "s0_2_outcome.R": ("FLT_PREP", ["fod.icd10.rds", "behavioral.rds"]),
            "s0_3_lifestyle_36vars.R": ("FLT_PREP", ["lifestyle_36vars.rds"]),
            "s0_4_prepare_data.R": ("FLT_COHORT", ["fpq-cross-section.rds", "dat.base.rds", "dat.base.imp.rds", "analysis_config.rds", "recruitment.imp.rds"])}
        variable, names = products[script]
        for name in names: (Path(env[variable])/name).write_text(script+name)
        if variable == "FLT_COHORT": (Path(env["FLT_REPORTS"])/"cohort-flow.csv").write_text("flow")

    def test_new_y_reuses_base_and_compatible_cohort(self):
        prepare(self.env, self.invoke)
        self.assertEqual(len(self.calls), 4)
        self.env["FLT_GWAS_Y"] = "anxiety,bald0"
        prepare(self.env, self.invoke)
        self.assertEqual(len(self.calls), 4)
        self.env["FLT_GWAS_Y"] = "anxiety,mdd"
        prepare(self.env, self.invoke)
        self.assertEqual(self.calls[4:], ["s0_4_prepare_data.R"])
        self.env["FLT_GWAS_Y"] = "anxiety,edu,mdd"
        prepare(self.env, self.invoke)
        self.assertEqual(self.calls[4:], ["s0_4_prepare_data.R"] * 2)

    def test_raw_change_invalidates_affected_stages(self):
        prepare(self.env, self.invoke)
        (Path(self.env["FLT_YGB"])/"rap/behavioral.tab.gz").write_text("changed input")
        prepare(self.env, self.invoke)
        self.assertEqual(self.calls[4:], ["s0_2_outcome.R", "s0_4_prepare_data.R"])

    def test_code_change_invalidates_affected_stages(self):
        prepare(self.env, self.invoke)
        (Path(self.env["FLT_CODE"])/"s0_1_flt.R").write_text("new algorithm")
        prepare(self.env, self.invoke)
        self.assertEqual(self.calls[4:], ["s0_1_flt.R", "s0_4_prepare_data.R"])

    def test_failed_build_is_not_reused_and_corruption_rebuilds(self):
        output = self.root/"result"
        def fail(stage):
            (stage/"x").write_text("partial")
            raise RuntimeError("interrupted")
        with self.assertRaises(RuntimeError):
            cached_step(self.env, "probe", {}, {"x": output}, fail)
        self.assertFalse(output.exists())
        self.assertFalse(list((self.root/"cache").rglob("complete.json")))
        calls = []
        def build(stage):
            calls.append(1); (stage/"x").write_text("valid")
        key = cached_step(self.env, "probe", {}, {"x": output}, build)
        cached_step(self.env, "probe", {}, {"x": output}, build)
        self.assertEqual(len(calls), 1)
        (self.root/"cache/prepare/probe"/key/"x").write_text("wrong")
        cached_step(self.env, "probe", {}, {"x": output}, build)
        self.assertEqual(len(calls), 2)
        self.assertEqual(output.read_text(), "valid")


if __name__ == "__main__":
    unittest.main()
