"""Cache invalidation and interrupted-build regression checks without patient data."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"0f"))
from prepare_cache import cached_step, prepare


class PreparationCacheTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        code = self.root/"code"; shared = self.root/"shared"; ygb = self.root/"ygb"
        for folder, names in (
            (code, ["s0_1_flt.R", "s0_2_outcome.R", "s0_3_lifestyle_36vars.R", "s0_4_prepare_data.R", "runtime.R", "r_runtime.sh", "extract_tab.py"]),
            (shared, ["pheno.R", "icd_panel.R", "0os.sh", "0os.R"]),
            (ygb/"Rdata", ["all.rds", "icd10.code0.rds", "icd10.date0.rds"]),
            (ygb/"rap", ["flt.tab.gz", "behavioral.tab.gz", "cmd_anthropometry_lifestyle.tab.gz"]),
            (ygb/"common", ["flt.lst", "behavioral.lst", "cmd_anthropometry_lifestyle.lst", "icd10.lst"])):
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


if __name__ == "__main__": unittest.main()
