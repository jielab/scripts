"""Exercise the real paper metrics on tiny masked exports and incompatible rosters."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f"))
from core2 import atomic_json, atomic_table, stamp
from file_state import file_record
from trait_paper import prsformer_report


class PaperPRSformerTest(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / "main"
        roles = ["train"] * 4 + ["tune"] * 2 + ["calibration"] * 4 + ["test"] * 10
        ids = [str(100 + i) for i in range(len(roles))]
        self.roster = pd.DataFrame(dict(id=ids, group_id=ids, role=roles, ancestry="EUR", age=np.arange(20) + 40))
        self.cfg = {"evaluation": {"bootstrap": 50}, "cohort": {"seed": 143}, "benchmark": {"covariates": ["age"]}}

    def create(self, trait):
        d = self.roster
        test = d.role.eq("test").to_numpy()
        held = d.role.isin(["calibration", "test"]).to_numpy()
        binary = trait == "t2dm"
        y = (np.arange(len(d)) % 2).astype(float) if binary else np.linspace(1.7, 4.2, len(d))
        raw_p = .2 + .61 * y if binary else y + .11
        base = np.full(len(d), .48 if binary else 3.)
        source = self.root.parent / "4.prsformer"
        datafile = source / "tmp" / trait / "data.tsv.gz"
        prep = d.rename(columns={"id": "eid", "group_id": "group", "role": "brics_role", "ancestry": "target"}).copy()
        prep["split"] = prep.brics_role.map({"train": "train", "tune": "validation", "calibration": "test", "test": "test"})
        prep[trait] = np.where(held, np.nan, y)
        atomic_table(prep, datafile)
        atomic_json({"traits": [trait], "covariates": ["age"], "outputs": {"data": stamp(datafile)},
                     "shape": [len(d), 100], "small_data_experiment": False}, datafile.parent / "preparation.json")
        with_raw = source / "main" / trait
        rawfile = with_raw / "test_predictions.tsv.gz"
        raw = pd.DataFrame({"eid": d.id[held], "split": "test", "trait": trait, "y": np.nan,
                            "prediction": raw_p[held], "baseline": base[held]})
        atomic_table(raw.iloc[::-1], rawfile)
        atomic_json({"worker_command": ["python", "prsformer.py", "train", "--data", str(datafile)]}, with_raw / "adapter.json")
        atomic_json({"outputs_file_record": {rawfile.name: file_record(rawfile)},
                     "inputs": {"data_file_record": file_record(datafile)}}, with_raw / "evaluation.json")
        exported = with_raw / "prsformer.predictions.tsv.gz"
        records = d[["id"]].assign(**{"prsformer.prediction": np.where(held, raw_p, np.nan)})
        atomic_table(records.iloc[::-1], exported)
        atomic_json({"source": stamp(rawfile), "status": "predicted", "predictions": {trait: str(exported)}},
                    source / "qc" / f"export-{trait}.json")
        self.args = [self.cfg, self.root, trait, d.copy(), np.where(test, np.nan, y), y[test], {"covariate": base, "single.stack": base}]
        self.exported = exported

    def test_absent(self):
        data = prsformer_report(self.cfg, self.root, "height", self.roster, None, None, {})
        self.assertEqual(data["prsformer_status"].status.iloc[0], "no_completed_export")

    def test_quantitative_and_binary_with_reordered_ids(self):
        for trait in ("ldl", "t2dm"):
            with self.subTest(trait=trait):
                self.create(trait)
                data = prsformer_report(*self.args)
                status = data["prsformer_status"].iloc[0]
                self.assertEqual(status.status, "evaluated", status.detail)
                self.assertEqual(status.test_evaluable, 10)
                self.assertEqual(set(data["prsformer_contrasts"].reference), {"covariate", "single.stack", "prsformer.covariate"})
                expected_loss = (.2 ** 2 + .19 ** 2) / 2 if trait == "t2dm" else .11 ** 2
                self.assertAlmostEqual(data["prsformer_performance"].primary_loss.iloc[0], expected_loss)

    def test_legacy_worker_pair_without_receipt(self):
        self.create("height")
        folder=self.root.parent/"4.prsformer"
        (folder/"qc/export-height.json").unlink()
        self.args[-1].update({"single.regional":self.args[-1]["single.stack"],
                              "single.global":self.args[-1]["single.stack"]})
        d=prsformer_report(*self.args)
        self.assertEqual(d["prsformer_status"].iloc[0].evidence,"validated_worker_outputs")
        row=d["prsformer_comparison"].query("ancestry=='ALL' and comparator=='single.regional'").iloc[0]
        raw=d["prsformer_contrasts"].query("ancestry=='ALL' and reference=='single.regional' and metric=='predictive_R2'").iloc[0]
        self.assertAlmostEqual(row.comparator_minus_prsformer,-raw.difference)
        self.assertAlmostEqual(row.high,-raw.ci_low)
        self.assertAlmostEqual(row.low,-raw.ci_high)
        (folder/"tmp/height/preparation.json").unlink()
        self.assertEqual(prsformer_report(*self.args)["prsformer_status"].iloc[0].status,"incompatible_export")

    def test_optional_read_only_cli(self):
        import os, subprocess
        self.create("height")
        h=self.root/"height"/"cohort"
        atomic_table(self.roster,h/"participants.tsv.gz")
        atomic_table(self.roster[["id"]].assign(y=self.args[4]),h/"height.development.tsv.gz")
        config=self.root.parent/"check.json"
        atomic_json(self.cfg,config)
        cli=[str(Path(__file__).resolve().parents[1]/"brics.paper.sh"),"check-prsformer",
             "--analysis-root",str(self.root.parent),"--config",str(config),"--traits","height"]
        frozen=lambda: {str(x):x.stat().st_mtime_ns for x in self.root.parent.rglob("*")}
        before=frozen()
        env=dict(os.environ,BRICS_PYTHON=sys.executable)
        ready=subprocess.run(cli,capture_output=True,text=True,env=env,cwd=self.tmp.name)
        self.assertEqual(ready.returncode,0,ready.stderr+ready.stdout)
        self.assertIn("height | ready",ready.stdout)
        self.assertEqual(before,frozen())
        self.assertFalse((h/"_private").exists())
        self.exported.unlink()
        missing=subprocess.run(cli,capture_output=True,text=True,env=env,cwd=self.tmp.name)
        self.assertNotEqual(missing.returncode,0)
        self.assertIn("incompatible_export",missing.stdout)

    def test_inconsistent_existing_receipt_never_falls_back(self):
        self.create("ldl")
        atomic_json({"status":"unfinished"},self.root.parent/"4.prsformer/qc/export-ldl.json")
        result=prsformer_report(*self.args)
        self.assertEqual(list(result),["prsformer_status"])
        self.assertEqual(result["prsformer_status"].iloc[0].status,"incompatible_export")

    def test_clean_root_without_main_three_trait_cli(self):
        import os,subprocess
        for trait in ("height","ldl","t2dm"): self.create(trait)
        base=self.root.parent
        self.assertFalse(self.root.exists())
        config=base/"check.json"
        atomic_json(dict(self.cfg,traits=["height","ldl","t2dm"]),config)
        cli=[str(Path(__file__).resolve().parents[1]/"brics.paper.sh"),"check-prsformer",
             "--config",str(config),"--analysis-root",str(base)]
        env=dict(os.environ,BRICS_PYTHON=sys.executable)
        before={str(x):x.stat().st_mtime_ns for x in base.rglob("*")}
        result=subprocess.run(cli,env=env,capture_output=True,text=True,cwd=self.tmp.name)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertIn(f"analysis_root={base}",result.stdout)
        for trait in ("height","ldl","t2dm"):
            self.assertIn(f"{trait} | export_ok",result.stdout)
        self.assertNotIn("| ready |",result.stdout)
        self.assertFalse(self.root.exists())
        self.assertEqual(before,{str(x):x.stat().st_mtime_ns for x in base.rglob("*")})
        wrong=subprocess.run(cli[:-1]+[str(base/"absent")],env=env,capture_output=True,text=True,cwd=self.tmp.name)
        self.assertEqual(wrong.returncode,1)
        self.assertIn("missing_root",wrong.stdout)
        self.assertFalse((base/"absent").exists())

    def test_missing_main_cannot_disable_export_validation_or_enable_scoring(self):
        self.create("height")
        trial=[self.cfg,self.root,"height",None,None,None,{}]
        state=lambda:prsformer_report(*trial,check_only=True)["prsformer_status"].iloc[0].status
        self.assertEqual(state(),"export_ok")
        self.assertEqual(prsformer_report(*trial)["prsformer_status"].iloc[0].status,"incompatible_export")
        altered=pd.read_csv(self.exported,sep="\t")
        altered.loc[altered.id.eq(118),"prsformer.prediction"]=999.
        atomic_table(altered,self.exported)
        self.assertEqual(state(),"incompatible_export")
        self.exported.unlink()
        self.assertEqual(state(),"incompatible_export")

    def test_partial_cohort_and_cleanup_dependency(self):
        self.create("ldl")
        def status():return prsformer_report(self.cfg,self.root,"ldl",self.roster,None,None,{},check_only=True)["prsformer_status"].iloc[0].status
        self.assertEqual(status(),"export_ok")
        self.root.mkdir(exist_ok=True)
        other=self.root/"cached.tsv.gz"
        self.exported.rename(other)
        self.exported.symlink_to(other)
        self.assertEqual(status(),"depends_on_old_output")

    def test_workbook_and_three_trait_publication(self):
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"publication"))
        import prsformer_summary as summary
        from trait_figures import save,axes
        import matplotlib.pyplot as plt
        import json
        testroot=self.root.parent
        src=testroot/"summary";src.mkdir()
        rows=[]
        traits=["height","ldl","t2dm"]
        for trait in traits:
            self.create(trait)
            testmask=self.roster.role.eq("test").to_numpy()
            original=self.args[-1]["covariate"].copy()
            self.args[-1].update({k:original for k in summary.FOCUS})
            all_rows=prsformer_report(*self.args)
            self.assertEqual(all_rows["prsformer_status"].iloc[0].status,"evaluated")
            folder=testroot/"paper"/trait;folder.mkdir(parents=True)
            fig,ax=axes("Test",1)
            save(folder,"Figs1",fig,{"trait":trait},"Test of paired publication",**all_rows)
            y=self.args[5]
            m="auroc" if trait=="t2dm" else "r2"
            score=.5 if m=="auroc" else 1-np.mean((original[testmask]-y)**2)/np.var(y)
            for k in summary.FOCUS:
                rows.append(dict(trait=trait,method=k,ancestry="ALL",n_evaluable=10,**{m:score}))
        base=pd.DataFrame(rows)
        x=summary.aggregate(testroot,traits,src,base)
        with pd.ExcelWriter(testroot/"summary.xlsx",engine="openpyxl") as wr:summary.workbook(wr,x)
        table=pd.read_excel(testroot/"summary.xlsx","PRSformer")
        self.assertEqual(len(table.query("ancestry=='ALL' and comparator=='single.regional'")),3)
        self.assertEqual(len(summary.lines(src)),15)
        self.assertEqual(set(x['prsformer_status'].status),{"evaluated"})
        base.loc[0,"n_evaluable"]=9
        with self.assertRaisesRegex(ValueError,"denominator"):summary.aggregate(testroot,traits,src,base)

    def test_different_training_role_must_exclude_export(self):
        self.create("ldl")
        self.args[3].loc[[0, 6], "role"] = ["calibration", "train"]
        data = prsformer_report(*self.args)
        self.assertEqual(list(data), ["prsformer_status"])
        self.assertEqual(data["prsformer_status"].status.iloc[0], "incompatible_export")

    def test_masked_test_predictions_or_stale_values_cannot_enter_comparison(self):
        self.create("t2dm")
        out = pd.read_csv(self.exported, sep="\t")
        out.loc[out.id.eq(118), "prsformer.prediction"] = np.nan
        atomic_table(out, self.exported)
        data = prsformer_report(*self.args)
        self.assertEqual(data["prsformer_status"].status.iloc[0], "incompatible_export")


if __name__ == "__main__":
    unittest.main()
