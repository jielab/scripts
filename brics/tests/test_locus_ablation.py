"""Tiny split-family data validate ablation masks, locked labels and paired loss estimates."""
from pathlib import Path
from types import SimpleNamespace
import json
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT / "controls"))
import locus_ablation as ab
from core2 import atomic_table, atomic_json, stamp
from universal_blocks import region_atlas


class LocusTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / "main"
        self.h = self.root / "ldl"
        self.src = self.h / "single.blocks"
        self.src.mkdir(parents=True)
        rng = np.random.default_rng(21)
        self.n, k = 144, 16
        self.co = pd.DataFrame(dict(id=list(map(str, range(self.n))), group_id=np.repeat(np.arange(self.n//2),2),
                                     age=rng.integers(30, 73,self.n), sex=rng.integers(0,2,self.n),
                                     role=np.repeat(["train","tune","calibration","test"], [72,24,24,24]),
                                     ancestry=["EUR","SAS"]*(self.n//2)))
        self.x = (rng.normal(size=(self.n,k)) * np.linspace(9, 1, k)).astype("float32")
        self.y = 2*self.x[:,0] - self.x[:,1] + rng.normal(size=self.n)
        co = self.co
        atomic_table(co, self.h / "cohort/participants.tsv.gz")
        self.dev = pd.DataFrame({"id":co.id, "y":np.where(co.role == "test", np.nan, self.y)})
        atomic_table(self.dev, self.h / "cohort/ldl.development.tsv.gz")
        self.test_labels = pd.DataFrame({"id":co.id[co.role=="test"], "y":self.y[co.role=="test"]})
        cat = pd.DataFrame(dict(feature_index=np.arange(k),block_id=["b"+str(i) for i in range(k)],
                               chrom38=19,start38=np.arange(k)*10,end38=(np.arange(k)+1)*10,n_snps=4,map="SINGLE"))
        atomic_table(cat, self.src/"features.tsv")
        atomic_table(region_atlas(self.x, cat, np.flatnonzero(co.role=="train")), self.src/"atlas.tsv")
        atomic_table(co[["id"]], self.src/"ids.tsv")
        np.save(self.src/"scores.npy", self.x)
        atomic_json({"uncompressed_sha256":"fixture"},self.src/"weight_spec.json")
        baseline = pd.DataFrame({"id":co.id, "single.global.prediction":rng.normal(size=self.n),
                                 "single.regional.prediction":rng.normal(size=self.n)})
        atomic_table(baseline, self.h/"single.stack/predictions.tsv.gz")
        cfg = {"benchmark":{"oof_folds":3},"cohort":{"seed":4, "validation_status":"synthetic"},
               "block_models":{"alpha_values":[.5], "nlambda":8, "maxit":100000},
               "tools":{"rscript":"Rscript"},"discovery":{"kind":"independent_cs","score_name":"cs.EUR"}}
        for stage in ["cohort","single.blocks","single.stack"]:
            atomic_json({"inputs":{"settings":cfg,"parents":[]},
                         "outputs":[stamp(f) for f in (self.h/stage).glob("*") if f.is_file()]},
                        self.h / "state" / (stage+".json"))
        self.opts = SimpleNamespace(cores=1, interval="chr19:10-20", rscript="Rscript")
        self.env = patch.dict(os.environ, {})
        self.env.start()
        self.addCleanup(self.env.stop)

    def run_check(self):
        co, pred, atlas, _ = ab.fit_scenarios(self.opts,self.root,"ldl",{})
        self.assertEqual(atlas.only_interval.sum(),1)
        self.assertEqual(atlas.loc[atlas.only_interval,"block_id"].item(),"b1")
        self.assertEqual(atlas.drop_top10.sum(),6)
        self.assertNotIn("only_top1.regional", pred)
        self.assertFalse((self.h/"cohort/_private").exists())
        test = co.role.eq("test")
        perf, pairs = ab.evaluate("ldl",co,pred,self.test_labels,12,15)
        table = pairs.query('ancestry=="ALL" and scenario=="drop_top10"').set_index("contrast")
        y = self.test_labels.y.to_numpy()
        arm_loss = lambda key: np.mean((y - pred[key][test])**2)
        baseline = arm_loss("intact.regional")-arm_loss("intact.global")
        delta = arm_loss("drop_top10.regional")-arm_loss("drop_top10.global")
        self.assertAlmostEqual(float(table.loc["regional_minus_global_change_from_intact","difference"]),delta-baseline)
        self.assertTrue(perf[perf.ancestry.eq("ALL")].n_evaluable.eq(len(y)).all())
        again = ab.fit_scenarios(self.opts,self.root,"ldl",{})[1]
        for name in pred:
            np.testing.assert_array_equal(again[name], pred[name])

    def test_three_block_chr19_masks_after_reordering(self):
        a=pd.DataFrame(dict(chrom38=[19,19,19,1],start38=[44935569,43452809,44538777,2],
          end38=[46005096,44538508,44935569,5],variance_share=[.1,.2,.4,.3]))
        m=ab.ldl_region_masks(a)
        np.testing.assert_array_equal(m['correct_chr19_flanks'],[1,1,0,0])
        np.testing.assert_array_equal(m['correct_outside_center'],[1,1,0,1])
        np.testing.assert_array_equal(m['drop_chr19_triplet'],[0,0,0,1])
        with self.assertRaisesRegex(ValueError,'chr19'):
            ab.ldl_region_masks(a.iloc[1:])

    def test_mock_solver(self):
        # Keep all project fitting/OOF/IO/evaluation code active. Only R solver is a test double.
        def solver(x, transform, y, base, oof, train, tune, binary, output, *args):
            self.assertFalse(np.isfinite(y[self.co.role.eq("test")]).any())
            a = transform.rows(x, train)
            a = np.column_stack([np.ones(len(train)),a])
            coef = np.linalg.solve(a.T@a+np.eye(a.shape[1]),a.T@(y[train]-oof[train]))
            output.mkdir(parents=True,exist_ok=True)
            return {"kind":"glmnet", "coef":coef, "blend":1., "link":False, "fit":{"train_n":len(train)}}
        with patch("twin_support.fit_glmnet",side_effect=solver):
            self.run_check()

    def test_full_score_preserved_and_pc_sensitivity(self):
        from benchmark2 import CalibratedModel
        from universal_blocks import BASE_COLS, global_design
        c=self.co.copy()
        rng=np.random.default_rng(314)
        for k in range(20):c[f"PC{k+1}"]=rng.normal(size=self.n)
        atomic_table(c,self.h/"cohort/participants.tsv.gz")
        m=CalibratedModel(BASE_COLS,"continuous",1.)
        z=global_design(c,self.x.sum(axis=1,dtype=float))
        keep=c.role.eq("train")
        expected=m.fit(z.loc[keep],self.y[keep]).predict(z)
        atomic_table(pd.DataFrame({"id":c.id,"single.global.prediction":expected,
            "single.regional.prediction":expected}),self.h/"single.stack/predictions.tsv.gz")
        for key,folder in [("cohort","cohort"),("single.stack","single.stack")]:
            path=self.h/"state"/(key+".json")
            d=json.loads(path.read_text())
            d["outputs"]=[stamp(v["path"]) for v in d["outputs"]]
            atomic_json(d,path)
        def solver(x,transform,y,base,oof,train,tune,binary,output,*args):
            self.assertFalse(np.isfinite(y[c.role.eq("test")]).any())
            output.mkdir(parents=True,exist_ok=True)
            return dict(kind="glmnet",coef=np.zeros(len(transform.active)+1),blend=0.,link=False,fit={})
        self.opts.interval=None
        with patch("twin_support.fit_glmnet",side_effect=solver):
            people,pred,atlas,_=ab.fit_scenarios(self.opts,self.root,"ldl",{})
        self.assertTrue((atlas.correct_top10 != atlas.correct_rest).all())
        self.assertEqual(int(atlas.drop_top4.sum()),12)
        for k in ("correct_rest.global","correct_top10.global"):
            np.testing.assert_allclose(pred[k],expected)
        self.assertFalse(np.allclose(pred["adjust_pc20.global"],expected))
        self.assertIn("adjust_pc20_drop_top10.regional",pred)
        tbl=ab.paired_prediction("ldl",people,pred,self.test_labels)
        row=tbl.query("scenario=='adjust_pc20_drop_top10' and ancestry=='ALL'").iloc[0]
        self.assertEqual(row.paired_reference,"adjust_pc20")
        eff=ab.paired_prediction("ldl",people,pred,self.test_labels)
        np.testing.assert_allclose(eff.gain,0,atol=1e-12)
        self.assertFalse((self.h/"cohort/_private").exists())
    def test_binary_paired_gain_and_difference(self):
        roster=self.co
        test=roster.role.eq("test").to_numpy()
        labels=self.test_labels.copy()
        labels["y"]=np.tile([0,1,1,0],6)
        y=labels.y.values
        full=np.zeros(self.n)
        full[test]=y
        model={"intact.global":np.full(self.n,.5),"intact.regional":full,
               "restricted.global":np.full(self.n,.5),"restricted.regional":1-full}
        rows=ab.paired_prediction("t2dm",roster,model,labels).query("ancestry=='ALL'").set_index("scenario")
        self.assertAlmostEqual(rows.loc["intact","gain"],.5)
        self.assertAlmostEqual(rows.loc["restricted","gain_minus_intact"],-1.)
    @unittest.skipUnless(shutil.which("Rscript"), "requires the project R/glmnet environment")
    def test_real_glmnet(self):
        self.run_check()


if __name__ == "__main__":
    unittest.main()
