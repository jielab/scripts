import sys
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

here = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(here), str(here.parent/"f")]
from core2 import atomic_table, group_fraction
from map_control import partition, make_matrix, map_evaluation
from predictability import auc_influence, cluster_ci, count_analysis, select_low, tie_hash


class Controls(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.home = self.root/"ldl"
        self.out = self.root/"tables"
        self.out.mkdir()

    def write(self, values, path):
        atomic_table(pd.DataFrame(values), self.home/path)

    def test_auc_matches_midrank_and_family_difference_ci(self):
        outcome = np.array([1,1,0,0,1,0],bool)
        score = np.array([-.1,.3,-.1,.5,2,2])
        auc, infl = auc_influence(outcome,score)
        self.assertAlmostEqual(auc,roc_auc_score(outcome,score))
        self.assertAlmostEqual(infl.sum(),0)
        groups = ["a","b","b","c","d","a"]
        self.assertEqual(cluster_ci(0.,infl-infl,groups),(0.,0.))
        self.assertTrue(np.isnan(auc_influence(np.zeros(4),np.arange(4))[0]))

    def test_tie_policy_is_locked_and_batch_invariant(self):
        ids = np.array(["s"+str(i) for i in range(200)])
        cal = np.arange(200)<100
        score = np.zeros(200)
        tie = tie_hash(ids,77)
        selected, cutoff, key = select_low(score,tie,cal,.20)
        self.assertEqual(selected[cal].sum(),20)
        self.assertEqual(cutoff,0)
        self.assertTrue(np.array_equal(selected[100:],tie_hash(ids[100:],77)<=key))

    def roster(self, binary):
        n=240
        ids=np.array([f"{k:06}" for k in range(n)])
        people=pd.DataFrame(dict(id=ids,fid=ids,iid=ids,
             role=np.repeat(["train","tune","calibration","test"],60),
             group_id=[str(i//2) for i in range(n)],ancestry=np.tile(["EUR","SAS"],n//2)))
        self.write(people,"cohort/participants.tsv.gz")
        rng=np.random.default_rng(39)
        p=rng.uniform(size=n)
        y=(rng.uniform(size=n)<p).astype(float) if binary else p+rng.normal(size=n)
        y[-2]=np.nan
        is_test=people.role.eq("test")
        self.write(dict(id=ids[~is_test],y=y[~is_test]),"cohort/ldl.development.tsv.gz")
        self.write(dict(id=ids[is_test],y=y[is_test]),"cohort/_private/ldl.test.tsv.gz")
        self.write({"id":ids,"single.regional.prediction":p},"single.stack/predictions.tsv.gz")
        self.write(dict(id=ids,role=people.role,twin_count=rng.integers(0,4,n),
            forecast_risk_only=p*(1-p),forecast_risk_plus_count=rng.uniform(size=n)),"abm/predictability.tsv.gz")
        return people,p,y

    def test_dispersion_rule_blind_to_held_out_outcomes(self):
        people,p,y=self.roster(binary=True)
        paths=[]
        for k in range(3):
            path=self.root/f"seed-{k}"
            path.mkdir()
            df=pd.DataFrame({"id":people.id,"control.regional":p**(k+1)}).iloc[::-1]
            atomic_table(df,path/"predictions.tsv.gz")
            paths.append(path)
        count_analysis(self.home,self.out,"ldl",17,True,paths)
        before=(self.out/"predictability.rules.tsv").read_bytes()
        v=pd.read_csv(self.out/"predictability.discrimination.tsv",sep="\t")
        a=v.query("score=='map_sd' and stratum=='ALL'").iloc[0]
        b=v.query("score=='negative_count' and stratum=='ALL'").iloc[0]
        self.assertAlmostEqual(a.delta_auc_vs_low_count,a.auc-b.auc)
        test=people.role.eq("test")
        self.write(dict(id=people.id[test],y=1-y[test]),"cohort/_private/ldl.test.tsv.gz")
        count_analysis(self.home,self.out,"ldl",17,True,paths)
        self.assertEqual(before,(self.out/"predictability.rules.tsv").read_bytes())

    def test_held_out_truth_changes_no_rule(self):
        people,p,y=self.roster(binary=True)
        count_analysis(self.home,self.out,"ldl",17,True)
        rule=self.out/"predictability.rules.tsv"
        before=rule.read_bytes()
        roc=pd.read_csv(self.out/"predictability.discrimination.tsv",sep="\t")
        self.assertTrue({"ALL","case","control","ancestry=EUR","ancestry=SAS"}<=set(roc.stratum))
        pooled=roc.loc[roc.stratum.eq("ALL")]
        self.assertTrue(pooled.n_evaluable.eq(59).all())
        self.assertTrue(pooled.n_roster.eq(60).all())
        test=people.role.eq("test")
        self.write(dict(id=people.id[test],y=1-y[test]),"cohort/_private/ldl.test.tsv.gz")
        count_analysis(self.home,self.out,"ldl",17,True)
        self.assertEqual(before,rule.read_bytes())
        cal=people.role.eq("calibration") & (group_fraction(people.group_id,17,"twin-error-calibration")>=.5)
        self.assertAlmostEqual(pooled.high_error_cutoff.iloc[0],np.quantile((p[cal]-y[cal])**2,.80,method="higher"))

    def test_count_only_normal_entry_and_reuse(self):
        from core2 import atomic_json, stamp
        people, p, y = self.roster(binary=False)
        base = self.root/"analysis"
        home = base/"main"/"ldl"
        home.parent.mkdir(parents=True)
        self.home.rename(home)
        self.home = home
        settings = dict(tools=dict(plink="plink2",rscript="Rscript"),
                        cohort=dict(seed=33,validation_status="fixture"),outcome_types={"ldl":"continuous"})
        stages = {"cohort":([],list((home/"cohort").rglob("*.gz"))),
            "single.blocks":(["cohort"],[]), "single.stack":(["single.blocks"],[home/"single.stack/predictions.tsv.gz"]),
            "abm":(["single.stack"],[home/"abm/predictability.tsv.gz"])}
        for name,(parents,outputs) in stages.items():
            atomic_json(dict(inputs=dict(settings=settings,parents=[stamp(home/"state"/(a+".json")) for a in parents]),
                            outputs=[stamp(path) for path in outputs]),home/"state"/(name+".json"))
        script=here.parent/"f"/"brics.controls.sh"
        cmd=[str(script),"run","--traits","ldl","--analysis","count","--submit","local","--analysis-root",str(base)]
        env=dict(os.environ,BRICS_PYTHON=sys.executable)
        subprocess.run(cmd,env=env,check=True,capture_output=True,text=True)
        parent=base/"controls/ldl"
        files=pd.read_csv(parent/"index.tsv",sep="\t")
        path=parent/files.loc[files.filename.eq("predictability.discrimination.tsv"),"path"].iloc[0]
        self.assertTrue(path.is_file())
        saved=path.stat().st_mtime_ns
        subprocess.run(cmd,env=env,check=True,capture_output=True,text=True)
        self.assertEqual(saved,path.stat().st_mtime_ns)

    def test_joint_controls_write_aggregates_without_person_rows(self):
        import json,run
        from core2 import atomic_json,stamp
        people,p,y=self.roster(binary=False)
        base=self.root/"analysis"
        h=base/"main/ldl"
        h.parent.mkdir(parents=True)
        self.home.rename(h)
        cfg=dict(tools=dict(plink="plink2",rscript="Rscript"),
                 cohort=dict(seed=17,validation_status="fixture"),outcome_types={"ldl":"continuous"})
        for k,prev in [("cohort",[]),("single.blocks",["cohort"]),("single.stack",["single.blocks"]),("abm",["single.stack"])]:
            atomic_json(dict(inputs=dict(settings=cfg,parents=[stamp(h/"state"/(v+".json")) for v in prev]),
                             outputs=[]),h/"state"/(k+".json"))
        def fake_fit(config,home,stage,seed):
            offset=.1 if config["dispersed_control"] else 0
            atomic_table(pd.DataFrame({"id":people.id,"control.regional":p+offset}),stage/"predictions.tsv.gz")
            atomic_table(pd.DataFrame({"chrom":[1],"n_bins":[3]}),stage/"boundary_overlap.tsv")
        opts=dict(root=str(base),trait="ldl",cores=1,plink_memory_mb=100,analysis="all",seeds=[7,9,11])
        with patch("map_control.fit_map",side_effect=fake_fit) as mocked,patch.dict(os.environ,{}):
            run.work(opts)
            run.work(opts)
            self.assertEqual(mocked.call_count,6)
        daily=base/"controls"/"ldl"
        self.assertFalse(list(daily.rglob("predictions.tsv.gz")))
        self.assertEqual(len(list((h/"_private").rglob("predictions.tsv.gz"))),6)
        spans=pd.read_csv(daily/"summary/contiguous_vs_dispersed.tsv",sep="\t")
        self.assertEqual(len(spans.query("metric=='MSE' and stratum=='ALL'")),3)
        self.assertEqual(len(pd.read_csv(daily/"index.tsv",sep="\t")),12)

    def test_test_leak_rejected(self):
        people,p,y=self.roster(binary=False)
        self.write(dict(id=people.id,y=y),"cohort/ldl.development.tsv.gz")
        with self.assertRaisesRegex(ValueError,"TEST"):
            count_analysis(self.home,self.out,"ldl",17,False)

    def test_map_comparison_uses_mean_losses_not_ensemble(self):
        people,p,y=self.roster(binary=False)
        paths=[]
        for i,offset in enumerate([-.5,.5]):
            path=self.root/f"m{i}"
            atomic_table(pd.DataFrame({"id":people.id,"control.regional":p+offset}),path/"predictions.tsv.gz")
            paths.append(path)
        map_evaluation(self.home,paths,[1,2],self.out,False)
        data=pd.read_csv(self.out/"map.paired.tsv",sep="\t")
        row=data.loc[(data.stratum=="ALL") & (data.metric=="MSE") & (data.seed=="mean_of_map_losses")].iloc[0]
        self.assertEqual(row.n,59)
        self.assertAlmostEqual(row.native_minus_control,-.25)
        self.assertAlmostEqual(row.low,-.25)

    def test_rebinning_preserves_each_person_sum_and_covered_variant_universe(self):
        cohort=pd.DataFrame(dict(id=["01","02","03","04"],fid=["1"]*4,iid=list("abcd"),group_id=list("abcd"),
                                 role=["train","tune","calibration","test"],ancestry=["EUR"]*4))
        self.write(cohort,"cohort/participants.tsv.gz")
        self.write(dict(id=cohort.id),"single.blocks/ids.tsv")
        sizes=np.array([1,4,0,2,3])
        blocks=np.array([f"b{k}" for k in range(len(sizes))])
        catalog=pd.DataFrame(dict(chrom38=1,start38=np.arange(5)*10,feature_index=np.arange(5),
                                  block_id=blocks,n_snps=sizes,map="SINGLE"))
        self.write(catalog,"single.blocks/features.tsv")
        n=sizes.sum()
        rng=np.random.default_rng(7)
        target=np.array([f"s{i:03}" for i in range(n)])
        genotype=pd.DataFrame(rng.integers(0,3,(4,n)).astype(float),columns=target)
        genotype.iloc[2,1]=np.nan
        freq=np.repeat(.45,n)
        dosage=genotype.fillna(pd.Series(2*freq,index=target))
        beta=np.linspace(-.3,.4,n); offset=np.linspace(-.1,.2,n)
        w=pd.DataFrame(dict(CHR=1,BP38=np.arange(1,n+1),TARGET_ID=target,A1="G",A2="T",BETA=beta,
                            OFFSET=offset,TRAIN_ALT_FREQ=freq,block_id=np.repeat(blocks,sizes)))
        gap=w.iloc[[0]].assign(TARGET_ID="excluded",block_id=None,BETA=999)
        self.write(pd.concat([w,gap]),"single.blocks/allelic_weights.tsv.gz")
        total=dosage.to_numpy()*beta+offset
        feat=np.column_stack([total[:,w.block_id==b].sum(axis=1) for b in blocks])
        np.save(self.home/"single.blocks/scores.npy",feat.astype("float32"))
        cfg=dict(runtime=dict(plink="plink2",plink_memory_mb=8192,threads=1),
                 inputs=dict(genotype_dir="pgen"),scoring=dict(batch_size=2))
        def score(prefix, roster, weights, names, keep, train_keep, work, frequencies, **kw):
            self.assertTrue(Path(keep).exists())
            f=pd.read_csv(frequencies,sep="\t").set_index("ID")
            g=genotype.loc[:,weights.TARGET_ID].fillna(2*f.ALT_FREQS)
            return g.to_numpy() @ weights[names].to_numpy()
        stage=self.root/"m";stage.mkdir()
        scratch=self.root/"w";scratch.mkdir()
        def make_freq(prefix,train_keep,extract,dest,**opts):
            path=Path(str(dest)+".afreq")
            frame=pd.DataFrame(dict(ID=target,REF="T",ALT="G",ALT_FREQS=freq))
            frame.to_csv(path,sep="\t",index=False)
            return path
        with patch("genomics.score_batch",score), patch("genomics.ensure_frequencies",make_freq):
            mat,sums,new,err=make_matrix(cfg,self.home,stage,scratch,104729)
        self.assertLess(err,1e-5)
        np.testing.assert_allclose(sums,mat.sum(axis=1),atol=1e-6)
        np.testing.assert_equal(np.sort(new.n_snps),np.sort(sizes))
        assigned=pd.read_csv(stage/"variant_bins.tsv.gz",sep="\t")
        self.assertEqual(set(assigned.target_id),set(target))
        self.assertEqual(assigned.native_block.nunique(),4)
        self.assertTrue((pd.read_csv(stage/"boundary_overlap.tsv",sep="\t").eval(
            "shared_internal_cuts < native_internal_cuts")).all())

    def test_dispersed_same_sizes_different_membership(self):
        sizes=np.array([7,0,11,2,10,23])
        ids=["b"+str(i) for i in range(len(sizes))]
        f=pd.DataFrame(dict(n_snps=sizes,block_id=ids))
        w=pd.DataFrame(dict(BP38=np.arange(sizes.sum()),TARGET_ID=list(map(str,range(sizes.sum()))),
                            block_id=np.repeat(ids,sizes)))
        a,b,_=partition(w,f,1,104729)
        c,d,_=partition(w,f,1,104729,True)
        np.testing.assert_array_equal(b.n_snps,d.n_snps)
        np.testing.assert_array_equal(a.TARGET_ID,c.TARGET_ID)
        np.testing.assert_array_equal(np.bincount(c.bin,minlength=len(sizes)),b.n_snps)
        self.assertFalse(np.array_equal(a.bin,c.bin))
    def test_paired_auc_control_mean(self):
        people,p,y=self.roster(binary=True)
        paths=[]
        for i,values in enumerate([p,1-p]):
            dest=self.root/("s"+str(i))
            atomic_table(pd.DataFrame({"id":people.id,"control.regional":values}),dest/"predictions.tsv.gz")
            paths.append(dest)
        map_evaluation(self.home,paths,[1,2],self.out,True)
        d=pd.read_csv(self.out/"map.paired.tsv",sep="\t")
        m=d.query("stratum=='ALL' and seed=='mean_of_map_aucs'").iloc[0]
        self.assertAlmostEqual(m.control,.5)
        map_evaluation(self.home,[paths[1]],[2],self.out,True,"local.tsv",comparator=paths[0])
        r=pd.read_csv(self.out/"local.tsv",sep="\t").query("stratum=='ALL' and seed=='mean_of_map_aucs'").iloc[0]
        self.assertAlmostEqual(r.native_minus_control,2*m.native_minus_control)
    def test_partition_invalid_weights_rejected(self):
        w=pd.DataFrame(dict(BP38=[1,2],TARGET_ID=["a","b"],block_id=["x","x"]))
        f=pd.DataFrame(dict(block_id=["x","y"],n_snps=[1,1]))
        with self.assertRaisesRegex(ValueError,"disagree"):
            partition(w,f,1,1)


if __name__=="__main__":
    unittest.main()
