"""Offline tests exercising the actual phase.sh and impute.sh comparison modes."""
import csv
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pgenlib as pg

ROOT=Path(__file__).resolve().parents[1]


def rows(p):
    with (gzip.open(p,"rt") if p.suffix==".gz" else p.open()) as f:
        return list(csv.DictReader(f,delimiter="\t"))


class Concordance(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory(prefix="YGB test ")
        self.addCleanup(t.cleanup)
        self.root=Path(t.name)
        self.data=self.root/"data"
        self.work=self.root/"work"
        self.env={k:v for k,v in os.environ.items() if not k.startswith(("IMP_","PHASE_","_OS_DEFAULT_","LSB_"))}
        self.env.update(IMP_DATA=str(self.data),ANALYSIS_ROOT=str(self.work),YGB_CONCORDANCE_PYTHON=sys.executable,
                        submit="local", SUBMIT="local",WORKFLOW_NEEDS_R="0")

    def write(self,group,ch,samples,sites):
        p=self.data/"38"/group/("chr"+ch)
        p.parent.mkdir(parents=True,exist_ok=True)
        phase=group.startswith("hap")
        p.with_suffix(".psam").write_text("#FID IID SEX\n"+"".join(f"{iid} {iid} {sex}\n" for iid,sex in samples))
        with p.with_suffix(".pvar").open("w") as out, pg.PgenWriter(
                os.fsencode(p.with_suffix(".pgen")),len(samples),variant_ct=len(sites),
                hardcall_phase_present=phase,dosage_present=not phase,nonref_flags=False) as w:
            out.write("##assembly=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\n")
            for i,(pos,ref,alt,calls) in enumerate(sites):
                label="chrX" if ch=="XY" else ch
                print(label,pos,group+str(i),ref,alt,sep="\t",file=out)
                if phase:
                    a=[-9 if x=="." else int(x) for gt in calls for x in (gt[0],gt[-1])]
                    w.append_partially_phased(np.array(a,np.int32),np.array(["|" in gt for gt in calls],np.uint8))
                else:
                    w.append_dosages(np.array(calls,dtype=np.float32))
        return p

    def call(self,mode,*args,fail=False):
        p=subprocess.run([ROOT/(mode+".sh"),"concordance","--submit","local",*args],
                         capture_output=True,text=True,cwd=self.root,env=self.env)
        if bool(p.returncode)!=fail: self.fail(p.stdout+p.stderr)
        return p

    def out(self,mode):
        return self.work/"ygb"/mode/"concordance"/"main"

    def test_phase_help(self):
        def help_text(*args):
            result = subprocess.run(["bash", str(ROOT/"phase.sh"), *args], env=self.env,
                                    text=True, capture_output=True, check=True)
            self.assertEqual(result.stderr, "")
            return result.stdout
        self.assertEqual(help_text(), help_text("-h"))
        comparison = help_text("concordance", "-h")
        self.assertNotIn("hap.SELF", comparison)
        self.assertIn("hap.LIFT", comparison)

    def test_orientation_and_coverage(self):
        ids=[("A",2),("B",2),("-1",0),("NEW",1)]
        rev=[("B",2),("redacted1",0),("A",2),("OLD",1)]
        a=["0|1","0|1","1|1","./."]
        b=["0|1","0|0","1|0","0|0"]
        self.write("hap","22",ids,[(p,"A","C",a) for p in [1,2,3,4,4,5,7]])
        y=self.write("hap.LIFT","22",rev,[(1,"A","C",b),(2,"A","C",b),
                    (3,"A","C",["1|0","0|0","1|0","0|0"]),(4,"A","C",b),
                    (5,"A","G",b),(6,"A","G",b),(7,"C","A",b)])
        self.call("phase","--chr","22,X","--block-size","1")
        root=self.out("phase")
        s,skip,tot=rows(root/"summary.tsv")
        self.assertEqual((s["shared_samples"],s["sites"],s["new_duplicate_keys"]),("2","3","1"))
        self.assertEqual((s["gt_concordance"],s["switches"],s["transitions"]),("1","1","4"))
        self.assertEqual(float(s["switch_concordance"]),0.75)
        self.assertEqual(skip["status"],"MISSING_BOTH")
        self.assertEqual(tot["shared_samples"],"NA")
        per=rows(root/"chr22/samples.tsv.gz")
        self.assertEqual([(r["row_lift"],r["switches"]) for r in per],[("3","0"),("1","1")])
        time=(root/"chr22/qc.json").stat().st_mtime_ns
        self.call("phase","--chr","22")
        self.assertEqual(time,(root/"chr22/qc.json").stat().st_mtime_ns)
        self.call("phase","--chr","22,X","--strict",fail=True)
        self.call("phase","--chr","22","--allow-swap")
        self.assertEqual(rows(root/"summary.tsv")[0]["swapped"],"1")
        self.call("phase","--chr","22","--summary-only",fail=True)
        y.with_suffix(".psam").write_text("#IID SEX\nA 2\nA 2\nB 2\nOLD 1\n")
        self.assertIn("Non-unique",self.call("phase","--chr","22",fail=True).stderr)

    def test_x_and_par(self):
        ids=[("M",1),("F",2),("U",0)]
        for g in ["hap","hap.LIFT"]:
            a=["0|1","0|1","0|1"]
            b=["1|0"]*3
            self.write(g,"X",ids,[(3000000,"A","G",a),(4000000,"G","T",a)])
            self.write(g,"XY",ids,[(10001,"A","G",a),(250000,"A","C",a),
                      (155701383,"A","G",b if g=="hap" else a),(156030895,"C","T",a)])
        self.call("phase","--chr","X,XY","--block-size","2")
        x,xy,tot=rows(self.out("phase")/"summary.tsv")
        self.assertEqual((x["gt_pairs"],x["unknown_x_sex"],x["male_het_new"],x["transitions"]),("2","1","2","1"))
        self.assertEqual((xy["shared_samples"],xy["transitions"],xy["switches"]),("3","6","3"))
        self.assertEqual((tot["transitions"],tot["switches"]),("7","3"))
        self.write("hap.LIFT","X",ids,[(10001,"A","C",a)])
        self.assertIn("partition",self.call("phase","--chr","X",fail=True).stderr)
        self.assertEqual(rows(self.out("phase")/"chrX/summary.tsv")[0]["transitions"],"1")

    def test_fractional_ds(self):
        ids=[("P",2),("Q",1),("R",2),("S",2)]
        old=[ids[i] for i in (3,2,0,1)]
        a=self.write("imp","22",ids,[(1,"A","C",[0.,0.25,1.,2.]),(2,"A","C",[0.,0.,0.,0.]),
                        (3,"C","G",[0.,1.,2.,-9]),(4,"C","A",[2.,2.,0.,1.])])
        self.write("imp.LIFT","22",old,[(1,"A","C",[2.,1.,0.,0.75]),(2,"A","C",[1.,1.,1.,1.]),
                        (3,"C","G",[-9,0.,2.,1.]),(4,"A","C",[1.,2.,0.,0.])])
        self.call("impute","--chr","22","--allow-swap")
        main=self.out("impute")
        site=rows(main/"chr22/variants.tsv.gz")
        self.assertEqual(len(site),4)
        self.assertAlmostEqual(float(site[0]["ds_r2"]),np.corrcoef([0,.25,1,2],[0,.75,1,2])[0,1]**2)
        self.assertEqual(site[1]["ds_r2"],"NA")
        self.assertAlmostEqual(float(site[2]["ds_r"]),-1)
        self.assertAlmostEqual(float(site[3]["ds_mae"]),0.)
        row=rows(main/"summary.tsv")[0]
        self.assertEqual((row["r2_sites"],row["ds_pairs"],row["negative_r_sites"]),("3","15","1"))
        self.assertAlmostEqual(float(row["ds_rmse"]),np.sqrt(12.25/15))
        self.assertEqual(sum(int(r["sites"]) for r in rows(main/"maf.tsv")),4)
        self.assertIn("differ",self.call("impute","--chr","22","--dir-lift",a.parent,fail=True).stderr)
        self.call("impute","--chr","22","--dir-work",a.parent/"tmp",fail=True)
        self.call("impute","--chr","22","--plan-only","--force")
        plan=next((main.parent/"jobs").glob("*/chr22.cmd"))
        self.assertIn("#BSUB -J conc.impute.chr22",plan.read_text())
        a.with_suffix(".psam").touch()
        proc=subprocess.run(["bash",plan],capture_output=True,text=True,env=self.env)
        self.assertNotEqual(proc.returncode,0)
        self.assertIn("changed",proc.stderr)

    def test_pvar_mixed_rows_and_same_position(self):
        ids=[("S1",2),("S2",2)]
        for group in ("hap","hap.LIFT"):
            p=self.data/"38"/group/"chr1"
            p.parent.mkdir(parents=True)
            p.with_suffix(".psam").write_text("#IID SEX\nS1 2\nS2 2\n")
            recs=[(1,"A","C"),(2,"A","G,C"),(3,"AT","A"),(4,"G","A"),(4,"G","T"),(5,"A","T")]
            if group=="hap.LIFT": recs[3],recs[4]=recs[4],recs[3]
            with p.with_suffix(".pvar").open("w") as out, pg.PgenWriter(
                    os.fsencode(p.with_suffix(".pgen")),len(ids),variant_ct=len(recs),
                    hardcall_phase_present=True,allele_ct_limit=3,nonref_flags=False) as w:
                print("#CHROM","POS","ID","REF","ALT",sep="\t",file=out)
                for bp,ref,alt in recs:
                    print(1,bp,".",ref,alt,sep="\t",file=out)
                    gt=[1,2,2,1] if "," in alt else ([1,0,0,0] if alt=="A" else [0,1,1,0])
                    w.append_alleles(np.array(gt,np.int32),all_phased=True)
        self.call("phase","--chr","1","--block-size","3")
        top=self.out("phase")
        s=rows(top/"summary.tsv")[0]
        self.assertEqual((s["new_multiallelic"],s["sites"],s["gt_pairs"],s["gt_concordance"]),("1","5","10","1"))
        self.assertEqual([int(i["row_lift"]) for i in rows(top/"chr1/variants.tsv.gz")],[1,3,5,4,6])
        self.assertEqual(s["switches"],"0")
        self.assertEqual(s["transitions"],"3")
        self.assertEqual(s["multi_match_sites"],"2")

    def test_exclude_palindromic_swaps_and_wrong_build(self):
        for g in ("imp","imp.LIFT"):
            ref,alt=("A","T") if g=="imp" else ("T","A")
            p=self.write(g,"22",[("S1",1),("S2",2),("S3",2)],[
                (1,ref,alt,[0.,1.,2.]),(2,"C","A",[1.,1.,2.])])
        self.call("impute","--chr","22","--allow-swap")
        s=rows(self.out("impute")/"summary.tsv")[0]
        self.assertEqual((s["sites"],s["swapped"],s["reversed_pairs"]),("1","0","1"))
        v=p.with_suffix(".pvar")
        v.write_text(v.read_text().replace("GRCh38","GRCh37"))
        self.assertIn("Non-GRCh38",self.call("impute","--chr","22",fail=True).stderr)

    def test_lsf_merge_and_restart(self):
        counter=self.root/"bsub.log"
        counter.touch()
        self.env.update(PATH=str(self.root)+":"+self.env["PATH"],MOCK_LOG=str(counter))
        scripts={"bsub": """#!/usr/bin/env bash
set -eu
id=$((1001+$(wc -l < "$MOCK_LOG")))
echo "$id $*" >> "$MOCK_LOG"
LSB_JOBID=$id bash >&2
echo "Job <$id> is submitted to queue <38>."
""","bjobs": """#!/usr/bin/env bash
for item in "$@"; do
  if [[ $item =~ ^[0-9]+$ ]]; then echo "$item DONE"; fi
done
"""}
        for name,cmd in scripts.items():
            fn=self.root/name
            fn.write_text(cmd)
            fn.chmod(0o700)
        for ch in ("1","22"):
            for g in ("hap","hap.LIFT"):
                self.write(g,ch,[("A",2),("B",1)],[(bp,"A","G",["1|0","0|1"]) for bp in (1,2)])
        # Only the first partially present chromosome should be reported as skipped.
        self.write("hap","X",[("A",2)],[(4000000,"A","G",["0|1"])])
        args=["--chr","1,22,X","--submit","hpc","--wait","TRUE"]
        self.call("phase",*args)
        data=rows(self.out("phase")/"summary.tsv")
        self.assertEqual([x["status"] for x in data],["OK","OK","MISSING_LIFT","PARTIAL"])
        self.assertEqual(counter.read_text().splitlines()[-1],"1003 -w done(1001) && done(1002)")
        self.call("phase",*args)
        self.assertEqual(len(counter.read_text().splitlines()),3)
        (self.data/"38/hap/chr22.psam").touch()
        self.call("phase",*args)
        self.assertEqual(counter.read_text().splitlines()[-1],"1005 -w done(1004)")

    def test_missing_and_unphased(self):
        ids=[("P",1),("Q",2)]
        m=self.write("hap","1",ids,[(1,"C","T",["./.","0/1"]),(2,"T","G",["0|1","0/1"])])
        self.write("hap.LIFT","1",ids,[(1,"C","T",["1|1","0|1"]),(2,"T","G",["1|1","1|0"])])
        self.call("phase","--chr","1")
        s=rows(self.out("phase")/"summary.tsv")[0]
        self.assertEqual((s["status"],s["switch_concordance"],s["gt_lift_only"]),("NO_PHASE_TRANSITIONS","NA","1"))
        self.assertAlmostEqual(float(s["nonref_concordance"]),2/3)
        m.with_suffix(".pvar").unlink()
        self.call("phase","--chr","1",fail=True)


if __name__=="__main__": unittest.main()
