"""Synthetic end-to-end and leakage checks. Never reads YGB data."""
from pathlib import Path
import sys, os, tempfile, json, subprocess
import numpy as np
import pandas as pd
from scipy.special import expit
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/"f"))
from cohort import SCORES, classify, split_groups
from metrics import censoring, auc
from main import DEFAULT_TRAITS
SPEC={k:{"type":"continuous" if k in ("edu","height") else "incident"} for k in DEFAULT_TRAITS}


def write_data(base,n=5000):
    rng=np.random.default_rng(7026)
    data=base/"data"
    pgs=base/"gwas/main/common"
    data.mkdir(); pgs.mkdir(parents=True)
    ix=np.arange(n)
    ids=np.array(["A%06d"%i for i in ix])
    z=rng.normal(size=n)
    pts=rng.choice([0,20,40,70,80,100],size=(n,8))
    x=1-pts/100.
    sex=rng.integers(2,size=n)
    d=pd.DataFrame(dict(eid=ids,group=ix//2,age=rng.integers(40,70,n),sex=sex,
                        tdi=rng.normal(size=n),PC1=rng.normal(size=n),PC2=rng.normal(size=n),
                        date_attend="2010-01-01",birth_date="1955-01-01",date_lost=None,
                        date_death=None,edu=rng.choice([7,10,13,15,20],n),height=165+sex*9+z*3+rng.normal(size=n)*4))
    d["ethnic.c"]="White"
    d["alcohol.c"]=rng.choice(["never","previous","current"],n)
    d["smoke.c"]=np.where(pts[:,2]==0,"current","never")
    d["alcohol_days"]=rng.integers(1,7,n); d["alcohol_units"]=rng.integers(1,4,n)
    d["bmi"]=21+23*x[:,4]; d["sbp"]=110+45*x[:,7]; d["sleep_duration"]=8-4*x[:,3]
    d["bb_LDL"]=2+2*x[:,5]; d["dbp"]=60+35*x[:,7]
    d["nonhdl"]=120+80*x[:,5]; d["hba1c_ngsp"]=5+3*x[:,6]
    d.loc[ix%67==0,"date_death"]="2014-01-01"
    d.loc[ix%47==0,"date_lost"]="2012-07-01"
    for j,k in enumerate(SCORES): d[k+".pts"]=pts[:,j]
    for y,spec in SPEC.items():
        g=z if y in ["height","cvd_cad"] else rng.normal(size=n)
        folder=pgs/y/"pgs/csx"
        folder.mkdir(parents=True)
        pd.DataFrame({"#IID":ids,y+".ALLELE_CT":120,y+".SCORE_SUM":g}).sample(
          frac=1,random_state=3).to_csv(folder/(y+".csx.pgs.gz"),sep="\t",index=False)
        if spec["type"]=="continuous": continue
        # Deliberately modest signal. An AUC-based exclusion would fail this test.
        v=expit(-1.65+.35*g+.55*x[:,2]+.45*x[:,4]*x[:,7]+.22*x[:,1]*g)
        event=rng.uniform(size=n)<v
        dt=np.where(event,"2016-06-01","")
        dt[ix%37==0]="2008-01-01"
        d["fod_icd10_"+y]=dt
        d["cnt_icd10_"+y]=(dt!="").astype(int)
        if y in ("cvd_cad","stroke_i","cvd_afib","t2dm"):
            d["fod_ref_"+y]=np.where(ix%31==0,"2006-05-03","")
            d["cnt_ref_"+y]=(ix%31==0).astype(int)
    d["cvd_cad.pgs"]=999. # must be ignored
    d.to_csv(data/"all.tsv",sep="\t",index=False)
    for layer in ("prot","met"):
        a=pd.DataFrame(dict(eid=ids))
        for j in range(36):
            signal=(5*x[:,j%8] if j<14 else 0)
            a["m%02d"%j]=signal+rng.normal(size=n)+(5 if layer=="met" else 0)
        a.to_csv(data/(layer+".raw.tsv"),sep="\t",index=False)


def call(*args,ok=True):
    env=dict(os.environ,LE8_PYTHON=sys.executable)
    proc=subprocess.run([str(root/"le8.sh"),*map(str,args)],capture_output=True,text=True,env=env)
    if (proc.returncode==0)!=ok: raise AssertionError(proc.stdout+"\n"+proc.stderr)
    if ok and "Traceback" in proc.stderr: raise AssertionError(proc.stderr)
    return proc.stdout


def main(base,full=False):
    write_data(base)
    tasks=json.loads(call("run","--plan-only","--submit","hpc"))
    assert tasks["jobs"]==list(SPEC) and len(SPEC)==18 and "ldl" not in SPEC
    assert tasks["backend"]=="LSF" and tasks["cores"]==24 and tasks["queue"]=="38"
    assert tasks["explain"]=="always" and tasks["biom"]==["prot","met"]
    assert json.loads(call("run","--plan-only","--explain","auto"))["explain"]=="always"
    call("run","--traits","cvd_cad,cvd_cad","--plan-only",ok=False)
    out=base/"results"
    opts=["--data",base/"data","--dir-pgs",base/"gwas/main/common","--analysis-root",out,
          "--submit","local","--cores",1,"--iterations",8,"--bootstrap",22,
          "--budget",8,"--modules",3,"--trees",6]
    call("run","--check-only",*opts)
    assert len(list(out.glob("checks/*/run.json")))==18
    for k,sex in [("ca_breast",1.),("ca_prostate",0.)]:
        assert pd.read_csv(out/"checks"/k/"partitions.csv").female_fraction.eq(sex).all()
    subset=",".join(SPEC) if full else "cvd_cad,edu,height"
    print(call("run","--traits",subset,*opts),flush=True)
    previous=out/"paper"/"distal"
    previous.mkdir(exist_ok=True,parents=True)
    (previous/'run.json').write_text(json.dumps(dict(project='le8',unit='paper')))
    (previous.parent/'manual.txt').write_text('keep')
    call("paper","--traits",subset,"--analysis-root",out,"--submit","local")
    assert not previous.exists() and (previous.parent/'manual.txt').read_text()=='keep'
    assert (out/'paper/Tables.xlsx').is_file() and (out/'paper/Fig1.out.xlsx').is_file()
    a=out/"main"/"cvd_cad"
    v=pd.read_csv(a/"primary.csv").iloc[0]
    assert v.pgs=="cvd_cad.pgs" and max(v.tune_AUC,v.test_AUC)<.80
    audit=pd.read_csv(out/"paper/omics_status.csv")
    expected={(y,k) for y in subset.split(",") if SPEC[y]["type"]=="incident" for k in ("prot","met")}
    assert set(zip(audit.Y,audit.platform))==expected and len(audit)==len(expected)
    assert audit.module_recovery.all() and audit.outcome_paths.all(), audit
    assert audit.status.isin(["ok","ok_without_YSP"]).all(), audit
    for y,k in expected:
        assert (out/"main"/y/k/"group_paths.csv").is_file()
    models=pd.read_csv(out/'paper/six_models.csv')
    assert len(models)==5*len(subset.split(','))
    assert set(models.id)=={'M1','M2','M3','M5','M6'}
    assert models.model_status.eq('estimated').all()
    assert not (out/'paper/mean_projection.csv').exists()
    assert 'M4' not in pd.read_csv(out/'paper/six_ROC.csv').id.values
    assert len(pd.read_csv(out/'paper/six_contrasts.csv'))==7*len(subset.split(','))
    assert len(pd.read_csv(out/'paper/interaction_screen.csv'))==176*len(expected)//2
    assert pd.read_csv(out/'paper/module_ablations.csv').p.min()<.05
    assert not list(out.rglob("*.lock"))
    print("PASS",len(audit),"disease/assay combinations, without an AUC restriction")
    assert Path(pd.read_csv(a/"pgs_inputs.csv").iloc[0].path)==base/"gwas/main/common/cvd_cad/pgs/csx/cvd_cad.csx.pgs.gz"
    assert pd.read_csv(a/"pgs_audit.csv").iloc[0].sd>.5
    assert len(pd.read_csv(out/"paper/overview.csv"))==len(subset.split(","))
    assert len(pd.read_csv(out/"paper/continuous_test.csv").Y.unique())==2
    assert not (out/"main/height/risk_test.csv").exists()
    for layer in ("prot","met"):
        assert (a/layer/"group_paths.csv").is_file()
        mem=pd.read_csv(a/layer/"module_members.csv")
        assert {"YS","YSP","NS","YS_blind"}<=set(mem.panel)
        assert not set(mem[mem.panel=="YS"].feature)&set(mem[mem.panel=="YSP"].feature)
        assert not (a/layer/"inferred_proxy_test.csv").exists()
    assert not (out/"main/edu/met").exists()
    assert (a/"cross_platform.csv").is_file()
    assert (out/"paper/index.html").is_file()
    mask=pd.read_csv(out/"paper/tail_masked.csv")
    assert set(mask.Y)=={k for k,l in expected}
    assert (mask.n+mask.below_mean_n==mask.tail_n).all()
    assert np.allclose((mask.risk/mask.population_risk).fillna(0),mask.vs_population.fillna(0))
    assert mask[mask.mean_source!='fit'].q_across_requested.isna().all()
    assert (mask[mask.measure=='LDL'].eligible_n>0).all()
    assert not list(out.rglob("*.lock"))
    assert set(pd.read_csv(a/"interaction_joint.csv").block)>= {"LE8_by_PGS","all_nonlinear_GxE","sleep_alcohol_PGS"}
    assert pd.read_csv(a/"interaction_tests.csv").query('family=="LE8_by_LE8"').shape[0]==28
    assert not (pd.read_csv(a/"prot/group_paths.csv").causal_identified.any())
    for report in (out/"paper").glob("*.csv"):
        assert "eid" not in pd.read_csv(report,nrows=0).columns
    print("PASS",len(SPEC),"cohort audits,",len(subset.split(",")),"fitted traits")

if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]!="--full":
        dest=Path(sys.argv[1]).resolve()
        dest.mkdir(parents=True,exist_ok=True)
        main(dest,"--full" in sys.argv)
    else:
        with tempfile.TemporaryDirectory() as folder:
            main(Path(folder),"--full" in sys.argv)
