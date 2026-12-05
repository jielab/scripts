"""Schedule each trait independently using the shared local/LSF dispatcher."""
import argparse
from datetime import date
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT.parent / "0f"))
from workflow_jobs import Job, resolve_mode, new_run_dir
from yy_scheduler import write_plan, run_plan, print_result

TRAITS = "cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi"


def main():
    p = argparse.ArgumentParser(allow_abbrev=False)
    p.add_argument("action", choices=["analysis", "paper", "ehj", "each_ehj"])
    p.add_argument("--Y", default=os.getenv("Y", TRAITS))
    p.add_argument("--biom", default=os.getenv("BIOM", "prot,met"))
    p.add_argument("--analysis-root", type=Path, default=os.getenv("YY_ANALYSIS_ROOT", str(Path(os.environ["ANALYSIS_ROOT"])/"yy")))
    p.add_argument("--plan-dir",type=Path)
    p.add_argument("--plan-only",action="store_true")
    p.add_argument("--queue",default=os.getenv("YY_QUEUE","33"))
    p.add_argument("--cores",type=int,default=int(os.environ["WORKFLOW_CORES"]))
    p.add_argument("--python",default=os.environ["YY_PYTHON"])
    p.add_argument("--r-bin",default=os.environ["YY_RSCRIPT"])
    p.add_argument("--ygb-phe",type=Path,default=os.getenv("YGB_PHE",os.environ["DIR_YGB"]))
    p.add_argument("--outer-roster",type=Path,default=os.getenv("YY_OUTER_ROSTER") or None)
    groups=p.add_mutually_exclusive_group()
    groups.add_argument("--group-file",type=Path,default=os.getenv("LE8_GROUP_FILE") or None)
    groups.add_argument("--group-col",default=os.getenv("LE8_GROUP_COLUMN") or None)
    p.add_argument("--seed",type=int,choices=[2026],default=2026)
    p.add_argument("--bootstrap",type=int,default=1000)
    p.add_argument("--as-of",type=date.fromisoformat)
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="TRUE")
    a=p.parse_args()
    if a.bootstrap<20 or a.cores<1: p.error("Require >=20 family draws and >=1 CPU")
    traits=list(dict.fromkeys(a.Y.split(",")))
    layers=list(dict.fromkeys(a.biom.split(",")))
    if not all(re.fullmatch(r"[A-Za-z0-9_]+",t) for t in traits) or set(layers)-{"prot","met"}:
        p.error("Expected trait names and prot and/or met")
    root=a.analysis_root.resolve()
    paper=a.action in ("paper", "ehj", "each_ehj")
    article=a.action in ("ehj","each_ehj")
    if article and set(traits)!=set(TRAITS.split(",")):
        p.error("ehj integrates all six outcomes. Omit --Y for ehj or use each --Y to select a trait.")
    if article and set(layers)!={"met","prot"}:
        p.error("The combined EHJ article requires --biom prot,met")
    mode=resolve_mode()
    if paper and not root.is_dir(): p.error(f"Missing analysis directory {root}")
    roster=(a.outer_roster or root/"tmp/freeze"/f"c1_outer_roster_seed{a.seed}.tsv").resolve()
    env=dict(PYTHONDONTWRITEBYTECODE="1",MPLBACKEND="Agg",LE8_COHORT_CACHE_ROOT=str(root/"tmp/cohort_cache"))
    jobs=[]
    def add(key,command,dependencies,env,cores):
        jobs.append(Job(key,list(map(str,command)),dependencies,dict(queue=a.queue,cores=cores,gpus=0),env,str(ROOT)))
    if not paper: batch=new_run_dir(root/"qc/dx_batches").name
    for trait in ([] if a.action=="ehj" else traits):
        if paper and set(layers)=={"met","prot"}:
            dest=root/"paper"/trait
            add("each."+trait,[a.python,ROOT/"f/ehj_tables.py","--trait-dir",root/trait,"--r-bin",a.r_bin,
                "--bootstrap",a.bootstrap,"--output-dir",dest],[],dict(env,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),1)
            continue
        if paper:
            add("each."+trait,[a.python,ROOT/"f/manuscript_figures.py","--trait-dir",root/trait,"--biom",",".join(layers),"--output-root",root],[],env,1)
            continue
        base=root/trait
        snapshot=base/"aod/tmp"/batch/"phenotypes_LOCAL_ONLY.tsv.gz"
        rbin=os.environ["YY_RSCRIPT"] if mode=="hpc" else a.r_bin
        worker_env=dict(env,R_BIN=rbin,LE8_RSCRIPT=rbin)
        command=["bash",ROOT/"f/aod.sh","--execute","--Y",trait,"--output-dir",base/"aod","--phenotype-dir",a.ygb_phe.resolve(),"--python",a.python,"--rscript",rbin,"--cores",a.cores,"--seed",a.seed]
        if a.as_of: command+=["--as-of",a.as_of.isoformat()]
        add("aod."+trait,command,[],dict(worker_env,LE8_DX_OUTPUT=str(snapshot),YGB_PYTHON=a.python),a.cores)
        command=[a.python,ROOT/"f/c1_timing_twins.py","--trait-dir",base,"--snapshot",snapshot,"--ygb-phe",a.ygb_phe.resolve(),"--roster",roster,"--layers",",".join(layers),"--r-bin",rbin,"--cores",a.cores,"--seed",a.seed,"--bootstrap",a.bootstrap,"--replace",a.replace]
        if a.group_file: command+=["--group-file",a.group_file.resolve()]
        if a.group_col: command+=["--group-col",a.group_col]
        add("focus."+trait,command,["aod."+trait],worker_env,a.cores)
    if article:
        deps=[j.key for j in jobs] if a.action=="each_ehj" else []
        add("ehj",[a.python,ROOT/"f/ehj_publish.py","--analysis-root",root,"--r-bin",a.r_bin,"--bootstrap",a.bootstrap],deps,dict(env,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),1)
    path=write_plan(jobs,a.plan_dir or root/("paper/jobs" if paper else "jobs"),mode=mode,name="yy",analysis_root=root,modules=[a.action],announce=a.plan_only or mode!="hpc")
    result=run_plan(path,submit=mode,jobs=int(os.getenv("jobs_N","1")),dry_run=a.plan_only,wait=os.getenv("SUBMIT_WAIT","FALSE").upper()=="TRUE")
    print_result(result)
    return int(result.get("exit_code",0))

if __name__=="__main__":
    raise SystemExit(main())
