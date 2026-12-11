"""Schedule each trait independently using the shared local/LSF dispatcher."""
import argparse
from datetime import date
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT.parent / "0f"))
from workflow_jobs import Job, resolve_mode, new_run_dir, atomic_json
from cad_bwas import plan_jobs
from bwas_publication import binding_path, load_inputs
from yy_scheduler import write_plan, run_plan, print_result

TRAITS = "cvd_cad,stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi"


def main():
    p = argparse.ArgumentParser(allow_abbrev=False)
    p.add_argument("action", choices=["analysis", "paper", "ehj", "each_ehj", "bwas", "publish", "incident"])
    p.add_argument("--Y", default=None)
    p.add_argument("--biom", default=None)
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
    p.add_argument("--time-bins",type=int,choices=range(2,11),default=4)
    p.add_argument("--as-of",type=date.fromisoformat)
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="TRUE")
    p.add_argument("--random-draws",type=int,default=20,help="Exact size-matched random Cox refits per marker (run/bwas)")
    p.add_argument("--supp-template",type=Path)
    a=p.parse_args()
    if a.biom is None: a.biom="met,bbc" if a.action=="incident" else os.getenv("BIOM","prot,met,bbc")
    if a.Y is None: a.Y="cvd_cad" if a.action in ("bwas","incident") else os.getenv("Y", TRAITS)
    if a.random_draws<1: p.error("--random-draws must be positive")
    if a.bootstrap<20 or a.cores<1: p.error("Require >=20 family draws and >=1 CPU")
    traits=list(dict.fromkeys(a.Y.split(",")))
    layers=list(dict.fromkeys(a.biom.split(",")))
    if not all(re.fullmatch(r"[A-Za-z0-9_]+",t) for t in traits) or set(layers)-{"prot","met","bbc"}:
        p.error("Expected trait names and --biom prot,met,bbc (or a subset)")
    if a.action=="incident" and traits!=["cvd_cad"]:
        p.error("incident uses --Y cvd_cad")
    if a.action=="incident" and set(layers)!={"met","bbc"}:
        p.error("incident compares met and bbc on a shared cohort")
    root=a.analysis_root.resolve()
    paper=a.action in ("paper", "ehj", "each_ehj", "publish")
    integrated=a.action=="publish"
    full=set(traits)==set(TRAITS.split(","))
    article=a.action in ("ehj","each_ehj") or (integrated and full)
    if article and set(traits)!=set(TRAITS.split(",")):
        p.error("ehj integrates all six outcomes. Omit --Y for ehj or use each --Y to select a trait.")
    mode=resolve_mode()
    if paper and not root.is_dir(): p.error(f"Missing analysis directory {root}")
    roster=(a.outer_roster or root/"tmp/freeze"/f"c1_outer_roster_seed{a.seed}.tsv").resolve()
    env=dict(PYTHONDONTWRITEBYTECODE="1",MPLBACKEND="Agg",LE8_COHORT_CACHE_ROOT=str(root/"tmp/cohort_cache"))
    jobs=[]
    def add(key,command,dependencies,env,cores):
        jobs.append(Job(key,list(map(str,command)),dependencies,dict(queue=a.queue,cores=cores,gpus=0),env,str(ROOT)))
    paper_dep=[]
    external=[]
    books={}
    rbin=os.environ["YY_RSCRIPT"] if mode=="hpc" else a.r_bin
    if integrated:
        inputs,external=load_inputs(root,traits,layers,mode,a.plan_only)
        payload=json.dumps(inputs,separators=(",",":"))
        add("paper.inputs",[a.python,ROOT/"f/bwas_publication.py","check",payload],[],env,1)
        paper_dep=["paper.inputs"]
    if paper:
        sections=(traits if a.action!="ehj" else [])+(["ehj"] if article else [])
        if any((root/"paper"/section).is_dir() for section in sections):
            add("paper.archive",[a.python,ROOT/"f/keep_paper.py","--root",root,*sections],paper_dep,env,1)
            paper_dep=["paper.archive"]
    if a.action=="analysis": batch=new_run_dir(root/"qc/dx_batches").name
    for trait in ([] if a.action in ("ehj","incident") else traits):
        if a.action=="bwas":
            snapshot=root/trait/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz"
            plan_jobs(add,root,a,layers,env,trait,snapshot,[],rbin)
            continue
        if paper:
            add("each."+trait,[a.python,ROOT/"f/full_followup_paper.py","--trait-dir",root/trait,
                "--layers",",".join(layers),"--r-bin",a.r_bin,"--bootstrap",a.bootstrap],paper_dep,dict(env,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),1)
            continue
        base=root/trait
        snapshot=base/"aod/tmp"/batch/"phenotypes_LOCAL_ONLY.tsv.gz"
        worker_env=dict(env,R_BIN=rbin,LE8_RSCRIPT=rbin)
        command=["bash",ROOT/"f/aod.sh","--execute","--Y",trait,"--output-dir",base/"aod","--phenotype-dir",a.ygb_phe.resolve(),"--python",a.python,"--rscript",rbin,"--cores",a.cores,"--seed",a.seed]
        if a.as_of: command+=["--as-of",a.as_of.isoformat()]
        add("aod."+trait,command,[],dict(worker_env,LE8_DX_OUTPUT=str(snapshot),YGB_PYTHON=a.python),a.cores)
        command=[a.python,ROOT/"f/c1_timing_twins.py","--trait-dir",base,"--snapshot",snapshot,"--ygb-phe",a.ygb_phe.resolve(),"--roster",roster,"--layers",",".join(layers),"--r-bin",rbin,"--cores",a.cores,"--seed",a.seed,"--bootstrap",a.bootstrap,"--replace",a.replace,"--time-bins",a.time_bins]
        if a.group_file: command+=["--group-file",a.group_file.resolve()]
        if a.group_col: command+=["--group-col",a.group_col]
        add("focus."+trait,command,["aod."+trait],worker_env,a.cores)
        books[trait]=plan_jobs(add,root,a,layers,env,trait,snapshot,["aod."+trait],rbin)
    if integrated:
        add("paper.bwas",[a.python,ROOT/"f/bwas_publication.py","publish",payload,root,",".join(layers),"full" if full else "subset"],paper_dep,env,1)
    if article:
        deps=[j.key for j in jobs] if a.action=="each_ehj" or integrated else paper_dep
        add("ehj",[a.python,ROOT/"f/ehj_publish.py","--analysis-root",root,"--r-bin",a.r_bin,"--bootstrap",a.bootstrap,"--layers",",".join(layers)],deps,dict(env,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),1)
    full_submission=integrated and full and set(layers)=={"prot","met","bbc"}
    if full_submission:
        cad_book=next(row["book"] for row in inputs if row["trait"]=="cvd_cad")
        run_books={row["trait"]:Path(row["book"]).parent for row in inputs}
        expected={trait:path.name for trait,path in run_books.items() if path.parent.name=="runs"}
        add("paper.cad",[a.python,ROOT/"f/ehj_revision.py","--final","--analysis-root",root,
                         "--cad-bwas-book",cad_book,"--expected-bwas-runs",json.dumps(expected)],["ehj"],dict(env,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),1)
    if a.action=="incident" or full_submission:
        template=a.supp_template or ROOT/"f/assets/yy_Supp_before_S13.docx"
        command=[a.python,ROOT/"f/cad_incident.py","--analysis-root",root,"--ygb-phe",a.ygb_phe.resolve(),
                 "--roster",roster,"--r-bin",rbin,"--cores",a.cores,"--bootstrap",a.bootstrap,
                 "--supp-template",template.resolve()]
        if a.group_file: command+=["--group-file",a.group_file.resolve()]
        if a.group_col: command+=["--group-col",a.group_col]
        add("incident.cad",command,paper_dep,dict(env, R_BIN=rbin, LE8_RSCRIPT=rbin, OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1", OMP_NUM_THREADS="1"),a.cores)
    path=write_plan(jobs,a.plan_dir or root/("paper/jobs" if paper else "jobs"),mode=mode,name="yy",analysis_root=root,modules=[a.action],paper_parent_ids=external,announce=a.plan_only or mode!="hpc")
    if books and not a.plan_only:
        plan=json.loads(path.read_text())
        for trait,book in books.items():
            target=binding_path(root,trait,layers)
            target.parent.mkdir(parents=True,exist_ok=True)
            atomic_json(target,dict(trait=trait,book=str(book),plan=str(path),plan_sha256=plan["plan_sha256"],
                                    parents=["trait."+trait]))
    result=run_plan(path,submit=mode,jobs=int(os.getenv("jobs_N","1")),dry_run=a.plan_only,wait=os.getenv("SUBMIT_WAIT","FALSE").upper()=="TRUE")
    print_result(result)
    return int(result.get("exit_code",0))

if __name__=="__main__":
    raise SystemExit(main())
