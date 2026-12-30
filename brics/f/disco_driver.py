#!/usr/bin/env python3
"""Standalone launcher for the DiscoDivas comparator. No BRiCS model dependencies."""
from pathlib import Path
from copy import deepcopy
import argparse
import hashlib
import json
import os
import shlex
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"0f"))
from core2 import atomic_json, load_config, valid_trait, stamp, set_outcome
from file_lock import file_lock
from output_layout import private_disco
from target_inputs import external,prepare_stage
from weight_io import published_source,discover_published,weight_root,publication_lock,current_catalog

STAGES=("cohort","csx.score","csx","disco")


def signature(cfg,t,k):
    h=hashlib.sha256()
    for name in ("disco_driver.py","disco_export.py","target_inputs.py","benchmark2.py","disco2.py","core2.py",
                 "cohort2.py","scoring_parallel.py","genomics.py","output_layout.py","driver2.py"):
        h.update((HERE/name).read_bytes())
    for p in sorted((HERE.parent/"disco").glob("*.py")):h.update(p.read_bytes())
    settings={name:v for name,v in cfg.items() if name not in ("runtime","evaluation","traits","publication")}
    settings["tools"]={name:cfg["runtime"][name] for name in ("rscript","plink")}
    prev=STAGES.index(k)-1
    state=Path(cfg["analysis_root"])/"3.disco"/t/"state"
    return dict(code=h.hexdigest(),settings=settings,sources=external(cfg,t,k),
                parents=[] if prev<0 else [stamp(state/(STAGES[prev]+".json"))])


def reusable(home,t,k,inputs):
    path=home/"state"/(k+".json")
    if not path.is_file():return False
    data=json.loads(path.read_text())
    return (data["trait"]==t and data["method"]==k and data["inputs"]==inputs and bool(data["outputs"]) and
            all(Path(x["path"]).is_file() and stamp(x["path"])==x for x in data["outputs"]))


def fit(cfg,t,replace):
    from benchmark2 import fit_disco
    from cohort2 import MissingOutcome
    root=private_disco(cfg["analysis_root"]);home=root/t
    if home.is_symlink():raise ValueError("Refusing an indirect output directory")
    home.mkdir(exist_ok=True,mode=0o700)
    manifest=Path(cfg["discovery"]["path"])
    os.environ.update(BRICS_ACTIVE_TRAIT=t,BRICS_RSCRIPT=cfg["runtime"]["rscript"],
                      BRICS_PUBLISHED_WEIGHTS=str(manifest.parent))
    with file_lock(home/".run.lock"),file_lock(publication_lock(cfg,t),exclusive=False):
        if (current_catalog(cfg["weight_root"],t).resolve()!=manifest.parent or
            stamp(manifest)!=cfg["discovery"]["manifest_stamp"]):
            raise ValueError("Selected CSx release changed while waiting for the job")
        for k in STAGES:
            state=signature(cfg,t,k)
            if not replace and reusable(home,t,k,state):
                print(f"[reuse] {t}/{k}",flush=True)
                continue
            mark=home/"state"/(k+".json")
            mark.unlink(missing_ok=True)
            if k!="cohort":set_outcome(cfg,root,t)
            if k=="disco":
                fit_disco(cfg,root,t)
                outputs=[home/"predictions.tsv.gz",home/"model.json"]
                meta=json.loads(outputs[1].read_text())
                if meta["status"]=="complete":outputs.extend([home/"model.joblib",home/"interpolation.tsv.gz",home/"weights.tsv.gz",home/"weights.json",home/"channel_slopes.tsv"])
                else:print(f"[unavailable] {t}: {meta.get('reason','')}",flush=True)
            else:
                try:outputs=prepare_stage(cfg,root,t,k)
                except MissingOutcome as e:
                    if k!="cohort":raise
                    print(f"[skip] {t}: {e}",flush=True)
                    atomic_json(dict(trait=t,reason=str(e)),home/"cohort/unavailable.json")
                    return
            if signature(cfg,t,k)!=state:raise ValueError(f"{t}/{k}: input changed during fitting")
            atomic_json(dict(method=k,trait=t,inputs=state,outputs=[stamp(x) for x in outputs]),mark)
    print("[done]",home,flush=True)


def main(argv=None):
    from cluster import submit,wait_jobs
    from workflow_layout import new_run_dir
    from workflow_mode import resolve_mode
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["run"])
    p.add_argument("--config",default=str(HERE.parent/"config/brics.yml"))
    p.add_argument("--traits");p.add_argument("--analysis-root")
    p.add_argument("--dir-weights","--dir-gwas","--gwas-dir",dest="weights")
    p.add_argument("--genotype-dir","--dir-imp",dest="genotype")
    p.add_argument("--submit",choices=["auto","local","hpc"],default="auto")
    p.add_argument("--queue");p.add_argument("--cores",type=int)
    p.add_argument("--grch",choices=["38"],default="38")
    p.add_argument("--wait",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="FALSE")
    p.add_argument("--plan-only",action="store_true")
    a=p.parse_args(argv)
    cfg=load_config(a.config)
    cfg["analysis_root"]=str(Path(a.analysis_root or cfg["analysis_root"]).resolve())
    if a.genotype:cfg["inputs"]["genotype_dir"]=str(Path(a.genotype).expanduser().resolve())
    weights=weight_root(cfg,a.weights)
    cfg["weight_root"]=str(weights)
    traits=[s.strip() for s in a.traits.split(",")] if a.traits else discover_published(weights)
    if not a.traits:traits=[t for t in traits if t not in {"eduNcog","eduYcog","sleep"}]
    if not traits or len(traits)!=len(set(traits)) or any(not valid_trait(t) or "." in t for t in traits):
        p.error("No published CSx traits or invalid selection")
    hpc=resolve_mode(a.submit)=="hpc"
    if hpc:cfg["runtime"]["rscript"]=str(HERE/"rscript.sh")
    n=a.cores if a.cores is not None else int(os.environ.get("WORKFLOW_CORES",cfg["runtime"]["threads"]))
    if n<1:p.error("--cores must be positive")
    cfg["runtime"]["threads"]=n
    root=private_disco(cfg["analysis_root"])
    batch=new_run_dir(root/"jobs");logs=root/"logs"/batch.name
    logs.mkdir(parents=True,exist_ok=True)
    jobs={}
    for t in traits:
        d=published_source(cfg,t,weights)
        if not d["multi"]:
            print(f"[skip] {t}: single GWAS")
            continue
        c=deepcopy(cfg)
        c.update(discovery=d,traits=[t],gwas_manifest_scope=t)
        c["regions"]["bed_files"]={"shared":str(Path(c["inputs"]["consensus_dir"])/"uni.bed")}
        path=batch/(t+".json")
        atomic_json(c,path)
        name="brics.disco."+t
        cmd=[sys.executable,str(Path(__file__).resolve()),"worker",str(path),a.replace]
        script=batch/(name+".sh")
        script.write_text("#!/usr/bin/env bash\nset -euo pipefail\numask 077\nexport OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1\nexec "+shlex.join(cmd)+"\n")
        script.chmod(0o700)
        if a.plan_only:print("[plan]",name,"->",root/t)
        elif hpc:
            jobs[name]=submit(script,name,n,a.queue,False,logs,state_dir=root/"jobs/active",
                              signature=dict(settings=c,replace=a.replace),force=a.replace=="TRUE")
        else:subprocess.run([str(script)],check=True)
    if jobs and a.wait=="TRUE":wait_jobs(jobs)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:
        data=json.loads(Path(sys.argv[2]).read_text())
        fit(data,data["traits"][0],sys.argv[3]=="TRUE")
    else:main()
