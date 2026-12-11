"""Add brain SMR and locus colocalization for the two education contrasts of a completed run."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
from resources import inspect
from brain_panel import register, bind
from workflow import invoke

def main(a):
    env=dict(os.environ,**json.loads(a.plan.read_text())["env"])
    for k in ("FLT_BRAINMETA","FLT_SINGLEBRAIN_OPC","FLT_SINGLEBRAIN_AST","FLT_RSCRIPT","FLT_PYTHON","FLT_SMR","FLT_MR_LD_PREFIX"):
        if os.environ.get(k):env[k]=os.environ[k]
    register(env)
    if not env.get("FLT_BRAINMETA"):raise ValueError("Cannot locate BrainMeta. Set FLT_BRAINMETA to the chromosome directory or a merged BESD prefix.")
    required={"BrainMeta_Cortex","smr","mr_ld"}
    issues={k:v for k,v in inspect(env).items() if k in required}
    if issues:raise ValueError(issues)
    source = env["FLT_BRAINMETA"]
    bind(env)
    old=Path(env["FLT_OUT"])
    if not (old/"complete.json").is_file():raise ValueError("The selected plan has no completed run: "+str(old))
    with (old/"screen/pairs.tsv").open() as s:
        selected={r["food"] for r in csv.DictReader(s,delimiter="\t") if r["outcome"]=="edu" and any(r.get(k,"").upper() in {"1","TRUE"} for k in ("genetic_selected","sweet_planned"))}
    if not {"G738","G855"}<=selected:raise ValueError("Both focal preferences must be selected in the source run")
    for f in ("G738","G855"):
        for s in ("coloc-windows.tsv","leadSNPs.txt","genes.txt"):
            if not (old/"followup"/"edu"/f/"03annotation/native"/s).is_file():raise ValueError("Missing locus inputs for "+f+": "+s)
    for k in ("FLT_SINGLEBRAIN_OPC","FLT_SINGLEBRAIN_AST"):
        if env.get(k) and not Path(env[k]).is_file():raise ValueError("Missing cell-type input: "+env[k])
    a.out.mkdir(parents=True,exist_ok=True)
    run=Path(tempfile.mkdtemp(prefix="brain-",dir=a.out.resolve()))
    workers=min(2,a.cores)
    env.update(FLT_CODE=str(HERE),FLT_CONFIG=str(HERE.parent/"config"),FLT_SMR_TISSUES="BrainMeta_Cortex",
               FLT_PAIR_BRAIN="edu",FLT_OUTCOME_TYPE="continuous",WORKFLOW_CORES=str(a.cores//workers),
               OMP_NUM_THREADS=str(a.cores//workers),OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    def one(food):
        folder=run/food;tmp=folder/"tmp";tmp.mkdir(parents=True)
        e=dict(env,FLT_PAIR_FLT=food,FLT_OUT=str(folder),FLT_PAPER=str(folder),FLT_TMP=str(tmp),
               FLT_SMR_INPUT=str(tmp/"input"),FLT_NATIVE=str(old/"followup/edu"/food/"03annotation/native"),
               FLT_PAIR_LOG=str(folder/"logs"/"fit"),TMPDIR=str(tmp))
        invoke("smr_prepare.py",e)
        try:invoke("s4_2_flt_smr.sh",e)
        except subprocess.CalledProcessError as error:
            if error.returncode!=42:raise
        invoke("coloc.R",e)
    with ThreadPoolExecutor(max_workers=workers) as pool:list(pool.map(one,["G738","G855"]))
    (run/"source.json").write_text(json.dumps(dict(plan=str(a.plan.resolve()),run=str(old),brain=env["FLT_BRAINMETA"],source=source),indent=2))
    (run/"COMPLETE").write_text("brain\n")
    print(run,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--cores",type=int,default=4);a=p.parse_args()
    if a.cores<1:p.error("Positive --cores required")
    main(a)
