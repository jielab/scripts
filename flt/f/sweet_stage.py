"""Integrate drink preference fits into the ordinary run, with one private assay export."""
import csv
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from submission_io import atomic_json

HERE=Path(__file__).resolve().parents[1]/"sweet"
LAYER_CORES = {"img": 4, "prot": 8, "met": 2, "webq": 1}

def add_jobs(add, outcomes, integrated, prepare, ld_inputs, cores):
    traits=os.environ.get("FLT_TRAITS")
    if traits:
        with open(traits) as handle:
            foods={row["gwas_id"] for row in csv.DictReader(handle,delimiter="\t")}
        if not {"G738","G855"} <= foods:
            return
    export=add("sweet-export",deps=[prepare],cpus=min(4,cores)) if integrated else None
    collectors=[]
    for y in outcomes:
        tags={"FLT_OUTCOME":y}
        branches=[add("sweet-genetics",variant=y,deps=ld_inputs,env=tags,cpus=min(4,cores))]
        if integrated:
            for layer, layer_cores in LAYER_CORES.items():
                branches.append(add("sweet-fit",variant=y+"-"+layer,deps=[export],
                                env=dict(tags,FLT_SWEET_LAYER=layer), cpus=min(cores,layer_cores)))
        collectors.append(add("sweet-collect",variant=y,deps=branches,env=tags))
    if export:
        add("sweet-clean",deps=collectors)

def execute(stage,env):
    env=dict(env)
    r=env["FLT_RSCRIPT"]
    rcmd=["bash",r] if r.endswith(".sh") else [r]
    if env.get("FLT_R_LIBRARY"):
        env["R_LIBS_USER"]=os.pathsep.join(filter(None,(env["FLT_R_LIBRARY"],env.get("R_LIBS_USER"))))
    def call(script,*args):
        cmd=rcmd if script.endswith(".R") else [env["FLT_PYTHON"]]
        subprocess.run([*cmd,str(HERE/script),*map(str,args)],env=env,cwd=env["TMPDIR"],check=True)
    run=Path(env["FLT_OUT"])
    cache=Path(env["FLT_TMP"])/"sweet-observed"
    if stage=="sweet-clean":
        if cache.is_dir():shutil.rmtree(cache)
        return
    if stage=="sweet-export":
        if (cache/"READY").is_file():return
        with tempfile.TemporaryDirectory(prefix="sweet-export-",dir=cache.parent) as staging:
            work=Path(staging)/"observed";work.mkdir(mode=0o700)
            call("export.R",Path(env["FLT_COHORT"])/"fpq-cross-section.rds",env["FLT_YGB"],
                 work,env["FLT_MRI_DICTIONARY"],env["FLT_OUTCOMES"])
            (work/"READY").touch();work.rename(cache)
        return
    y=env["FLT_OUTCOME"]
    target=run/"sweet"/y
    dest=target/"tables";dest.mkdir(parents=True,exist_ok=True)
    if stage=="sweet-genetics":
        ld=env.get("FLT_LDSC_REF",str(Path(env["FLT_LDREF"])/"ldsc/hm3"))
        munged=Path(env["FLT_TMP"])/"ldsc"
        g=target/"genetics"
        call("joint.R",g,env["FLT_GWAS"],ld,munged,y)
        if y=="edu":
            components=[Path(env.get("SWEET_SUMSTATS_"+c.upper(),str(Path(env["FLT_GWAS"])/"edu/common"/c/"gwas"/(c+".gz")))) for c in ("Cog","NonCog")]
            missing=[str(p) for p in components if not p.is_file()]
            if missing and any(env.get("SWEET_SUMSTATS_"+c.upper()) for c in ("Cog","NonCog")):
                raise FileNotFoundError("Configured education-component inputs are missing: "+", ".join(missing))
            if not missing:
                call("joint.R",g/"education",env["FLT_GWAS"],ld,munged)
                shutil.copyfile(g/"education/joint_rg.csv",g/"joint_rg.csv")
            atomic_json(g/"component_status.json",{"status":"missing_component_GWAS" if missing else "complete","missing":missing})
        return
    integrated=env["FLT_DESIGN"]=="integrated"
    meta={"outcome":y,"status":"gwas_only"}
    if integrated:
        with (cache/"manifest.tsv").open() as f:
            meta=next(r for r in csv.DictReader(f,delimiter="\t") if r["outcome"]==y)
    if stage=="sweet-fit":
        if meta["status"]=="measured":
            call("models.py",cache,dest,env["FLT_SWEET_LAYER"],"--target",y,
                 "--workers",env.get("WORKFLOW_CORES","1"))
        return
    if stage!="sweet-collect":raise ValueError(stage)
    if meta["status"]=="measured":
        call("models.py",cache,dest,"groups","--target",y)
        call("report.py",target)
        if y=="edu":
            call("bounds.py",HERE/"data/cog.csv",HERE/"data/noncog.csv",dest/"component_bounds.csv")
            call("reform.py",cache,env["FLT_YGB"],dest)
    required=[target/"genetics/target_rg.csv"]
    if meta["status"]=="measured":
        required.extend(dest/(k+".csv") for k in (*LAYER_CORES,"groups","fill_counts","between_drinks"))
    if any(not p.is_file() or p.stat().st_size==0 for p in required):raise IOError("Incomplete sweet analysis for "+y)
    atomic_json(target/"provenance.json",dict(meta,run=run.name))
    (target/"COMPLETE").write_text("integrated\n")
