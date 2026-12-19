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
    rcmd=["bash",str(Path(__file__).resolve().with_name("r_runtime.sh"))]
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
            # Source files for the four separate preparation ratings are available
            # only for panels containing those traits. Use the existing genetics job.
            item_ids = ("G741", "G740", "G858", "G857")
            missing_items = [i for i in item_ids if not (munged/f"flt-{i}-ldsc.sumstats.gz").is_file()]
            if missing_items:
                unavailable = dest/"item_joint_contrasts.csv"
                unavailable.unlink(missing_ok=True)
                atomic_json(g/"item_joint_status.json", {
                    "status": "missing_prepared_item_input", "items": missing_items})
            else:
                item_fit = g/"preparation_items"
                call("item_contrasts.py", "common", munged, item_fit)
                call("joint_items.R", item_fit, ld)
                call("item_contrasts.py", "joint", item_fit, dest/"item_joint_contrasts.csv")
                atomic_json(g/"item_joint_status.json", {"status": "fit_completed"})
            income_input = munged/"covs-income-ldsc.sumstats.gz"
            if income_input.is_file():
                income_fit = g/"income_conditioning"
                call("income_partial.py", "common", munged, income_fit)
                call("joint_items.R", income_fit, ld, "income")
                call("income_partial.py", "joint", income_fit, dest/"income_partial_rg.csv")
                atomic_json(g/"income_status.json", {"status": "fit_completed"})
            else:
                (dest/"income_partial_rg.csv").unlink(missing_ok=True)
                atomic_json(g/"income_status.json", {"status": "income_input_unavailable"})
            from components import component_paths, selected_components, signature
            paths = selected_components(env)
            before = signature(paths)
            frozen = run/"design/education-components.json"
            if frozen.is_file() and json.loads(frozen.read_text()) != before:
                raise RuntimeError("Component GWAS changed since submission. Start a new FLT run.")
            if paths:
                component_env = dict(env, FLT_PHASE="components", FLT_COG_FILE=str(paths["Cog"]),
                                     FLT_NONCOG_FILE=str(paths["NonCog"]))
                subprocess.run([*rcmd,"--vanilla",str(Path(env["FLT_CODE"])/"s3_1_ldsc_hdl.R")],
                               env=component_env,cwd=env["TMPDIR"],check=True)
                cdir=g/"components"
                call("bounds.py",cdir/"Cog-pairs.csv",cdir/"NonCog-pairs.csv",dest/"component_bounds.csv")
                call("joint.R",g/"education",env["FLT_GWAS"],ld,munged)
                shutil.copyfile(g/"education/joint_rg.csv",g/"joint_rg.csv")
            if signature(paths) != before:
                raise RuntimeError("Education GWAS changed while fitting components.")
            atomic_json(g/"component_status.json",dict(status="complete" if paths else "missing_component_GWAS",
                         inputs=before, missing=[] if paths else list(map(str,component_paths(env).values()))))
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
            call("reform.py",cache,env["FLT_YGB"],dest)
            call("liking_choice.py",cache,env["FLT_YGB"],dest)
    required=[target/"genetics/target_rg.csv"]
    if meta["status"]=="measured":
        required.extend(dest/(k+".csv") for k in (*LAYER_CORES,"groups","fill_counts","between_drinks"))
    if y=="edu" and meta["status"]=="measured":
        required.extend(dest/("liking_choice_"+k+".csv") for k in ("coverage","groups","degree"))
    if any(not p.is_file() or p.stat().st_size==0 for p in required):raise IOError("Incomplete sweet analysis for "+y)
    atomic_json(target/"provenance.json",dict(meta,run=run.name))
    (target/"COMPLETE").write_text("integrated\n")
