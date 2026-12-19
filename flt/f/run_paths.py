"""One current analysis, with a generation identifier independent of its path."""
from pathlib import Path
import csv
import json
import shutil
import tempfile
from submission_io import atomic_json
from gwas_inputs import OUTCOME_COLUMNS, adjustments

def completion_job(jobs):
    return next((name for name, job in jobs.items()
                 if name == "flt-complete" or "flt-complete" in job.get("tasks", {})), None)


def bind_run(root, env, new, paper, plan_only, registry):
    from uuid import uuid4
    result = root / "main"
    pointer = result / "active.json"
    tmp = root / "tmp"
    run = "planned"
    if new and not plan_only:
        run = uuid4().hex
        # Only replace FLT-owned outputs. Never clear an arbitrary --dir-output.
        for folder in (result, tmp):
            if folder.is_symlink():
                raise ValueError(f"Refusing linked FLT output: {folder}")
            if folder.exists() and any(folder.iterdir()) and not (folder/".flt-managed").is_file():
                raise ValueError(f"Unmanaged directory: {folder}. Select a dedicated FLT output root.")
    elif not new and pointer.exists():
        meta=json.loads(pointer.read_text())
        if meta["panel"] != env["FLT_PANEL"]:
            raise ValueError("Current FLT analysis uses a different panel")
        run=meta["run"]
        snapshot=result/"design/environment.json"
        if snapshot.is_file(): env.update(json.loads(snapshot.read_text()))
        if paper and not (result/"complete.json").is_file():
            receipt=Path(meta["plan"]).parent/"submission.json"
            records=json.loads(receipt.read_text()) if receipt.is_file() else {}
            job=records.get(completion_job(json.loads(Path(meta["plan"]).read_text())["jobs"]),{})
            if job.get("status")!="submitted":
                raise RuntimeError("The current analysis has not submitted its completion job. Check the submission receipt.")
            env["FLT_AFTER_ANALYSIS"]=str(int(job["job_id"]))
    elif not new and not plan_only:
        raise RuntimeError("No active analysis. Run ./flt.sh run first.")
    env.update(FLT_CACHE=str(root/"cache"), FLT_REFERENCE_CACHE=str(tmp/"references"),
               FLT_NATIVE=str(result/"03annotation/native"), FLT_PLACO_DIR=str(result/"03placo"))
    env.update(FLT_RUN_ID=run,FLT_OUT=str(result),FLT_REPORTS=str(result),
               FLT_PREP=str(tmp/"prepared"),FLT_COHORT=str(tmp/"cohort"),FLT_TMP=str(tmp),
               FLT_SMR_INPUT=str(tmp/"smr-input"))
    if new and not plan_only:
        # Prepare a complete replacement before moving either live directory.
        root.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root,prefix=".flt-build-") as scratch:
            stage=Path(scratch)
            for name in ("main","tmp"):
                (stage/name).mkdir()
                (stage/name/".flt-managed").write_text(run)
            prepare_design(stage/"main",result,env,registry)
            moved=[]
            try:
                for folder in (result,tmp):
                    prior=stage/("old-"+folder.name)
                    if folder.exists(): folder.rename(prior)
                    moved.append((folder,prior))
                    (stage/folder.name).rename(folder)
            except BaseException:
                for folder,prior in reversed(moved):
                    if folder.exists(): folder.rename(stage/folder.name)
                    if prior.exists(): prior.rename(folder)
                raise


def prepare_design(staging,result,env,registry):
    design=staging/"design"
    design.mkdir(parents=True)
    frozen={key:env[key] for key in ("FLT_RESOURCE_DIR","FLT_EQTL_ROOT","FLT_GTEX","FLT_BRAINMETA","FLT_EQTLGEN","FLT_REQUIRE_COMPONENTS","FLT_DESIGN","FLT_FOLLOWUP_LIMIT","FLT_OUTCOME_COMMON",
            "FLT_EXPOSURE_COMMON","FLT_COVARIATE_COMMON","FLT_GWAS_Y","FLT_GWAS_COV") if key in env}
    selected = design/"outcomes.tsv"
    with selected.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, OUTCOME_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(registry)
    frozen["FLT_OUTCOMES"] = str(selected)
    for key,default in (("FLT_ADJUST","adjustments.tsv"),
                        ("FLT_PROXIES","intake-proxies.tsv"),("FLT_TRAITS",None),("FLT_DICTIONARY",None)):
        src=env.get(key,str(Path(env["FLT_CONFIG"])/default) if default else "")
        if not src: continue
        if key=="FLT_DICTIONARY" and env["FLT_DESIGN"]=="gwas" and env.get("FLT_TRAITS"): continue
        dst=design/(key[4:].lower()+Path(src).suffix)
        if key == "FLT_ADJUST":
            with dst.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, ("group","id","label"), delimiter="\t", lineterminator="\n")
                writer.writeheader(); writer.writerows(adjustments(env))
        else:
            shutil.copyfile(src,dst)
        frozen[key]=str(dst)
    env.update(frozen)
    from provenance import record
    staged=dict(env,FLT_OUT=str(staging))
    record(staged,registry)
    env["FLT_RUN_CONTRACT"]=staged["FLT_RUN_CONTRACT"]
    frozen={k:(str(result/"design"/Path(v).name) if isinstance(v,str) and Path(v).parent==design else v)
            for k,v in frozen.items()}
    env.update(frozen)
    frozen["FLT_RUN_CONTRACT"]=env["FLT_RUN_CONTRACT"]
    atomic_json(design/"environment.json",frozen)

def activate(env,plan):
    result=Path(env["FLT_OUT"])
    atomic_json(result/"active.json",{"run":env["FLT_RUN_ID"],"panel":env["FLT_PANEL"],"plan":str(plan)})

def complete(env):
    result=Path(env["FLT_OUT"])
    from provenance import receipt
    atomic_json(result/"complete.json",receipt(result))

