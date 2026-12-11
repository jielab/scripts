"""Keep each full fit and its downstream files isolated from earlier runs."""
from pathlib import Path
import csv
import json
import shutil
from submission_io import atomic_json
from gwas_inputs import OUTCOME_COLUMNS, adjustments

def completion_job(jobs):
    return next((name for name, job in jobs.items()
                 if name == "flt-complete" or "flt-complete" in job.get("tasks", {})), None)


def bind_run(root, env, new, paper, plan_only, registry):
    base = root / "main/results" / env["FLT_PANEL"]
    pointer=base/"active.json"
    if new:
        run = "planned"
        if not plan_only:
            base.mkdir(parents=True, exist_ok=True)
            number = 1
            while True:
                run = f"run-{number:03d}"
                try:
                    (base/run).mkdir()
                    break
                except FileExistsError:
                    number += 1
    elif pointer.exists():
        meta=json.loads(pointer.read_text())
        run=meta["run"]
        snapshot=base/run/"design"/"environment.json"
        if snapshot.is_file(): env.update(json.loads(snapshot.read_text()))
        if paper and not (base/run/"complete.json").is_file():
            receipt=Path(meta["plan"]).parent/"submission.json"
            records=json.loads(receipt.read_text()) if receipt.is_file() else {}
            job=records.get(completion_job(json.loads(Path(meta["plan"]).read_text())["jobs"]),{})
            if job.get("status")!="submitted":
                raise RuntimeError("The current analysis has not submitted its completion job. Check the submission receipt.")
            env["FLT_AFTER_ANALYSIS"]=str(int(job["job_id"]))
    elif plan_only:
        run = "planned"
    else:
        raise RuntimeError(f"No {'completed' if paper else 'active'} run for {env['FLT_PANEL']}. Run ./flt.sh run first.")
    result = base / run
    tmp = root / "tmp" / env["FLT_PANEL"] / run
    env.update(FLT_RUN_ID=run,FLT_OUT=str(result),FLT_REPORTS=str(root/"main/reports"/env["FLT_PANEL"]/run),
               FLT_PREP=str(tmp/"prepared"),FLT_COHORT=str(tmp/"cohort"),FLT_TMP=str(tmp),
               FLT_SMR_INPUT=str(tmp/"smr-input"))
    if new and not plan_only:
        design=result/"design"
        design.mkdir(parents=True)
        frozen={key:env[key] for key in ("FLT_DESIGN","FLT_FOLLOWUP_LIMIT","FLT_OUTCOME_COMMON",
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
        env.update(frozen); atomic_json(design/"environment.json",frozen)

def activate(env,plan):
    result=Path(env["FLT_OUT"])
    atomic_json(result.parent/"active.json",{"run":result.name,"plan":str(plan)})

def complete(env):
    result=Path(env["FLT_OUT"])
    atomic_json(result/"complete.json",{"run":result.name})
    atomic_json(result.parent/"completed.json",{"run":result.name})
