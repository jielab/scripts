"""One current analysis, with a generation identifier independent of its path."""

# Run paths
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


# Run the pooled screen, then one concurrent food-pair and beverage job per outcome.
import subprocess
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED


# Execute ready jobs within the local process and CPU budgets.
def dispatch_local(tasks, weights, logs, max_jobs, cores):
    def execute(name, job):
        with (logs / (name + ".out")).open("w") as out, (logs / (name + ".err")).open("w") as err:
            return subprocess.run(["bash", str(job["path"])], stdout=out, stderr=err).returncode

    return run_ready(tasks, weights, max_jobs, cores, execute)


def run_ready(tasks, weights, max_jobs, cores, execute):
    if min(max_jobs, cores) < 1:
        raise ValueError("Local worker limits must be positive")
    pending = {job["key"]: job for job in tasks}
    running, succeeded, failed = {}, set(), set()

    with ThreadPoolExecutor(max_workers=max_jobs) as pool:
        while pending or running:
            capacity = cores - sum(weight for _, weight in running.values())
            for name, job in list(pending.items()):
                prerequisites = {dep for dep, condition in job["depends"] if condition == "done"}
                if prerequisites & failed:
                    failed.add(name)
                    del pending[name]
                    print("[BLOCKED]", name, flush=True)
                    continue
                weight = weights[name]
                if weight > cores:
                    raise ValueError(f"{name} requests {weight} CPUs, local budget is {cores}")
                if not prerequisites <= succeeded or weight > capacity or len(running) >= max_jobs:
                    continue
                running[pool.submit(execute, name, job)] = name, weight
                del pending[name]
                capacity -= weight
                print("[START]", name, flush=True)
            if running:
                done, _ = wait(running, return_when=FIRST_COMPLETED)
                for future in done:
                    name, _ = running.pop(future)
                    rc = future.result()
                    (failed if rc else succeeded).add(name)
                    print("[FAILED]" if rc else "[DONE]", name, flush=True)
            elif pending and not any(any(dep in failed for dep, _ in job["depends"]) for job in pending.values()):
                raise ValueError(f"Unresolvable prerequisites: {sorted(pending)}")
    return int(bool(failed))


def group_jobs(jobs, cores, node_slots):
    groups, owners = {}, {}
    for name, job in jobs.items():
        stage = job["stage"]
        if stage=="sweet-study":
            key = "flt-nhb-" + job["env"]["FLT_STUDY_GRID"]
        elif stage.startswith("pair-") or stage in {"sweet-fit", "sweet-collect", "sweet-genetics"}:
            key = "flt-followup-" + job["env"]["FLT_OUTCOME"]
        elif stage in {"sweet-clean", "complete"}:
            key = "flt-finish"
        else:
            key = "flt-pooled-screen"
        groups.setdefault(key, {})[name] = job
        owners[name] = key

    result = {}
    for key, tasks in groups.items():
        deps = list(dict.fromkeys(owners[d] for t in tasks.values()
                                  for d in t["deps"] if owners[d] != key))
        if key == "flt-finish":
            # Sweet export cleanup precedes writing the completion marker.
            budget = 1
        else:
            budget = min(cores, sum(t["cores"] for t in tasks.values()))
        slots = max(budget, max(t["slots"] for t in tasks.values())) if node_slots else budget
        # Start the long assay scans as soon as their exported inputs are ready.
        order = sorted(tasks, key=lambda name: tasks[name]["stage"] != "sweet-fit")
        result[key] = dict(stage="task-group", deps=deps, env={}, cores=budget,
                           slots=slots, tasks=tasks, task_order=order)
    return result


def run_group(job, run_task):
    tasks = job["tasks"]
    budget = job["cores"]
    graph = [dict(key=n, depends=[(d, "done") for d in tasks[n]["deps"] if d in tasks])
             for n in job["task_order"]]
    memory_heavy = {"pair-overlap", "pair-placo", "pair-smr", "pair-coloc"}
    # These stages read full GWAS tables; run one shard at a time per trait job.
    # The task still receives its declared CPU budget; this is admission control.
    weights = {n: budget if t.get("stage") in memory_heavy else t["cores"]
               for n, t in tasks.items()}
    return run_ready(graph, weights, budget, budget, run_task)
