"""Plan and run FLT stages with 0os.sh mode detection and LSF job dependencies."""
import argparse
import csv
import fcntl
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

CODE = Path(__file__).resolve().parent
CONFIG = CODE.parent / "config"
sys.path.insert(0, os.getenv("FLT_SHARED", str(CODE.parents[1] / "0f")))
from lsf_submit import submit_attempt, require_submitted
from submission_io import atomic_json
from gwas_inputs import outcomes, adjustments as selected_adjustments, resolve_common
from phewas_reference import needed as reference_files_needed

ANALYSIS = {
    **{s: [] for s in ("sweet-export","sweet-fit","sweet-genetics","sweet-collect","sweet-clean")},
    "references": ["annotation_refs.py"],
    "prepare": ["s0_1_flt.R", "s0_2_outcome.R", "s0_3_lifestyle_36vars.R", "s0_4_prepare_data.R"],
    "cox": ["s1_1_cox.R"], "cox-sensitivity": ["cox_sensitivity.R"],
    "cross-section":["cross_section.R"], "screen": ["screen.R"], "baseline": ["baseline.R"], "complete": [],
    **{name: [] for name in __import__("followup").STAGES},
    "covariate-mr": ["s2_1_uvmr.R"], "ea-discovery": ["education_discovery.R"],
    "uvmr-instruments": ["s2_1_uvmr.R"], "uvmr-forward": ["s2_1_uvmr.R"],
    "uvmr-reverse": ["s2_1_uvmr.R"], "uvmr": ["uvmr_collect.R"],
    "mvmr": ["s2_2_mvmr.R"],
    "ldsc-input": ["s3_1_ldsc_hdl.R"], "ldsc-pairs": ["s3_1_ldsc_hdl.R"],
    "ldsc": ["s3_1_ldsc_hdl.R"],
}
PAPER = {name: ["systematic_paper.py"] for name in
         ["fig1","fig2","fig3","fig4","fig5","tables","supplement"]}
INSTALL = {"install": ["install.R"], "check": ["install.R", "software_install.py"]}


def graph(entry, module, registry, cores, slots):
    jobs = {}
    reference_job = None

    def add(stage, *, variant="", deps=(), cpus=1, env=None, heavy=False):
        tag = f"{stage}-{variant}" if variant else stage
        name = ("flt-paper-" if entry == "flt.paper.sh" else "flt-") + tag
        if name in jobs or not re.fullmatch(r"[A-Za-z0-9-]+(?:_[A-Za-z0-9-]+)*", name):
            raise ValueError(f"Invalid or duplicate job name {name}")
        jobs[name] = dict(stage=stage, deps=list(deps) or ([reference_job] if reference_job else []), cores=min(cpus, cores),
                          slots=slots if heavy else min(cpus, cores), env=env or {})
        return name

    if entry == "install.sh":
        add({"run":"install","check":"check"}[module], cpus=cores, heavy=True)
        return jobs
    if entry == "flt.paper.sh":
        for stage in PAPER if module == "run" else [module]:
            add(stage, cpus=1)
        if module == "run":
            add("finalize",deps=list(jobs),cpus=1)
        return jobs

    reference_job = add("prepare", cpus=4 if os.getenv("FLT_DESIGN", "integrated") == "integrated" else 1)
    outcome_ids = [row["id"] for row in registry]
    full = module == "run"
    cohort_design = os.getenv("FLT_DESIGN","integrated")=="integrated"
    has_survival = cohort_design and any(r["cohort"] for r in registry)
    adjustments = selected_adjustments(dict(os.environ, FLT_CONFIG=str(CONFIG)))
    prep = reference_job if cohort_design else None
    for stage in ("baseline","cross-section","cox","cox-sensitivity"):
        if cohort_design and (stage in {"baseline","cross-section"} or has_survival) and (full or module == stage):
            add(stage, deps=[prep] if prep else [], cpus=4 if stage=="cox-sensitivity" else 1)
    uv = None
    if full or module == "uvmr":
        instrument_jobs = [
            add("uvmr-instruments", variant=str(i), cpus=2,
                env={"FLT_SHARD": str(i), "FLT_SHARDS": "6"})
            for i in range(1, 7)
        ]
        forward = [add("uvmr-forward", variant=y, deps=instrument_jobs,
                       cpus=2, env={"FLT_OUTCOME": y}) for y in outcome_ids]
        reverse = add("uvmr-reverse", deps=instrument_jobs, cpus=min(cores, 8), heavy=True)
        uv = add("uvmr", deps=forward + [reverse])
    if adjustments and set(outcome_ids)-{r["id"] for r in adjustments} and (full or module == "covariate-mr"):
        add("covariate-mr", deps=instrument_jobs if full else [], cpus=2)
    if full or module == "mvmr":
        add("mvmr", deps=[uv] if uv else [], cpus=2, heavy=True)
    if full or module == "ldsc":
        inputs = [add("ldsc-input", variant=str(i), cpus=2,
                      env={"FLT_SHARD": str(i), "FLT_SHARDS": "8"}) for i in range(1, 9)]
        # Pack four independent five-worker fits into the default 20-slot group.
        fit_cores = 5 if cores == 20 else min(cores, 8)
        fits = [add("ldsc-pairs", variant=y, deps=inputs, cpus=fit_cores,
                    env={"FLT_OUTCOME": y}, heavy=True) for y in dict.fromkeys(outcome_ids + [r["id"] for r in adjustments])]
        add("ldsc", deps=fits)
    discovery = [add("ea-discovery", variant=row["id"], cpus=min(cores, 8),
                     env={"FLT_OUTCOME": row["id"]}) for row in registry if row["overlap_protocol"] == "EA4"]
    screen_inputs = [key for key in ("flt-cox", "flt-cross-section", "flt-uvmr", "flt-mvmr", "flt-ldsc") if key in jobs]
    screen = add("screen", deps=screen_inputs + discovery) if full or module == "screen" else None
    for y in outcome_ids:
        from followup import STAGES
        shards=int(os.getenv("FLT_FOLLOWUP_SHARDS","1"))
        for stage, parents in STAGES.items():
            if stage=="pair-cohort" and not cohort_design: continue
            if full or module==stage:
                for index in range(1,shards+1):
                    variant=y if shards==1 else f"{y}-s{index}"
                    deps=([f"flt-{parent}-{variant}" for parent in parents] or [screen]) if screen else []
                    add(stage,variant=variant,deps=deps,cpus=min(cores,6),
                        heavy=stage in {"pair-placo","pair-annotation","pair-smr"},
                        env={"FLT_OUTCOME":y,"FLT_FOLLOWUP_SHARD":str(index),"FLT_FOLLOWUP_SHARDS":str(shards)})
    if full:
        from followup import add_jobs
        add_jobs(add, outcome_ids, cohort_design, prep, inputs, cores)
        if os.environ.get("FLT_ARTICLE")=="1" and "edu" in outcome_ids and cohort_design:
            if "flt-sweet-genetics-edu" not in jobs:
                raise ValueError("The article requires the full food manifest including G738 and G855")
            for key in ("edu","eduYcog","eduNcog"):
                add("sweet-study",variant=key,deps=[screen],env={"FLT_STUDY_GRID":key},
                    cpus=min(cores,8),heavy=True)
        parents={dep for job in jobs.values() for dep in job["deps"]}
        add("complete",deps=[name for name in jobs if name not in parents])
    return jobs


def parallel_screen(jobs, cores):
    """Release GWAS scans once their references are ready, independently of cohort preparation."""
    jobs["flt-references"] = dict(stage="references", deps=[], env={}, cores=1, slots=1)
    prep = jobs["flt-prepare"]
    prep["env"]["FLT_SPLIT_REFERENCES"] = "1"
    if prep["cores"] > 1:
        prep["cores"] = prep["slots"] = min(12, cores)
    for job in jobs.values():
        if job["stage"] in {"uvmr-instruments", "ldsc-input", "ea-discovery"}:
            job["deps"] = ["flt-references" if d == "flt-prepare" else d for d in job["deps"]]
    return topological_jobs(jobs)


def separate_brainmeta(groups):
    # SMR merge is serial. Do not hold a 40-slot allocation while waiting for it.
    name = "flt-brainmeta"
    for group in groups.values():
        affected = [t for t in group["tasks"].values() if t["stage"] in {"pair-smr","pair-coloc","sweet-study"}]
        if affected:
            group["deps"].append(name)
            for task in affected:
                task["deps"].append(name)
    return topological_jobs({name: dict(stage="brainmeta", deps=[], env={}, cores=1, slots=1), **groups})


def bundle_followups(jobs):
    """Keep cohort/overlap separate; run the genetic DAG in one job per outcome."""
    stages = ("pair-placo", "pair-loci", "pair-smr", "pair-annotation",
              "pair-coloc", "pair-phewas")
    groups = {}
    owner = {}
    for name, job in jobs.items():
        if job["stage"] in stages:
            suffix = name[len("flt-" + job["stage"] + "-"):]
            bundle = "flt-pair-genetics-" + suffix
            groups.setdefault(bundle, {})[name] = job
            owner[name] = bundle
    result = {}
    for name, job in jobs.items():
        target = owner.get(name, name)
        if target in result:
            continue
        if name in owner:
            tasks = groups[target]
            order = sorted(tasks, key=lambda n: stages.index(tasks[n]["stage"]))
            deps = [d for n in order for d in tasks[n]["deps"] if d not in tasks]
            result[target] = dict(stage="pair-genetics", env=job["env"],
                cores=max(t["cores"] for t in tasks.values()),
                slots=max(t["slots"] for t in tasks.values()),
                deps=list(dict.fromkeys(owner.get(d, d) for d in deps)),
                task_order=order, tasks=tasks)
        else:
            result[target] = dict(job, deps=list(dict.fromkeys(
                owner.get(d, d) for d in job["deps"])))
    return topological_jobs(result)


def topological_jobs(result):
    # JSON receipts sort keys; scheduler submission must follow dependencies.
    ordered = {}
    while len(ordered) < len(result):
        ready = [n for n, j in result.items() if n not in ordered
                 and all(d in ordered for d in j["deps"])]
        if not ready:
            raise ValueError("Cyclic or missing dependency in bundled follow-up graph")
        ordered.update((n, result[n]) for n in ready)
    return ordered


def bundle_serial(jobs):
    """Contract single-consumer chains after removing redundant dependencies."""
    jobs = {n: dict(j, deps=list(j["deps"])) for n, j in topological_jobs(jobs).items()}
    ancestors = {}
    for name, job in jobs.items():
        ancestors[name] = set(job["deps"])
        for dep in job["deps"]:
            ancestors[name].update(ancestors[dep])
        job["deps"] = [d for d in job["deps"]
                       if not any(d in ancestors[other] for other in job["deps"] if other != d)]
    while True:
        consumers = {n: [] for n in jobs}
        for n, j in jobs.items():
            for dep in j["deps"]: consumers[dep].append(n)
        pair = next(((n, users[0]) for n, users in consumers.items()
                     if len(users) == 1 and jobs[users[0]]["deps"] == [n]
                     and jobs[n]["stage"] != "prepare"), None)
        if pair is None: break
        parent, child = pair
        bundle = parent + "-chain"
        tasks = {}
        for name in pair:
            job = jobs[name]
            tasks.update(job["tasks"] if "tasks" in job else {name: job})
        # Internal task receipts, not scheduler bundle names, express dependencies.
        for name in pair:
            job = jobs[name]
            if "tasks" in job:
                last = job["task_order"][-1]
                for task in tasks.values():
                    task["deps"] = [last if dep == name else dep for dep in task["deps"]]
        order = [n for name in pair for n in jobs[name].get("task_order", [name])]
        jobs[bundle] = dict(stage="serial", deps=jobs[parent]["deps"], env={},
                            cores=max(jobs[n]["cores"] for n in pair),
                            slots=max(jobs[n]["slots"] for n in pair),
                            tasks=tasks, task_order=order)
        del jobs[parent], jobs[child]
        for job in jobs.values():
            job["deps"] = list(dict.fromkeys(bundle if d in pair else d for d in job["deps"]))
            for task in job.get("tasks", {}).values():
                task["deps"] = list(dict.fromkeys(bundle if d in pair and d not in job["tasks"] else d
                                                 for d in task["deps"]))
    return topological_jobs(jobs)


def software_environment(args):
    root = Path(args.dir_output or os.environ["FLT_PROJECT"]).expanduser().resolve()
    paper = root / "paper"
    env = {key: value for key, value in os.environ.items()
           if (key.startswith(("FLT_","SWEET_SUMSTATS_")) or key in ("SWEET_SCHOOL_TSV","SWEET_DISCOUNT","SWEET_DISCOUNT_DIRECTION"))
           and not re.search("TOKEN|PASSWORD|JWT|SECRET|KEY", key)}
    if args.entry=="flt.sh" and env.get("FLT_COHORT_RDS"):
        raise ValueError("Unset FLT_COHORT_RDS. Rebuild food liking from the questionnaire.")
    if args.entry=="flt.sh" and any(k.startswith("SWEET_SUMSTATS_") and v for k,v in env.items()):
        raise ValueError("Remove SWEET_SUMSTATS_* overrides. New runs prepare their own LD score inputs.")
    env.update(FLT_REFERENCE_CACHE=str(root / "tmp/references"),
               FLT_PROJECT=str(root), FLT_CONFIG=str(CONFIG), FLT_PANEL=args.panel,
               FLT_OUT=str(root / "main"), FLT_REPORTS=str(root / "main"),
               FLT_QC=str(root / "qc"), FLT_TMP=str(root / "tmp"), FLT_CACHE=str(root / "cache"),
               FLT_NATIVE=str(root / "main/03annotation/native"),
               FLT_PLACO_DIR=str(root / "main/03placo"), 
               FLT_PREP=str(root / "tmp/prepared"), FLT_COHORT=str(root / "tmp/cohort"), FLT_SMR_INPUT=str(root / "tmp/smr-input"),
               FLT_PUBLIC=str(paper / "main"), FLT_PAPER=str(paper / "tmp/build"), FLT_PAPER_REPORTS=str(paper / "qc"),
               FLT_PAPER_TMP=str(paper / "tmp"))
    from brain_panel import register
    register(env)
    return root, env


def invoke(script, env, *args):
    path = CODE / script
    r_command = ["bash", str(CODE / "r_runtime.sh")]
    command = {".R": [*r_command, "--vanilla"], ".sh": ["bash"],
               ".py": [env["FLT_PYTHON"]]}[path.suffix]
    kwargs = dict(cwd=CODE.parent, env=dict(os.environ, **env), check=True)
    if env.get("FLT_PAIR_LOG"):
        log = Path(env["FLT_PAIR_LOG"])
        log.parent.mkdir(parents=True, exist_ok=True)
        with Path(str(log)+".out").open("a") as out, Path(str(log)+".err").open("a") as err:
            print(f"[EXEC] {script}", file=out, flush=True)
            try:
                subprocess.run(command + [str(path), *args], stdout=out, stderr=err, **kwargs)
            except subprocess.CalledProcessError:
                out.flush(); err.flush()
                for suffix in (".err", ".out"):
                    detail = Path(str(log)+suffix)
                    with detail.open("rb") as source:
                        source.seek(max(0, detail.stat().st_size-8192))
                        tail = source.read().decode(errors="replace")
                    print(f"[FAILED PROGRAM] {script}: {detail}\n{tail}", file=sys.stderr, flush=True)
                raise
    else:
        subprocess.run(command + [str(path), *args], **kwargs)


def worker(plan_path, name):
    path = Path(plan_path)
    plan = json.loads(path.read_text())
    job = plan["jobs"].get(name)
    if job is None:
        job = next((j["tasks"][name] for j in plan["jobs"].values()
                    if name in j.get("tasks", {})), None)
        if job is None:
            raise KeyError(name)
    stage = job["stage"]
    env = dict(os.environ, **plan["env"])
    env.update(job["env"])
    if stage not in INSTALL and env.get("FLT_RUN_ID"):
        from provenance import verify
        info=verify(Path(env["FLT_OUT"]),complete=stage in PAPER or stage=="paper-check")
        if info["generation"] != env["FLT_RUN_ID"]:
            raise RuntimeError("Stale FLT job for an earlier analysis")
    temp = Path(env["FLT_PAPER_TMP"] if stage in PAPER else env["FLT_TMP"]) / name
    temp.mkdir(parents=True, exist_ok=True)
    env.update(WORKFLOW_CORES=str(job["cores"]), R_DATATABLE_NUM_THREADS=str(job["cores"]),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               TMPDIR=str(temp), VROOM_TEMP_PATH=str(temp), VROOM_THREADS="1")
    for key in ("FLT_OUT", "FLT_QC", "FLT_REPORTS",
                "FLT_PREP", "FLT_COHORT", "FLT_SMR_INPUT"):
        Path(env[key]).mkdir(parents=True, exist_ok=True)
    for dep in job["deps"]:
        state = json.loads((path.parent / f"{dep}.status.json").read_text())["status"]
        if state not in {"done", "skipped"}:
            raise RuntimeError(f"Incomplete prerequisite {dep}")

    report = Path(plan["qc"]) / f"{name}.json"
    result = path.parent / f"{name}.status.json"

    def status(state, detail=""):
        data = dict(stage=stage, status=state, detail=detail, plan=str(path))
        atomic_json(result, data)
        atomic_json(report, data)
        print(f"[{state.upper()}] {name}" + (f" {detail}" if detail else ""), flush=True)

    # Guard against two plans writing the same scientific stage concurrently.
    with (Path(plan["qc"]) / f"{name}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        status("running")
        try:
            os.environ.update({k: v for k, v in env.items() if k.startswith("FLT_")})
            if "tasks" in job:
                logs = path.parent / "task-logs"
                logs.mkdir(exist_ok=True)
                def run_task(task, _):
                    task_status = path.parent / f"{task}.status.json"
                    if task_status.is_file() and json.loads(task_status.read_text())["status"] in {"done", "skipped"}:
                        print(f"[REUSE] {task}", flush=True)
                        return 0
                    print(f"[TASK] {task}", flush=True)
                    with (logs / f"{task}.out").open("a") as out, (logs / f"{task}.err").open("a") as err:
                        argv = [env["FLT_PYTHON"], str(Path(__file__).resolve()), "worker", str(path), task]
                        try:
                            subprocess.run(argv, env=env, stdout=out, stderr=err, check=True)
                        except subprocess.CalledProcessError as exc:
                            if stage != "task-group":
                                raise
                            print(f"[FAILED TASK] {task}, exit {exc.returncode}. See {logs}/{task}.err", flush=True)
                            return exc.returncode
                    return 0

                if stage == "task-group":
                    from run_paths import run_group
                    if run_group(job, run_task):
                        raise RuntimeError(f"Incomplete tasks in {name}. See {logs}")
                else:
                    for task in job["task_order"]:
                        run_task(task, None)
                reason = None
            elif stage == "paper-check":
                check_paper_runtime(plan["jobs"], env)
                reason = None
            elif stage=="finalize":
                final_root=Path(env["FLT_PUBLIC"])
                edition=Path(env["FLT_EDITION"])
                finalize_publication(edition,path.parent.name)
                final_root.mkdir(parents=True,exist_ok=True)
                import shutil
                for file in sorted(edition.iterdir()):
                    tmp=final_root/("."+file.name+".new")
                    shutil.copyfile(file,tmp)
                    tmp.replace(final_root/file.name)
                finalize_publication(final_root,path.parent.name)
                reason = None
            elif stage in PAPER:
                with tempfile.TemporaryDirectory(dir=temp) as build:
                    env["FLT_PAPER"] = build
                    env["FLT_PAPER_TMP"] = str(temp)
                    reason = run_stage(stage, env)
                    if reason:
                        raise RuntimeError(reason)
                    publish(stage, Path(build), Path(env.get("FLT_EDITION",env["FLT_PUBLIC"])))
            else:
                reason = run_stage(stage, env)
        except Exception as exc:
            status("failed", str(exc))
            raise
        status("skipped" if reason else "done", reason or "")


def run_stage(stage, env):
    from publication_python import inspect, smr_panels

    issues = inspect(env)
    env["FLT_RUN_HDL"] = "FALSE" if "hdl" in issues else "TRUE"
    env["FLT_SMR_TISSUES"] = " ".join(tissue for tissue in smr_panels(env) if tissue not in issues)
    if "smr" in issues:
        env["FLT_SMR_TISSUES"] = ""
    if stage in ("pair-smr","pair-coloc") and env.get("FLT_BRAINMETA"):
        needed = [issues[k] for k in ("BrainMeta_Cortex","eQTLGen","Whole_Blood","smr","mr_ld") if k in issues]
        if needed: raise RuntimeError("Required SMR resources unavailable on worker: " + "; ".join(needed))
        from brain_panel import bind
        bind(env)
    if stage=="sweet-study" and env.get("FLT_BRAINMETA") and "BrainMeta_Cortex" in env["FLT_SMR_TISSUES"]:
        from brain_panel import bind
        bind(env)
    if stage == "references" or stage.startswith("pair-") or stage in PAPER:
        from publication_python import interpreter
        env["FLT_PYTHON"] = interpreter(env)
    if stage == "references":
        from check_ready import gwas_audit
        import shutil
        gwas_audit(env, Path(env["FLT_REPORTS"])/"gwas-inputs.tsv")
        shutil.copy2(Path(env["FLT_REPORTS"])/"gwas-inputs.tsv",Path(env["FLT_OUT"])/"design/gwas-inputs.tsv")
    if stage in {"prepare", "brainmeta"}:
        if stage == "brainmeta" or env.get("FLT_PREPARE_BRAINMETA") == "1":
            from brain_panel import prepare as prepare_brain
            prefix = prepare_brain(env)
            atomic_json(Path(env["FLT_REPORTS"]) / "brainmeta-reference.json",
                        dict(panel="BrainMeta_Cortex", source=env["FLT_BRAINMETA"], prefix=str(prefix)))
        if stage == "brainmeta":
            return
        if env.get("FLT_SPLIT_REFERENCES") != "1":
            run_stage("references", env)
        if env.get("FLT_DESIGN", "integrated") == "integrated":
            from prepare_cache import prepare
            prepare(env, invoke)
            import shutil
            shutil.copy2(Path(env["FLT_REPORTS"])/"cohort-flow.csv",Path(env["FLT_OUT"])/"design/cohort-flow.csv")
        return
    if stage.startswith("sweet-"):
        from followup import execute
        from publication_python import interpreter
        return execute(stage, dict(env, FLT_PYTHON=interpreter(env)))
    if stage=="complete":
        from run_paths import complete
        if env.get("FLT_ARTICLE")=="1":
            from publication_python import interpreter
            subprocess.run([interpreter(env),str(Path(env["FLT_CODE"]).parent/"study"/"verify.py")],check=True,env=env)
        return complete(env)
    if stage.startswith("pair-"):
        for key in ("OPC","AST"):
            var="FLT_SINGLEBRAIN_"+key
            env[var]=str(Path(env["FLT_OUT"])/"molecular"/(key+".tsv")) if env.get(var) and env.get("FLT_OUTCOME")=="edu" else ""
        from followup import run
        return run(stage,env,invoke)
    if stage in PAPER:
        if not (Path(env["FLT_OUT"])/"complete.json").is_file():
            raise RuntimeError("Analysis completion marker missing")
        if stage=="fig1" and (Path(env["FLT_OUT"])/"01cox/cox_results_table.csv").exists():
            invoke("s9_fig1.R",env)
        else:
            invoke("systematic_paper.py",env,stage)
        return
    scripts = ANALYSIS.get(stage) or PAPER.get(stage) or INSTALL[stage]
    if stage in {"covariate-mr","ldsc-input", "ldsc-pairs", "ldsc", "uvmr-instruments", "uvmr-forward", "uvmr-reverse"}:
        env["FLT_PHASE"] = stage
    if stage == "install":
        install_root = Path(env["FLT_R_LIBRARY"]).parent
        install_root.mkdir(parents=True, exist_ok=True)
        with (install_root / "install.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            # Network preparation runs inside install.sh run on the login
            # host; worker installation consumes the prepared offline cache.
            invoke("publication_python.py", env, "--check", *(["--mri"] if env["FLT_DESIGN"] == "integrated" else []))
            invoke("install.R", env)
            invoke("install.R", env, "--check")
            invoke("software_install.py", env, "--check")
    else:
        if stage=="check":
            invoke("publication_python.py", env, "--check", *(["--mri"] if env["FLT_DESIGN"] == "integrated" else []))
        for script in scripts:
            invoke(script, env, *(['--check'] if stage == "check" and script in {"install.R", "software_install.py"} else []))


def prepare_installation(env):
    """Prepare network dependencies before submitting the offline install job."""
    install_root = Path(env["FLT_R_LIBRARY"]).parent
    install_root.mkdir(parents=True, exist_ok=True)
    with (install_root / "install.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        print("[SOFTWARE] Checking/preparing missing Python, R and executable dependencies", flush=True)
        invoke("publication_python.py", env, *(["--mri"] if env["FLT_DESIGN"] == "integrated" else []))
        invoke("software_install.py", env)
        if env["FLT_INSTALL_OFFLINE"] == "TRUE":
            invoke("prefetch.R", env)


def publish(stage, build, destination):
    if stage.startswith("fig"):
        names = [stage.capitalize() + ".pdf"]
    elif stage == "tables":
        names = ["Table1.xlsx", "Supplementary_Tables.xlsx"]
    elif stage == "supplement":
        names = [f"FigS{i}.pdf" for i in range(1,10)]
    else:
        raise ValueError(f"Unknown publication stage {stage}")
    for name in names:
        path = build/name
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"{stage} did not produce {name}")
    destination.mkdir(parents=True, exist_ok=True)
    for name in names:
        (build/name).replace(destination/name)


def finalize_publication(folder, run):
    names = [f"Fig{i}.pdf" for i in range(1,6)] + [f"FigS{i}.pdf" for i in range(1,10)]
    for name in names+["Table1.xlsx","Supplementary_Tables.xlsx"]:
        if not (folder/name).is_file() or (folder/name).stat().st_size==0:
            raise RuntimeError(f"Publication incomplete: {name}")


def ensure_idle(root):
    # Reject all live FLT stages, including readers in the paper workflow.
    if os.environ.get("submit") != "hpc":
        return
    result = subprocess.run(["bjobs","-w"],capture_output=True,text=True,timeout=30)
    if result.returncode and "No unfinished job found" not in result.stderr:
        raise RuntimeError("Cannot check active FLT jobs: " + result.stderr)
    live = [r[0] for line in result.stdout.splitlines() if len(r:=line.split())>=7
            and r[6].startswith("flt-") and r[2] not in {"DONE","EXIT","ZOMBI"}]
    if live:
        raise RuntimeError("FLT jobs still active: " + ", ".join(live))


def write_plan(base, env, jobs, module, queue):
    jobs_root = base / "jobs"
    jobs_root.mkdir(parents=True, exist_ok=True)
    with (jobs_root / "dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        analysis = env.get("FLT_RUN_ID") and base == Path(env["FLT_PROJECT"])
        if analysis:
            import shutil
            folder=jobs_root/module
            if folder.exists():
                old=json.loads((folder/"plan.json").read_text())
                if old["env"].get("FLT_PROJECT") != str(base) or folder.is_symlink():
                    raise ValueError(f"Unexpected job directory: {folder}")
                shutil.rmtree(folder)
            folder.mkdir()
        else:
            number=1
            while True:
                folder=jobs_root/(module if number==1 else f"{module}-{number}")
                try:
                    folder.mkdir()
                    break
                except FileExistsError:
                    number+=1
    log_dir=base/"logs"/folder.name
    log_dir.mkdir(parents=True,exist_ok=True)
    qc = base / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    if "flt-paper-finalize" in jobs:
        env=dict(env,FLT_EDITION=str(base/"tmp"/"editions"/folder.name))
    path = folder / "plan.json"
    atomic_json(path, {"env": env, "jobs": jobs, "qc": str(qc),"queue":queue})
    tasks = []
    for name, job in jobs.items():
        cmd = folder / f"{name}.cmd"
        argv = [env["FLT_PYTHON"], str(Path(__file__).resolve()), "worker", str(path), name]
        cmd.write_text("#!/usr/bin/env bash\nset -euo pipefail\nexec " + shlex.join(argv) + "\n")
        lsf = ["bsub", "-J", name, "-q", queue, "-n", str(job["slots"]), "-R", "span[hosts=1]",
               "-oo", str(log_dir / f"{name}.out"), "-eo", str(log_dir / f"{name}.err")]
        tasks.append(dict(key=name, path=cmd, argv=lsf, depends=[(dep, "done")
                                 for dep in job["deps"]]))
    return path, tasks, log_dir


def reject_active_jobs(path, jobs):
    names = {task for name, job in jobs.items() for task in job.get("tasks", {name: job})}
    previously_submitted = {}
    for receipt in path.parent.parent.glob("*/submission.json"):
        old_plan = receipt.with_name("plan.json")
        old_jobs = json.loads(old_plan.read_text())["jobs"] if old_plan.is_file() else {}
        for name, row in json.loads(receipt.read_text()).items():
            members = old_jobs.get(name, {}).get("tasks", {name})
            if name not in jobs and names.isdisjoint(members):
                continue
            local_status = receipt.parent / f"{name}.status.json"
            if local_status.is_file() and json.loads(local_status.read_text())["status"] in {"done", "skipped", "failed"}:
                continue
            if row["status"] in {"unknown", "submitting"}:
                raise RuntimeError(f"Earlier submission of {name} is uncertain; inspect {receipt}")
            if row["status"] == "submitted":
                previously_submitted[row["job_id"]] = name
    if not previously_submitted:
        return
    result = subprocess.run(["bjobs", "-a", "-noheader", "-o", "jobid stat", *previously_submitted],
                            capture_output=True, text=True,timeout=20)
    rows = [line.split() for line in result.stdout.splitlines() if len(line.split()) == 2]
    active = [previously_submitted[job_id] for job_id, state in rows
              if job_id in previously_submitted and state not in {"DONE", "EXIT", "ZOMBI"}]
    if active:
        raise RuntimeError("Earlier LSF jobs still active: " + ", ".join(active))


def dispatch(path, tasks, logs):
    from run_paths import activate, completion_job
    plan = json.loads(path.read_text())
    final_job = completion_job(plan["jobs"])
    if os.environ["submit"] == "local":
        if final_job:
            activate(plan["env"], path)
        from run_paths import dispatch_local
        weights = {name: row["cores"] for name, row in plan["jobs"].items()}
        return dispatch_local(tasks, weights, logs, int(os.environ.get("jobs_N", 2)),
                              int(os.environ.get("WORKFLOW_CORES", os.cpu_count() or 1)))

    receipt = path.parent / "submission.json"
    receipts = {}

    def persist(name, row):
        receipts[name] = row
        atomic_json(receipt, receipts)

    # A nested LSF environment must not replace every distinct stage name.
    os.environ.pop("WORKFLOW_JOB_NAME", None)
    with (path.parent.parent / "submit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        reject_active_jobs(path, plan["jobs"])
        env = plan["env"]
        if final_job:
            activate(env, path)
        for task in tasks:
            conditions=[f"{when}({receipts[key]['job_id']})" for key,when in task["depends"]]
            if env.get("FLT_AFTER_ANALYSIS") and not conditions:
                conditions.append(f"done({int(env['FLT_AFTER_ANALYSIS'])})")
            dependency=" && ".join(conditions)
            argv=task["argv"]+(["-w",dependency] if dependency else [])
            name=task["key"]
            def save(row):
                persist(name,dict(row,dependency=dependency))
            result=submit_attempt(argv,path=task["path"],persist=save,wait_capacity=False,
                                  refresh_rejected=False,timeout=60)
            jid=require_submitted(result,receipt)
            print(f"[SUBMITTED] {name} {jid}",flush=True)
    return 0


def lsf_state(job_id):
    jid = str(int(job_id))
    result = subprocess.run(["bjobs", "-a", "-noheader", "-o", "jobid stat", jid],
                            capture_output=True, text=True, timeout=20)
    fields = result.stdout.split()
    if len(fields) == 2 and fields[0] == jid:
        return fields[1]
    if f"Job <{jid}> is not found" in result.stderr + result.stdout:
        return "MISSING"
    raise RuntimeError(f"Cannot verify LSF job {jid}: {result.stderr or result.stdout}")


def resume(args):
    root,env=software_environment(args)
    pointer=root/"main/active.json"
    active=json.loads(pointer.read_text())
    if active["panel"] != args.panel: raise ValueError("Current panel differs")
    plan=Path(active["plan"])
    saved=json.loads(plan.read_text())
    from provenance import compatible_contract, verify
    if not compatible_contract(saved["env"].get("FLT_RUN_CONTRACT"), saved["env"].get("FLT_DESIGN")):raise RuntimeError("Obsolete plan. Start ./flt.sh run")
    info=verify(Path(saved["env"]["FLT_OUT"]))
    if info["generation"] != active["run"] or saved["env"]["FLT_RUN_ID"] != active["run"]:
        raise ValueError("Resume plan does not match the current analysis")
    if (plan.parent / "cancelled.json").exists():
        raise RuntimeError("This graph was cancelled. Start a fresh run with ./flt.sh run.")
    receipt=plan.parent/"submission.json"
    if os.environ["submit"]!="hpc": raise RuntimeError("Resume is an LSF submission command")
    with (plan.parent.parent/"submit.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        state=json.loads(receipt.read_text()) if receipt.is_file() else {}
        finished = set()
        for name,job in topological_jobs(saved["jobs"]).items():
            previous=state.get(name,{})
            marker = plan.parent / (name + ".status.json")
            if marker.is_file() and json.loads(marker.read_text())["status"] in {"done", "skipped"}:
                finished.add(name)
                continue
            if previous.get("status")=="submitted":
                status = lsf_state(previous["job_id"])
                if status == "DONE":
                    raise RuntimeError(f"{name} finished without a success marker. Inspect {marker}")
                if status not in {"EXIT", "MISSING"}:
                    continue
            if previous.get("status") in {"unknown","submitting"}:
                raise RuntimeError(f"Unconfirmed scheduler acknowledgement for {name}. Inspect {receipt} and bjobs before retrying.")
            conditions=[f"done({state[d]['job_id']})" for d in job["deps"] if d not in finished]
            dep=" && ".join(conditions)
            log=root/"logs"/plan.parent.name
            argv=["bsub","-J",name,"-n",str(job["slots"]),"-q",saved.get("queue",args.queue),"-R","span[hosts=1]",
                  "-oo",str(log/(name+".out")),"-eo",str(log/(name+".err"))]+(["-w",dep] if dep else [])
            def persist(row):
                state[name]=dict(row,dependency=dep)
                if previous.get("job_id"):
                    state[name]["previous_job_id"] = previous["job_id"]
                atomic_json(receipt,state)
            result=submit_attempt(argv,path=plan.parent/(name+".cmd"),persist=persist,wait_capacity=False,
                                  refresh_rejected=False,timeout=60)
            print("[SUBMITTED]",name,require_submitted(result,receipt),flush=True)
    return 0

def check_paper_runtime(jobs, env):
    invoke("publication_python.py", env, "--check", "--analysis-only")
    if env["FLT_DESIGN"] == "integrated" and any(j["stage"] == "fig4" for j in jobs.values()):
        invoke("publication_python.py", env, "--check", "--analysis-only", "--mri")
        invoke("tract_atlas.py", env, "--check")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        worker(sys.argv[2], sys.argv[3])
        return 0
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entry")
    parser.add_argument("action")
    parser.add_argument("module", nargs="?")
    parser.add_argument("--dir-output")
    parser.add_argument("--dir-gwas-X", dest="dir_gwas_x")
    parser.add_argument("--dir-gwas-Y", dest="dir_gwas_y")
    parser.add_argument("--gwas-Y", dest="gwas_y")
    parser.add_argument("--dir-gwas-cov")
    parser.add_argument("--gwas-cov")
    parser.add_argument("--rscript", "--r-bin", help="R launcher override")
    parser.add_argument("--python", "--python-bin", help="Python interpreter override")
    parser.add_argument("--cores", type=int, default=int(os.environ["WORKFLOW_CORES"]))
    parser.add_argument("--whole-node", action="store_true")
    parser.add_argument("--panel", choices=["primary", "extended", "available"], default="available")
    parser.add_argument("--queue", default=os.getenv("HPC_CPU_QUEUE", "33"))
    mode = parser.add_mutually_exclusive_group()
    for flag in ("--plan-only", "--dry-run", "--check-inputs"):
        mode.add_argument(flag, action="store_true")
    parser.add_argument("--traits", help="TSV: gwas_id, name, item_raw, category")
    parser.add_argument("--outcomes", help="Outcome registry TSV")
    parser.add_argument("--adjustments", help="Adjustment trait registry TSV; use none for no adjustments")
    parser.add_argument("--design",choices=["integrated","gwas"],default=os.getenv("FLT_DESIGN","integrated"))
    parser.add_argument("--followup-per-outcome",type=int,default=int(os.getenv("FLT_FOLLOWUP_LIMIT","0")))
    parser.add_argument("--paper-per-outcome",type=int,default=3)
    parser.add_argument("--followup-shards",type=int,default=int(os.getenv("FLT_FOLLOWUP_SHARDS","3")))
    parser.add_argument("--followup-layout", choices=["trait","parallel","compact"], default="trait")
    args = parser.parse_args()
    if args.paper_per_outcome<0 or args.followup_shards<1:parser.error("Invalid display limit or shard count")
    os.environ["FLT_PAPER_LIMIT"]=str(args.paper_per_outcome)
    os.environ["FLT_FOLLOWUP_SHARDS"]=str(args.followup_shards)
    if args.followup_per_outcome < 0: parser.error("Follow-up limit must be >=0")
    os.environ["FLT_FOLLOWUP_LIMIT"]=str(args.followup_per_outcome)
    os.environ["FLT_DESIGN"]=args.design
    for key,value in (("FLT_TRAITS",args.traits),("FLT_OUTCOMES",args.outcomes),("FLT_ADJUST",args.adjustments)):
        if value:
            os.environ[key] = str(CONFIG/"no-adjustments.tsv" if key=="FLT_ADJUST" and value=="none" else Path(value).resolve())
    for key, value in (("FLT_EXPOSURE_COMMON", args.dir_gwas_x),
                       ("FLT_OUTCOME_COMMON", args.dir_gwas_y),
                       ("FLT_COVARIATE_COMMON", args.dir_gwas_cov)):
        if value:
            os.environ[key] = resolve_common(value, os.environ["DIR_GWAS"])
    for key, value, registry_file, default in (
            ("FLT_GWAS_Y", args.gwas_y, args.outcomes, "ad,asthma,dementia,edu,mdd"),
            ("FLT_GWAS_COV", args.gwas_cov, args.adjustments, "income,physical_activity")):
        if value is not None:
            if not value.strip(): parser.error(f"{key} requires a nonempty CSV list")
            os.environ[key] = value
        elif registry_file:
            os.environ.pop(key, None)
        elif args.entry == "flt.sh":
            os.environ.setdefault(key, default)
    if args.cores < 1:
        parser.error("--cores must be positive")
    # Hold the same lock across reset, plan publication and submission.
    root = Path(args.dir_output or os.environ["FLT_PROJECT"]).expanduser().resolve()
    if args.dry_run or args.check_inputs:
        return execute(args,parser)
    root.mkdir(parents=True,exist_ok=True)
    with (root/".flt.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        return execute(args,parser)


def execute(args,parser):
    if args.entry=="flt.sh" and args.action=="resume":
        return resume(args)
    if args.entry == "install.sh" and args.action in {"run", "check"}:
        module = args.action
    elif args.action == "run":
        module = args.module or "run"
    else:
        parser.error("Use run [MODULE]; see --help")
    aliases={"references":"prepare", "placo":"pair-placo","loci":"pair-loci","coloc":"pair-coloc","smr":"pair-smr","annotation":"pair-annotation","phewas":"pair-phewas"}
    if args.entry=="flt.sh": module=aliases.get(module,module)
    allowed = (set(PAPER) if args.entry == "flt.paper.sh" else
               set(ANALYSIS) - {"uvmr-instruments", "uvmr-forward", "uvmr-reverse", "ldsc-input", "ldsc-pairs"})
    if module not in allowed | ({"run","check"} if args.entry=="install.sh" else {"run","check"}) or module == "check" and args.entry != "install.sh":
        parser.error(f"Unknown module {module}")
    root, env = software_environment(args)
    registry = outcomes(env) if args.entry == "flt.sh" else []
    from publication_python import inspect
    if args.entry != "flt.paper.sh":
        env["FLT_RUN_HDL"] = "FALSE" if "hdl" in inspect(env) else "TRUE"
    if args.entry=="flt.sh" and module=="run" and env.get("FLT_ARTICLE")=="1":
        if "edu" not in {r["id"] for r in registry} or env.get("FLT_DESIGN")!="integrated":
            env["FLT_ARTICLE"]="0"
        else:
            if not args.plan_only and "hdl" in inspect(env):
                print("[OPTIONAL]",inspect(env)["hdl"],"Figure 3a will show LDSC only.")
            print("[NHB] edu | LDSC + HDL sensitivity (6 × 3) | MR (36) | conditional LDSC | PLACO+ (6) | MAGMA + SMR + Catalog",flush=True)
    slots = args.cores if args.whole_node else None
    if args.whole_node:
        if os.environ["submit"] != "hpc" or args.queue not in {"33","38"}:
            parser.error("--whole-node applies to HPC queue 33 or 38")
        slots = max(args.cores, int(os.getenv(f"QIMING_{args.queue}_CORES", "64" if args.queue=="38" else "40")))
    if args.entry=="flt.sh" and module!="run":
        all_jobs=graph(args.entry,"run",registry,args.cores,slots)
        needed={name for name,job in all_jobs.items() if job["stage"]==module}
        if not needed: parser.error(f"No eligible {module} stage in this study design")
        for name,job in reversed(list(all_jobs.items())):
            if name in needed: needed.update(job["deps"])
        jobs={name:job for name,job in all_jobs.items() if name in needed}
    else:
        jobs=graph(args.entry,module,registry,args.cores,slots)
    if slots is None:
        for job in jobs.values():
            job["slots"] = job["cores"]
    reference_stages = set(ANALYSIS) if args.entry == "flt.sh" and module == "prepare" else {j["stage"] for j in jobs.values()}
    if any(j["stage"] == "sweet-genetics" for j in jobs.values()) and "edu" in {r["id"] for r in registry}:
        env["FLT_REQUIRE_COMPONENTS"] = "1"
    env["FLT_REFERENCE_FILES"] = " ".join(reference_files_needed(reference_stages, registry))
    env["FLT_PREPARE_BRAINMETA"] = "1" if env.get("FLT_BRAINMETA") and {"pair-smr","pair-coloc"} & reference_stages else "0"
    scheduled_jobs = jobs
    if args.entry == "flt.sh":
        if args.followup_layout == "trait":
            from run_paths import group_jobs
            split = module == "run" and os.environ["submit"] == "hpc"
            if split:
                jobs = parallel_screen(jobs, args.cores)
            # Keep a single heavy shard in flight, parallelizing pairs within it.
            if os.environ["submit"] == "hpc" and args.cores >= 18:
                for task in jobs.values():
                    if task["stage"] in {"pair-overlap", "pair-placo", "pair-smr"}:
                        task["cores"] = 18
                        task["slots"] = max(18, task["slots"] or 0)
                        task["env"]["FLT_PAIR_WORKERS"] = "3"
            scheduled_jobs = topological_jobs(group_jobs(jobs, args.cores, slots))
            if split and env["FLT_PREPARE_BRAINMETA"] == "1":
                scheduled_jobs = separate_brainmeta(scheduled_jobs)
                env["FLT_PREPARE_BRAINMETA"] = "0"
        elif args.followup_layout == "compact":
            scheduled_jobs = bundle_serial(bundle_followups(jobs))
        else:
            scheduled_jobs = bundle_serial(jobs)
    paper = args.entry == "flt.paper.sh"
    queue_checks = paper and os.environ["submit"] == "hpc" and not args.check_inputs
    if queue_checks:
        # Keep the analysis dependency on the first job and gate all renderers on it.
        key = "flt-paper-check"
        scheduled_jobs = {key: dict(stage="paper-check", deps=[], cores=1, slots=1, env={}), **jobs}
        for job in jobs.values():
            if not job["deps"]:
                job["deps"] = [key]
    base = root / "paper" if paper else root
    if args.dry_run:
        for name, job in scheduled_jobs.items():
            print(name, job["slots"], ",".join(job["deps"]) or "-", sep="\t")
        return 0
    if args.entry == "install.sh":
        base=root/"install"
        for key in ("FLT_OUT","FLT_REPORTS","FLT_TMP","FLT_PREP","FLT_COHORT","FLT_SMR_INPUT","FLT_QC"):
            env[key]=str(base/"tmp")
        if not args.plan_only:
            if module == "check" or args.check_inputs:
                run_stage("check", env)
                return 0
            env["FLT_INSTALL_OFFLINE"] = str(os.environ["submit"] == "hpc").upper()
            prepare_installation(env)
    elif not args.plan_only:
        from check_ready import check
        check(jobs, env)
        if not paper:
            invoke("publication_python.py", env, "--check", "--analysis-only")
        if args.entry == "flt.sh":
            invoke("install.R", env, "--check")
            if args.check_inputs:
                return 0
    if args.entry != "install.sh":
        if not paper and not args.plan_only:
            ensure_idle(root)
        from run_paths import bind_run
        bind_run(root, env, args.entry == "flt.sh", args.entry == "flt.paper.sh", args.plan_only, registry)
    if paper and not args.plan_only and not queue_checks:
        check_paper_runtime(jobs, env)
        if args.check_inputs:
            return 0
    if queue_checks and not args.plan_only and env.get("FLT_AFTER_ANALYSIS"):
        jid = env["FLT_AFTER_ANALYSIS"]
        status = lsf_state(jid)
        if (Path(env["FLT_OUT"]) / "complete.json").is_file():
            env.pop("FLT_AFTER_ANALYSIS")
        elif status in {"MISSING", "EXIT", "DONE"}:
            raise RuntimeError(f"Analysis {env['FLT_OUT']} is incomplete (LSF {jid}: {status}). "
                               f"Inspect upstream failures and run ./flt.sh resume --panel {args.panel} before paper submission.")
    if args.plan_only:
        path=base/"jobs"/(module+"-preview")/"plan.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        atomic_json(path,{"env":env,"jobs":scheduled_jobs,"qc":str(base/"qc"),"queue":args.queue})
    else:
        path, tasks, logs = write_plan(base, env, scheduled_jobs, module, args.queue)
    if args.entry=="flt.sh" and module!="run" and not args.plan_only: print("[MODULE OUTPUT]",env["FLT_OUT"],flush=True)
    if args.plan_only:
        print(path)
        return 0
    return dispatch(path, tasks, logs)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (RuntimeError, ValueError, OSError, subprocess.SubprocessError) as error:
        sys.exit(f"FLT: {error}")
