#!/usr/bin/env python3
"""Plan LE8 jobs without loading participant data or scientific runtimes.

C1 and the native follow-up analyses use CPU jobs.
"""
from __future__ import annotations
import argparse
import copy
import json
import math
import os
from pathlib import Path
import re
import sys
import subprocess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "f"))
sys.path.append(str(ROOT.parent / "0f"))
from workflow_paths import configured_path
from workflow_jobs import Job, resolve_mode
from workflow_entry import Workflow
from workflow_layout import new_run_dir
from dx_layout import scheduler_name
from outputs import default_cohort_path
from dx_layout import DATES, READ_DATES, PRIMARY_DX, MODULES as SCIENCE_DIRS, create_view, scope_for_read

DEFAULT = "c1_correlate,c2_cause,c3_coloc,c4_connect,c5_cellulation"
MODULES = {"c1_correlate", "c2_cause", "c3_coloc", "c4_connect",
           "c5_cellulation", "pgs_focus", "paper_summary", "paper", "share", "shiny", "install"}
METHODS = ("clinical", "glmnet", "lightgbm")
REMOVED = {"--abm-deep-run","--gpu-queue","--gpu-cores","--memory-limit-gb", "--memory-swap-gb", "--gpu-memory-limit-gb", "--hours", "--walltime", "--memory-gb", "--schedule", "--allocation", "--device", "--abm-run", "--abm-count-run",
           "--gpu-abm-deep", "--gpu-coloc", "--run-gpu-coloc", "--coloc-validation",
           "--history-config", "--eigh-backend", "--skip-abm", "--run-abm", "--resume-plan", "--dry-run", "--preflight",
           "--dir-analysis-root", "--dir-ygb-phe", "--trait", "-Y", "-b", "--min_cases_with_biom",
           "--abm-gpu-config", "--abm-host-args",
           "--gpu-jobs", "--group-column", "--Y-date", "--vars.adj",
           "--gpu-coloc-bin",
           "--replace-association", "--replace-models", "--replace-evaluation", "--replace-reliability"}


def workflow_cores():
    """Use the shared shell resource table, including direct Python invocations."""
    value = os.environ.get("WORKFLOW_CORES")
    if value is None:
        value = subprocess.check_output(
            ["bash", "-c", 'source "$1" || exit; printf "%s" "$WORKFLOW_CORES"',
             "workflow-cores", str(ROOT.parent / "0f/0os.sh")], text=True)
    return int(value)


def parser():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--Y", default=os.getenv("Y", "cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi"))
    p.add_argument("--dx-date", help="ICD-10 with REF-only records masked")
    p.add_argument("--biom", default=os.getenv("BIOM", "prot,met"))
    p.add_argument("--analysis-root", type=Path,
                   default=Path(os.getenv("LE8_ANALYSIS_ROOT", configured_path("ANALYSIS_ROOT", "le8"))))
    p.add_argument("--cores", type=int, default=workflow_cores())
    p.add_argument("--queue", default=os.getenv("LE8_QUEUE", "33"))
    p.add_argument("--methods", help="Comma-separated clinical,glmnet,lightgbm")
    p.add_argument("--config", type=Path, default=ROOT / "config/c1_methods.json")
    p.add_argument("--replace", choices=("TRUE", "FALSE"), default="TRUE")
    p.add_argument("--python", default=os.getenv("LE8_REPORT_PYTHON", os.getenv("PYTHON_BIN", "python3")))
    p.add_argument("--r-bin", default=os.getenv("R_BIN", "Rscript"))
    p.add_argument("--plan-dir", type=Path)
    p.add_argument("--plan-only", action="store_true")
    for flag in ("fit-joint", "fit-genetic", "fit-reference", "details", "index-only"):
        p.add_argument("--" + flag, action="store_true")
    return p


def parse_cli(argv=None):
    tokens = list(sys.argv[1:] if argv is None else argv)
    modules = tokens.pop(0) if tokens and not tokens[0].startswith("-") else DEFAULT
    removed = {t.split("=", 1)[0] for t in tokens} & REMOVED
    if removed & {"--memory-limit-gb","--memory-swap-gb","--gpu-memory-limit-gb","--hours","--walltime","--memory-gb"}:
        raise ValueError("LE8 submits CPU/GPU slot requests without RAM or runtime limits. Remove the limit options.")
    if removed:
        raise ValueError("Removed option(s): " + ", ".join(sorted(removed)) +
                         ". Select methods with --methods.")
    a, extra = parser().parse_known_args(tokens)
    # Freeze the shared HPC launcher, never a raw R binary that skips its libraries.
    if resolve_mode() == "hpc":
        shared_r = ROOT.parent / "0f/0os.r.sh"
        a.r_bin = str(shared_r if os.access(shared_r, os.X_OK) else ROOT/"f/shared_r.sh")
    a.Y = ",".join(dict.fromkeys(a.Y.split(",")))
    a.auto_traits = not (os.getenv("Y") or any(t == "--Y" or t.startswith("--Y=") for t in tokens))
    a.modules = modules
    return a, extra


def selected_modules(a):
    result = list(dict.fromkeys(m.strip() for m in a.modules.split(",")))
    if not result or set(result) - MODULES:
        raise ValueError("Unknown modules: " + ", ".join(sorted(set(result) - MODULES)))
    return result


def selected_methods(a):
    raw = a.methods.split(",") if a.methods else json.loads(a.config.read_text()).get("methods", list(METHODS))
    result = list(dict.fromkeys(str(m).strip() for m in raw))
    if not result or set(result) - set(METHODS):
        raise ValueError("C1 methods must be selected from " + ",".join(METHODS))
    return result



def build_jobs(a, extra=()):
    modules = selected_modules(a)
    if modules == ["install"]:
        return scope_jobs(a, extra)
    pgs=argparse.ArgumentParser(add_help=False,allow_abbrev=False)
    pgs.add_argument("--pgs",choices=["TRUE","FALSE"],default="FALSE")
    if pgs.parse_known_args(extra)[0].pgs=="TRUE":
        raise ValueError("Run molecular PGS follow-up with the pgs_focus module")
    if a.dx_date not in (None, "icd"):
        raise ValueError("LE8 uses ICD-10 with REF-only records masked; --dx-date icd is the only supported choice")
    traits, layers = a.Y.split(","), list(dict.fromkeys(a.biom.split(",")))
    if not all(re.fullmatch(r"[A-Za-z0-9_]+", t) for t in traits) or set(layers)-{"prot","met"}:
        raise ValueError("Invalid trait or assay")
    root = a.analysis_root.resolve()
    if modules == ["paper_summary"]:
        if extra or a.methods: raise ValueError("Unexpected mechanism summary option")
        return [Job("paper."+t,[a.python,str(ROOT/"f/mechanism_summary.py"),str(root),t,",".join(layers)],
                    [],dict(queue=a.queue,cores=1,gpus=0),{},str(ROOT)) for t in traits]
    publication = set(modules) <= {"paper", "share", "shiny"}
    if not publication and set(modules) & {"paper", "share", "shiny", "paper_summary", "install"}:
        raise ValueError("Use separate scientific and publication commands")
    if any(v.split("=")[0] in {"--prepared-source","--diagnosis-col","--phe-file"} for v in extra):
        raise ValueError("LE8 endpoints and inputs must refer to the same phenotype roster")
    layout = "icd_ref_masked"
    sub = copy.copy(a)
    sub.analysis_root=create_view(root,layout,traits,layers,[m for m in SCIENCE_DIRS if m in modules],publication=publication)
    group=scope_jobs(sub,extra)
    opt=argparse.ArgumentParser(add_help=False,allow_abbrev=False)
    opt.add_argument("--ygb-phe",type=Path,default=os.getenv("YGB_PHE",configured_path("DIR_YGB")))
    opts,_=opt.parse_known_args(extra)
    jobs=[]
    tables={}
    if not publication:
        batch=new_run_dir(root/"qc/icd_batches").name
        for trait in traits:
            tables[trait]=root/trait/"tmp/icd_endpoints"/batch/"endpoint_LOCAL_ONLY.tsv.gz"
            argv=[a.python,str(ROOT/"f/icd_endpoint.py"),"--Y",trait,"--ygb-phe",str(opts.ygb_phe.resolve()),
                  "--output",str(tables[trait]),"--r-bin",a.r_bin]
            jobs.append(Job("endpoint."+trait,argv,[],dict(queue=a.queue,cores=1,gpus=0),dict(group[0].env),str(ROOT)))
    for job in group:
        trait=job.key.split(".")[0]
        job.env.update(LE8_DX="icd",LE8_DX_BASE=str(root),LE8_DX_REPLACE=a.replace)
        if publication:
            job.env["LE8_DX_PAPER"]="1"
        else:
            job.env["LE8_DX_TABLE"]=str(tables[trait])
            job.depends=["endpoint."+trait]
        job.key=layout+"."+job.key
        jobs.append(job)
    return jobs


def scope_jobs(a, extra=()):
    modules = selected_modules(a)
    traits, layers = list(dict.fromkeys(a.Y.split(","))), list(dict.fromkeys(a.biom.split(",")))
    if not traits or any(not re.fullmatch(r"[A-Za-z0-9_]+", t) for t in traits):
        raise ValueError("Invalid outcome list")
    if not layers or not set(layers) <= {"prot", "met"}:
        raise ValueError("Biomarker layers must be prot and/or met")
    if a.cores<1:
        raise ValueError("CPU slot counts must be positive")
    if a.methods and "c1_correlate" not in modules:
        raise ValueError("--methods requires c1_correlate")
    methods = selected_methods(a) if "c1_correlate" in modules else []
    root = a.analysis_root.resolve()
    env = {k:v for k,v in os.environ.items() if
           k.startswith(("LE8_", "C1_", "C2_", "C3_", "C4_", "C5_", "FINAL_", "MRLINK2_", "PGS_"))
           or k in {"DIR_WORK", "DIR_DATA", "DIR_SCRATCH", "DIR_SOFTWARE", "ANALYSIS_ROOT", "DATE_SCRATCH",
                    "YGB_PHE", "YGB_COMMON", "YGB_BGEN_DIR", "PHE_F", "CONDA_SH", "CONDA_EXE", "PATH", "LD_LIBRARY_PATH"}}
    env.update(MRLINK2_EIGH_BACKEND="cpu", LE8_GPU_JOBS="1", PYTHON_BIN=a.python,
               ABM_PYTHON=a.python, LE8_REPORT_PYTHON=a.python, R_BIN=a.r_bin,
               LE8_RUNTIME_READY="1", LE8_COHORT_CACHE_ROOT=str(root / "tmp/cohort_cache"),
               WORKFLOW_TMP_ROOT=str(root / "tmp/workflows"), SCRIPT_LOG_DIR=str(root / "logs/runs"),
               SCRIPT_FOREGROUND="1", SCRIPT_CONSOLE_ACTIVE="1", WORKFLOW_DEVICE="cpu")
    def resources():
        return dict(queue=a.queue, cores=a.cores, gpus=0)
    def stage_env():
        return dict(env, LE8_TOTAL_CORES=str(a.cores),WORKFLOW_DEVICE="cpu")
    if "install" in modules:
        if modules != ["install"]:
            raise ValueError("Run installation separately from analysis")
        return [Job("install", ["bash",str(ROOT/"install.sh"),"--python",a.python,"--r-bin",a.r_bin,*extra],
                    [],resources(),stage_env(),str(ROOT))]
    # Reserve a readable batch name while keeping scope handoffs isolated.
    batch=new_run_dir(root/'qc/batches').name
    scope_keys=[f"{t}.{b}" for t in traits for b in layers]
    jobs=[]
    for trait in traits:
        for layer in layers:
            scope=f"{trait}.{layer}"
            handoff=str(root/trait/layer/"logs/c1_stages"/batch)
            def step(module,key,tail=(),chosen=None,part=None,output=None,aggregate=False):
                r=resources(); e=stage_env()
                destination=output or root
                e.update(LE8_C1_BATCH_DIR=handoff, LE8_C1_MODEL_PARTS="primary",
                         LE8_ANALYSIS_ROOT=str(destination), LE8_PRIMARY_ANALYSIS_ROOT=str(root),
                         LE8_CACHE_ROOT=str(destination/trait/layer/"tmp/cache"),
                         SCRIPT_LOG_DIR=str(destination/trait/layer/"logs/runs"))
                if part: e["LE8_C1_MODEL_PART"]=part
                entry = "le8.paper.sh" if module in {"paper", "share", "shiny"} else "le8.sh"
                argv=["bash",str(ROOT/entry),module,"--analysis-root",str(destination),
                      "--Y",a.Y if aggregate else trait,"--biom",a.biom if aggregate else layer,"--cores",str(r["cores"]),
                      "--r-bin",a.r_bin,
                      "--replace",a.replace,"--config",str(a.config.resolve()),*map(str,extra),*tail]
                if module=="c1_correlate":
                    argv += ["--methods",",".join(methods if chosen is None else chosen),
                             "--device","cpu"]
                return dict(key=f"{scope}.{key}",argv=argv,env=e,aggregate=aggregate)
            def pack(phase,steps,deps=(),output=None):
                key=f"{scope}.{phase}"
                argv=[a.python,str(ROOT/"f/run_traits.py"),"--analysis-root",str(output or root),
                      "--scope",scope,"--phase",phase,"--batch-id",batch,"--scopes",",".join(scope_keys),
                      "--steps-json",json.dumps(steps,separators=(",",":"))]
                jobs.append(Job(key,argv,list(deps),resources(),stage_env(),str(ROOT),"le8."+key))
                return key
            prepare=[]; work=[]; finish=[]
            if methods:
                prepare.append(step("c1_correlate","c1.prepare",["--c1-stage","prepare"]))
                work.append(step("c1_correlate","c1.association",["--c1-stage","association"]))
                work.append(step("c1_correlate","c1.primary.models",["--c1-stage","models"],
                                 chosen=methods,part="primary"))
                finish.append(step("c1_correlate","c1.evaluation",["--c1-stage","evaluation"]))
            c1_work_count=len(work)
            c1_finish_count=len(finish)
            for module in ("c2_cause","c3_coloc","c4_connect","c5_cellulation","pgs_focus"):
                if module not in modules: continue
                stages=("c4_connect","c4_panel_validation","c4_explain") if module=="c4_connect" else (module,)
                for phase in stages:
                    item=step(module,phase)
                    if module=="c4_connect": item["env"]["LE8_C4_STAGE"]=phase
                    work.append(item)
            for module in ("paper","share","shiny"):
                if module in modules:
                    tail=["--"+f for f in ("fit-joint","fit-genetic","fit-reference","details","index-only")
                          if getattr(a,f.replace("-","_"))] if module=="paper" else []
                    if module=="shiny" and (resolve_mode()=="hpc" or a.dx_date or root.parent.name=="dx_views"): tail += ["--prepare-only"]
                    finish.append(step(module,module,tail,aggregate=True))
            pack("analysis",prepare+work[:c1_work_count]+finish[:c1_finish_count]+work[c1_work_count:]+finish[c1_finish_count:])
    return jobs


def build_workflow(argv=None, *, parsed=None):
    if parsed is None and __name__=="project_definition":
        # Shared 0f/submit.py enters here, including requests from install.sh.
        code=submit_entry(argv)
        if code: raise RuntimeError(f"LE8 workflow exited with status {code}")
        return None
    a,extra=parsed if parsed is not None else parse_cli(argv)
    jobs=build_jobs(a,extra);mode=resolve_mode()
    for job in jobs:
        job.key = scheduler_name(job.key)
        job.depends = [scheduler_name(x) for x in job.depends]
        job.env["LE8_COHORT_CACHE_ROOT"] = str(a.analysis_root.resolve()/"tmp/cohort_cache")
        job.job_name = "le8." + job.key.removesuffix(".analysis")
    paper_only = set(a.modules.split(",")) <= {"paper_summary", "paper", "share", "shiny"}
    return Workflow(jobs, a.plan_dir or a.analysis_root / ('paper/jobs' if paper_only else 'jobs'),
                    'le8', mode, plan_only=a.plan_only, parallel=int(os.getenv('jobs_N', '1')))


def submit_entry(argv=None):
    """Keep scheduler commands, stdout/stderr and status in their public buckets."""
    from le8_scheduler import write_plan, run_plan, print_result
    from dx_layout import bind
    args, extra = parse_cli(argv)
    workflow = build_workflow(parsed=(args,extra))
    if workflow is None:
        return
    path = write_plan(workflow.jobs, workflow.root, mode=workflow.mode, name=workflow.name,
                      analysis_root=args.analysis_root, modules=selected_modules(args),
                      announce=workflow.plan_only or workflow.mode!="hpc")
    if args.plan_dir is None:
        base = path.parents[2]
        for internal, bucket in (("logs","logs"), ("status","qc")):
            link = path.parent/internal
            target = base/bucket/"scheduler"/path.parent.name
            if target.exists():
                target = new_run_dir(target.parent)
            # write_plan exclusively reserved this run and just created its empty directories.
            link.rmdir()
            bind(link,target)
    result = run_plan(path, submit=workflow.mode, jobs=workflow.parallel, resume=workflow.resume,
                      dry_run=workflow.plan_only, wait=os.getenv("SUBMIT_WAIT","FALSE").upper()=="TRUE")
    print_result(result)
    return int(result.get("exit_code",0))


if __name__ == "__main__":
    raise SystemExit(submit_entry())
