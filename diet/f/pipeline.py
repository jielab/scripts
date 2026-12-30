#!/usr/bin/env python3
"""Cohort-oriented orchestration for outcome-free diet scores and paper analyses."""
from __future__ import annotations
import argparse
import csv
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))



# Public score names and the existing engines that can produce them.
YGB_COMPARATORS = (
    "medito", "medi24", "dash", "mind", "hpdi", "ahei", "phdi", "modern",
    "digm", "maha", "hlcd", "hlfd", "redii", "fds",
)
MAHA_VARIANTS = ("maha_bal", "maha_strict", "maha_nodairy", "maha_noprotein")
DOSE_SCORES = ("dose", "dose11", "dose9", "dose9half")
SCORE_ENGINES = {
    "ygb": {"maha": (*YGB_COMPARATORS, *MAHA_VARIANTS, "upf"),
            "dose": (*YGB_COMPARATORS, *DOSE_SCORES)},
    "nhanes": {"maha": ("maha", *MAHA_VARIANTS, "maha_processed", "maha_nomeat", "dash", "medi", "mind"),
               "dose": ("dose", "dose9half", "dash", "mind", "amed")},
    "chns": {"maha": ("chdi", "maha", *MAHA_VARIANTS, "maha_density", "maha_residual",
                       "dash", "dash_fung", "dash_density", "mind", "medi")},
    "charls": {"charls": ("dose9half", "maha", "dash", "medi")},
}
SCORES = tuple(dict.fromkeys(s for engines in SCORE_ENGINES.values() for scores in engines.values() for s in scores))


def score_names(value):
    if value is None or value == "all":
        return list(SCORES)
    names = [s.strip() for s in value.split(",")]
    unknown = set(names) - set(SCORES)
    if unknown:
        raise ValueError("Unknown --score name(s): " + ", ".join(sorted(unknown)) +
                         "; choose all or " + ",".join(SCORES))
    return list(dict.fromkeys(names))


def code_path(file):
    return ROOT / file if Path(file).parts[0] in {"dose", "maha"} else ROOT / "f" / file

COHORTS=("ygb","nhanes","chns","charls")
CAPABILITIES={"ygb":["maha","dose"],"nhanes":["maha","dose"],"chns":["maha"],"charls":["charls"]}

def default_jobs():
    helpers = Path(os.getenv("DIET_HELPERS", str(ROOT.parent / "0f")))
    value = os.getenv("WORKFLOW_CORES")
    if value is None:
        # Direct Python entry points use the same shell-owned default as diet.sh.
        value = subprocess.check_output(
            ["bash", "-c", 'source "$1" || exit; printf "%s" "$WORKFLOW_CORES"',
             "diet-cores", str(helpers / "0os.sh")], text=True).strip()
    if not value.isdigit() or not 1 <= int(value) <= 10000:
        raise ValueError("WORKFLOW_CORES must be an integer in 1..10000")
    target = int(value)
    allocated = os.getenv("LSB_DJOB_NUMPROC")
    return min(target, int(allocated)) if allocated else target


def parser():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples (run from scripts/diet):
  ./diet.sh run --cohort ygb --study dose --core --dry-run
  ./diet.paper.sh run --study dose
""")
    p.add_argument("--entry",choices=["disco","diet"],default="diet",help=argparse.SUPPRESS)
    p.add_argument("action",nargs="?",default="help")
    p.add_argument("cohort_arg",nargs="?",choices=COHORTS+("all",),help="Optional cohort after an analysis module")
    p.add_argument("--cohort",choices=COHORTS+("all",),default="all")
    p.add_argument("--study",choices=["all","maha","dose"],default="all")
    p.add_argument("--score",help="Scoring entry only: all or comma-separated diet.XXX.sum names (XXX)")
    p.add_argument("--config",type=Path,default=ROOT/"config/diet.json")
    p.add_argument("--dir-output",type=Path)
    p.add_argument("--dir-files",type=Path)
    p.add_argument("--foods",type=Path)
    p.add_argument("--dir-ygb",type=Path)
    p.add_argument("--dir-nhanes",type=Path)
    p.add_argument("--dir-nhanes-dose",type=Path,help="DOSE NHANES root containing cdc/ and FPED/MPED inputs")
    p.add_argument("--dir-chns",type=Path)
    p.add_argument("--dir-charls",type=Path)
    p.add_argument("--charls-input",type=Path)
    p.add_argument("--charls-phe",type=Path)
    p.add_argument("--charls-config",type=Path)
    p.add_argument("--rscript","--r-bin",default=os.getenv("DIET_RSCRIPT",str(Path(__file__).resolve().parents[2] / "0f/0os.sh")))
    p.add_argument("--python","--python-bin",default=os.getenv("DIET_PYTHON",sys.executable))
    cpu = p.add_mutually_exclusive_group()
    cpu.add_argument("--cores", dest="jobs", type=int,
                     help="CPU budget from 0f/0os.sh / WORKFLOW_CORES")
    cpu.add_argument("--jobs", dest="jobs", type=int, help="Compatibility alias for --cores")
    p.set_defaults(jobs=default_jobs())
    p.add_argument("--replace",choices=["TRUE"],default="TRUE")
    p.add_argument("--steps",help="Comma-separated original DOSE steps, in registered execution order")
    p.add_argument("--list-steps",action="store_true")
    p.add_argument("--dry-run",action="store_true")
    p.add_argument("--core",action="store_true",help="Omit DOSE derivation and molecular follow-up from run")
    p.add_argument("--extension",action="append",default=[],help="Run a named configured extension after Bayes")
    return p

def validate_args(p, a):
    if not 1 <= a.jobs <= 10000: p.error("--cores must be an integer in 1..10000")
    if os.getenv("LSB_DJOB_NUMPROC") and a.jobs > int(os.environ["LSB_DJOB_NUMPROC"]):
        p.error("--cores exceeds the allocated LSF CPU slots")
    if a.entry == "disco" and a.action != "help":
        modules = a.action.split(",")
        if a.action != "all" and any(c not in COHORTS for c in modules):
            p.error("1.disco.sh modules: all or comma-separated ygb,nhanes,chns,charls")
        if a.cohort_arg:
            p.error("Use a single comma-separated cohort list for 1.disco.sh")
        if a.score is not None and a.study != "all":
            p.error("Use --score for scoring; do not combine it with a restricted --study")
    elif a.action == "mechanism" and a.steps and {"pathway_plot", "summary"}.intersection(a.steps.split(",")):
        p.error("Final DOSE Fig5 panels are built by ./diet.paper.sh paper --study dose")
    elif a.score is not None:
        p.error("--score belongs to 1.disco.sh; diet.sh analyses use --study")
    try:
        score_names(a.score)
    except ValueError as exc:
        p.error(str(exc))

def csv_steps():
    with (ROOT/"config/dose_steps.tsv").open() as handle:
        return list(csv.DictReader(handle,delimiter="\t"))

def path_setting(cli,env_key,config,default):
    value=cli or os.getenv(env_key) or config or default
    return str(Path(os.path.expandvars(str(value))).expanduser().resolve())

class Workflow:
    def __init__(self,args):
        self.a=args
        self.scores=score_names(args.score)
        self.cfg=json.loads(args.config.read_text())
        # scripts/0f records the DIET_ prefix when it freezes a job plan. Retain
        # the native engines' scientific overrides in that recorded namespace.
        frozen=json.loads(os.getenv("DIET_ENGINE_ENV","{}"))
        if not isinstance(frozen,dict) or any(not isinstance(k,str) or not isinstance(v,str) or
              not k.startswith(("DOSE_","MAHA_","CHNS_","NHANES_")) for k,v in frozen.items()):
            raise ValueError("Invalid DIET_ENGINE_ENV snapshot")
        os.environ.update(frozen)
        self.env=os.environ.copy()
        defaults=self.cfg.get("paths",{})
        # Python direct calls use the same single OS table as shell/R entries.
        helpers=Path(os.getenv("DIET_HELPERS",str(ROOT.parent/"0f")))
        if str(helpers) not in sys.path: sys.path.append(str(helpers))
        from workflow_paths import resolved_table, expand_path_roots
        table=resolved_table()
        defaults=expand_path_roots(defaults)
        dat=table["DIR_DAT"]
        files=path_setting(args.dir_files,"DIET_FILES",defaults.get("files"),os.getenv("DOSE_FILES_DIR",str(Path(table["DIR_FILES"])/"diet")))
        out=path_setting(args.dir_output,"DIET_OUTDIR",defaults.get("output"),str(Path(table["ANALYSIS_ROOT"])/"diet"))
        self.out=Path(out)
        self.disco_dir=self.out/"1.disco"
        self.log_root=(self.disco_dir if args.entry=="disco" else
                       self.out/"paper" if args.action in ("paper","web","paper,web") else self.out)
        dose_root=self.disco_dir/".cache/dose" if args.entry=="disco" else self.out/"main/dose"
        self.env.update(DIET_ROOT=str(ROOT),DIET_OUTDIR=out,DIET_OUT=out,DIET_FILES=files,
            DIET_FOODS=path_setting(args.foods,"DIET_FOODS",defaults.get("foods"),str(Path(files)/"foods.xlsx")),
            DIET_CACHE=str(self.disco_dir/".cache"),DIET_SCORES=str(self.disco_dir),
            DIET_HELPERS=os.getenv("DIET_HELPERS",str(ROOT.parent/"0f")),
            DIET_YGB=path_setting(args.dir_ygb,"DIET_YGB",defaults.get("ygb"),table["DIR_YGB"]),
            DIET_NHANES=path_setting(args.dir_nhanes,"DIET_NHANES",defaults.get("nhanes"),str(Path(dat)/"nhanes")),
            DIET_CHNS=path_setting(args.dir_chns,"DIET_CHNS",defaults.get("chns"),str(Path(dat)/"chns")),
            DIET_CHARLS=path_setting(args.dir_charls,"DIET_CHARLS",defaults.get("charls"),str(Path(dat)/"phe/charls")),
            WORKFLOW_CORES=str(args.jobs),DIET_THREADS=str(args.jobs),DIET_REPLACE=args.replace,
            DIET_PYTHON=args.python,DOSE_PYTHON=args.python,RETICULATE_PYTHON=args.python,PYTHONDONTWRITEBYTECODE="1",
            OMP_NUM_THREADS=str(args.jobs),OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",BLIS_NUM_THREADS="1",
            NUMEXPR_NUM_THREADS=str(args.jobs),VECLIB_MAXIMUM_THREADS="1",
            OMP_MAX_ACTIVE_LEVELS="1",DOSE_ASSOC_WORKERS=str(min(args.jobs, int(os.getenv("DOSE_ASSOC_WORKERS", str(args.jobs))))))
        for arg,key in [(args.charls_input,"DIET_CHARLS_INPUT"),(args.charls_phe,"DIET_CHARLS_PHE"),(args.charls_config,"DIET_CHARLS_CONFIG")]:
            if arg: self.env[key]=str(arg.resolve())
        # Preserve explicit original engine settings; central paths are canonical.
        self.env.update(DOSE_OUTDIR=str(dose_root),DOSE_PROJECT=str(dose_root),
            DOSE_SCRIPT_DIR=str(ROOT/"dose"),DOSE_YGB=self.env["DIET_YGB"],
            DOSE_RDATA_DIR=str(self.disco_dir/".cache/ygb/dose/Rdata"),
            DOSE_FILES_DIR=files,DOSE_HELPER_DIR=self.env["DIET_HELPERS"],
            NHANES_DATA=path_setting(args.dir_nhanes_dose,"NHANES_DATA",defaults.get("nhanes_dose"),
                str(args.dir_nhanes) if args.dir_nhanes else files),DOSE_THREADS=str(args.jobs),DOSE_REPLACE=args.replace,
            MAHA_HELPER_DIR=self.env["DIET_HELPERS"],MAHA_OUTDIR=str(self.out/"main/maha"),MAHA_JOBS=str(args.jobs),
            CHNS_PROJECT_DIR=self.env["DIET_CHNS"],
            DIET_YGB_RDATA=str(self.disco_dir/".cache/ygb/maha/Rdata"))
        # DOSE engine accepts a workbook filename via its directory helper. The
        # authoritative name is foods.xlsx; avoid copying it to a second cache.
        foods=Path(self.env["DIET_FOODS"])
        if foods.name!="foods.xlsx": raise ValueError("--foods must point to the unified file named foods.xlsx")
        self.env["DOSE_FILES_DIR"]=str(foods.parent)
        self.env["DOSE_MRI_ATLAS_DIR"]=os.environ.get("DOSE_MRI_ATLAS_DIR") or str(Path(files)/"mri_atlases")
        self.env["DOSE_MRI_DICTIONARY"]=os.getenv("DOSE_MRI_DICTIONARY",str(Path(files)/"MRI_analysis_dictionary.csv"))
        self.status=[]

    def preflight(self, cohorts):
        a = self.a
        if a.dry_run:
            return
        from offline import check_inputs_for_entry
        profiles = {cohort: self.profiles(cohort) for cohort in cohorts}
        check_inputs_for_entry(a.entry, a.action, self.env, self.out, profiles,
                               a.cohort_arg or a.cohort)
        if a.entry == "disco":
            return
        offline_steps = set()
        if a.action == "mechanism":
            offline_steps = set(a.steps.split(",")) if a.steps else {
                row["step"] for row in csv_steps() if row["module"] == "mechanism" and row["mode"] == "default"}
        elif a.action == "run" and not a.core and "ygb" in cohorts and a.study in {"all", "dose"}:
            offline_steps = {row["step"] for row in csv_steps()
                             if row["module"] == "mechanism" and row["mode"] == "default"}
        if "mri_prepare" in offline_steps:
            from dose.mri_inputs import check_inputs
            check_inputs(self.env["DOSE_YGB"], self.env["DOSE_MRI_DICTIONARY"],
                         self.env.get("DOSE_MRI_RAW"))
        from offline import check_resources
        check_resources(self.env, offline_steps)

    def score_skip(self, cohort, scores, reason):
        lines=[f"SKIP {cohort}: {score}: {reason}" for score in scores]
        for line in lines: print(line, flush=True)
        if not self.a.dry_run:
            log=self.log_root/"logs"/f"disco.{cohort}.skip.log"
            log.parent.mkdir(parents=True, exist_ok=True)
            with log.open("a", encoding="utf-8") as handle:
                handle.write(datetime.now(timezone.utc).isoformat(timespec="seconds")+"\n"+"\n".join(lines)+"\n")

    def run(self,label,command,extra=None):
        env={**self.env,**(extra or {})}
        print(f"[{label}] {shlex.join([str(v) for v in command])}",flush=True)
        if self.a.dry_run: return
        if env.get("DOSE_ACTION") in ("cohort_nhanes","cohort_ygb"):
            # Analysis updates these files in place. Keep scoring inputs intact.
            subdir=".cache/nhanes" if env["DOSE_ACTION"]=="cohort_nhanes" else ".checkpoints/foodwas/preprocess"
            source=self.disco_dir/".cache/dose"/subdir
            if source.is_dir():
                shutil.copytree(source,Path(env["DOSE_OUTDIR"])/subdir,dirs_exist_ok=True)
        first=command[0]
        if not (Path(first).is_file() or shutil.which(first)): raise RuntimeError(f"Interpreter not found: {first}. See install.sh or --rscript/--python.")
        logdir=self.log_root/"logs";logdir.mkdir(parents=True,exist_ok=True)
        start=datetime.now(timezone.utc).isoformat(timespec="seconds")
        log=logdir/(label.replace("/",".")+".log")
        with log.open("w",encoding="utf-8") as handle:
            handle.write(f"{start}\n{shlex.join([str(v) for v in command])}\n");handle.flush()
            with subprocess.Popen(command,env=env,cwd=self.out,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1) as proc:
                for line in proc.stdout:
                    print(line,end="",flush=True);handle.write(line)
                code=proc.wait()
        self.status.append(dict(stage=label,started=start,finished=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                status="complete" if code==0 else "failed",exit_code=code,log=str(log.relative_to(self.log_root))))
        self.save_status()
        if code: raise RuntimeError(f"{label} failed (exit {code}); see {log}")

    def save_status(self):
        from results import rows,write_rows
        path=self.log_root/"logs/stages.tsv"
        now={x["stage"] for x in self.status}
        old=[x for x in rows(path) if x.get("stage") not in now]
        write_rows(path,old+self.status)

    def r(self,label,file,*args,extra=None):
        # R model-level workers share the CPU budget; each child stays single-threaded.
        self.run(label,[self.a.rscript,str(code_path(file)),*args],
                 {**(extra or {}), "OMP_NUM_THREADS":"1", "R_DATATABLE_NUM_THREADS":"1",
                  "NUMEXPR_NUM_THREADS":"1"})

    def py(self,label,file,*args,extra=None):
        self.run(label,[self.a.python,str(code_path(file)),*map(str,args)],extra)

    def part_env(self,cohort,study):
        return dict(DIET_COHORT=cohort,DIET_DISCO_FILE=str(self.disco_dir/f"{cohort}.disco.rds"),
            DIET_DISCO_PART=str(self.disco_dir/".cache/disco"/f"{cohort}.{study}.rds"))

    def selected(self):
        if self.a.entry == "disco":
            # Explicitly listing every cohort has exactly the same behavior as all.
            candidates=list(COHORTS) if self.a.action=="all" else list(dict.fromkeys(self.a.action.split(",")))
            selected=[]
            for c in candidates:
                if c=="charls" and not Path(self.env.get("DIET_CHARLS_INPUT",str(Path(self.env["DIET_CHARLS"])/"food_components.tsv"))).is_file():
                    self.score_skip(c,self.scores,"measured-component input is not configured")
                    continue
                if not self.profiles(c):
                    self.score_skip(c,self.scores,"no supported scoring engine for this selection")
                    continue
                selected.append(c)
            return selected
        cohort=self.a.cohort_arg or self.a.cohort
        if self.a.action in COHORTS: cohort=self.a.action
        candidates=list(COHORTS) if cohort=="all" else [cohort]
        if cohort=="all" and self.a.action in ("run","paper","web","paper,web"):
            return [c for c in ("ygb","nhanes","chns") if self.profiles(c)]
        if cohort=="all":
            charls=Path(self.env.get("DIET_CHARLS_INPUT",str(Path(self.env["DIET_CHARLS"])/"food_components.tsv")))
            if not charls.exists():
                candidates.remove("charls")
                print(f"CHARLS skipped: measured-component input is missing: {charls}. Raw survey files are not converted automatically; supply --charls-input with the column mapping in --charls-config. Other selected cohorts will continue.",flush=True)
            candidates=[c for c in candidates if self.profiles(c)]
        elif not self.profiles(cohort):
            raise ValueError(f"{cohort} has no {self.a.study} profile. See cohort coverage in README.md.")
        return candidates

    def profiles(self,cohort):
        if self.a.entry == "disco":
            return [engine for engine,names in SCORE_ENGINES[cohort].items()
                    if self.a.study in ("all",engine) and set(names).intersection(self.scores)]
        if cohort=="charls":
            if self.a.study!="all": return []
            return ["charls"]
        return [s for s in CAPABILITIES[cohort] if self.a.study in ("all",s)]

    def disco(self,cohort):
        if not self.profiles(cohort): raise ValueError(f"No selected scoring profile for {cohort}")
        for study in self.profiles(cohort):
            extra=self.part_env(cohort,study)
            if study=="maha":
                if cohort=="ygb": self.r("disco/ygb.maha","ygb_maha_score.R",extra=extra)
                else: self.r(f"disco/{cohort}.maha","maha/run.R",cohort,"disco",extra=extra)
            elif study=="dose": self.r(f"disco/{cohort}.dose","dose/adapter.R",extra={**extra,"DOSE_ACTION":f"disco_{cohort}"})
            else: self.r("disco/charls","charls.R","disco",extra=extra)
        self.r(f"disco/{cohort}.publish","common.R","disco",cohort,
               extra=dict(DIET_SCORE_SELECTION=",".join(self.scores),
                          DIET_SCORE_PROFILES=",".join(self.profiles(cohort))))
        # MAHA owns the canonical YGB diet tables; DOSE stays in its own cache.
        if cohort == "ygb" and "maha" in self.profiles(cohort):
            self.run("disco/ygb.rdata", [self.a.python, ROOT/"f/publish_ygb_rdata.py",
                "--source", self.env["DIET_YGB_RDATA"],
                "--destination", Path(self.env["DIET_YGB"])/"Rdata"])

    def phe(self,cohort):
        if not self.profiles(cohort): raise ValueError(f"No selected phenotype profile for {cohort}")
        for study in self.profiles(cohort):
            extra=self.part_env(cohort,study)
            if study=="maha": self.r(f"phe/{cohort}.maha","maha/run.R",cohort,"phe",extra=extra)
            elif study=="dose": self.r(f"phe/{cohort}.dose","dose/adapter.R",extra={**extra,"DOSE_ACTION":f"cohort_{cohort}"})
            else: self.r("phe/charls","charls.R","phe",extra=extra)
        self.r(f"phe/{cohort}.publish","common.R","phe",cohort)

    def assoc(self,cohort):
        for study in self.profiles(cohort):
            extra=self.part_env(cohort,study)
            if study=="maha": self.r(f"assoc/{cohort}.maha","maha/run.R",cohort,"assoc",extra=extra)
            elif study=="dose":
                if self.a.steps:
                    if cohort!="ygb": raise ValueError("--steps for assoc is currently YGB DOSE only")
                    allowed={r["step"] for r in csv_steps() if r["module"]=="score" and r["step"]!="build"}
                    selected=self.a.steps.split(",")
                    if not set(selected)<=allowed: raise ValueError("Unknown DOSE association step")
                    extra["DOSE_ASSOC_STEPS"]=self.a.steps
                self.r(f"assoc/{cohort}.dose","dose/adapter.R",extra={**extra,"DOSE_ACTION":f"assoc_{cohort}"})
            else: self.r("assoc/charls","charls.R","assoc",extra=extra)
        if cohort == "nhanes" and "dose" in self.profiles(cohort):
            self.r("assoc/nhanes-baseline","nhanes_baseline.R",str(self.out))
        self.py("assoc/collect","results.py","collect","--output",self.out)

    def bayes(self,cohorts,studies=None):
        for cohort in cohorts:
            if "maha" in self.profiles(cohort):
                self.r(f"bayes/{cohort}.maha","maha/run.R",cohort,"bayes",extra=self.part_env(cohort,"maha"))
        studies=studies or (["maha","dose","charls"] if self.a.study=="all" else [self.a.study])
        settings=self.cfg.get("bayes",{})
        self.py("bayes/collect","results.py","bayes","--output",self.out,"--cohorts",",".join(cohorts),
            "--studies",",".join(studies),"--priors",",".join(map(str,settings.get("prior_95_ratios",[1.05,1.1,1.2]))),
            "--margins",",".join(map(str,settings.get("equivalence_ratios",[1.05,1.075,1.1]))))

    def dose_steps(self,module,selection=None):
        table=[r for r in csv_steps() if r["module"]==module]
        if selection:
            asked=selection.split(","); known={r["step"] for r in table}
            unknown=set(asked)-known
            if unknown: raise ValueError(f"Unknown {module} steps: {', '.join(sorted(unknown))}")
            table=[r for r in table if r["step"] in asked]
        else: table=[r for r in table if r["mode"]=="default"]
        if module == "ml" and not self.a.dry_run:
            from dose.ml_inputs import selected_features
            dose_root = self.out / "main/dose"
            if not selected_features(dose_root):
                # Keep prior models for reference, but prevent stale figures from
                # appearing in a new report whose feature screen selected nothing.
                ml_dir = dose_root / "ygb/03ml"
                old = [p for p in ml_dir.iterdir()
                       if p.name not in {"ML_input.csv", "Region_code_fold_summary.csv"}]
                if old:
                    archive = self.out / "main/.cache/ygb/dose/skipped_ml" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
                    archive.mkdir(parents=True)
                    for path in old: shutil.move(str(path), str(archive / path.name))
                now = datetime.now(timezone.utc).isoformat(timespec="seconds")
                reason = "No food groups pass the prespecified M2 P<0.05 screen"
                for row in table:
                    stage = f"dose/ml.{row['step']}"
                    log = self.out / "logs" / f"dose.ml.{row['step']}.log"
                    log.parent.mkdir(parents=True, exist_ok=True)
                    log.write_text(f"{now}\nSKIPPED: {reason}\n")
                    self.status.append(dict(stage=stage, started=now, finished=now,
                        status="skipped", exit_code=0, log=str(log.relative_to(self.log_root))))
                    print(f"[{stage}] SKIPPED: {reason}", flush=True)
                self.save_status()
                return
        for row in table:
            if not self.a.dry_run and module == "mechanism":
                from offline import check_resources
                check_resources(self.env, {row["step"]})
            extra=dict(DOSE_MODULE=module,DOSE_STEP=row["step"],DOSE_ACTION="step")
            selected_mri=self.out/"main/dose/ygb/05mechanism/04mri/inputs/mri_selected.tsv"
            if row["step"]!="mri_prepare": extra["DOSE_MRI_RAW"]=self.env.get("DOSE_MRI_RAW",str(selected_mri))
            if row["interpreter"]=="python": self.py(f"dose/{module}.{row['step']}",f"dose/{row['file']}",extra=extra)
            else: self.r(f"dose/{module}.{row['step']}","dose/adapter.R",extra=extra)

    def paper(self):
        studies=["maha","dose"] if self.a.study=="all" else [self.a.study]
        scope=self.a.cohort_arg or self.a.cohort
        problems = []
        for study in studies:
            if scope != "all" and study not in CAPABILITIES.get(scope, []):
                continue
            try:
                if study=="dose" and scope=="all":
                    self.dose_steps("mechanism","pathway_plot,summary")
                self.py("paper/" + study, "publication.py", "--output", self.out, "--study", study,
                        "--scope", scope, "--rscript", self.a.rscript)
            except RuntimeError as error:
                problems.append(str(error))
        if problems:
            raise RuntimeError("\n".join(problems))

    def web(self):
        self.py("web/render","web.py","--output",self.out)

    def extensions(self):
        configured=self.cfg.get("extensions",{})
        for name in self.a.extension:
            if name not in configured: raise ValueError(f"Unknown extension {name}; register its command in config/diet.json")
            spec=configured[name]
            command=[str(v).replace("{diet_root}",str(ROOT)).replace("{output}",str(self.out)) for v in spec["command"]]
            self.run("extension/"+name,command)

def main(argv=None):
    p=parser();a=p.parse_args(argv)
    validate_args(p,a)
    if a.action=="help":p.print_help();return 0
    allowed=set(COHORTS)|{"run","paper,web","assoc","bayes","foodwas","ml","mechanism","signature","paper","web","extensions","status"}
    if a.entry!="disco" and a.action not in allowed:p.error(f"Unknown module: {a.action}")
    if a.jobs<1:p.error("--jobs must be positive")
    if a.action in {"foodwas","ml","mechanism","signature"}:
        if a.study not in {"all","dose"} or (a.cohort_arg or a.cohort) not in {"all","ygb"}:
            p.error(f"{a.action} is a YGB DOSE module; use --study dose --cohort ygb")
    if a.list_steps:
        for row in csv_steps():
            if row["mode"] != "final" and a.action in (row["module"],"all","run"):
                print("\t".join(row.values()))
        return 0
    w=Workflow(a);cohorts=w.selected()
    if not cohorts:
        if a.entry=="disco": return 0
        raise ValueError("No cohorts selected")
    if a.action=="status":
        from results import rows
        for root in (w.disco_dir,w.out,w.out/"paper"):
            for record in rows(root/"logs/stages.tsv"): print("\t".join(str(record.get(k,"")) for k in ("stage","status","finished","log")))
        return 0
    w.preflight(cohorts)
    if a.entry=="disco":
        for cohort in cohorts:w.disco(cohort)
    elif a.action in COHORTS:
        for cohort in cohorts:w.phe(cohort)
    elif a.action=="assoc":
        for cohort in cohorts:w.assoc(cohort)
    elif a.action=="bayes":w.bayes(cohorts);w.extensions()
    elif a.action in {"foodwas","ml","mechanism","signature"}:w.dose_steps(a.action,a.steps)
    elif a.action=="paper,web":w.paper();w.web()
    elif a.action=="paper":w.paper()
    elif a.action=="web":w.web()
    elif a.action=="extensions":w.extensions()
    else:
        for cohort in cohorts:w.phe(cohort)
        include_dose="ygb" in cohorts and a.study in {"all","dose"}
        # Finish each manuscript's independent prerequisites before MRI visualization.
        for cohort in cohorts:
            if "maha" in w.profiles(cohort):
                w.r(f"assoc/{cohort}.maha", "maha/run.R", cohort, "assoc", extra=w.part_env(cohort,"maha"))
        if a.study in {"maha","all"}: w.bayes(cohorts,["maha"])
        if include_dose and not a.core:
            w.dose_steps("foodwas"); w.dose_steps("ml")
        for cohort in cohorts:
            if "dose" in w.profiles(cohort):
                w.r(f"assoc/{cohort}.dose","dose/adapter.R",extra={**w.part_env(cohort,"dose"),"DOSE_ACTION":f"assoc_{cohort}"})
                if cohort == "nhanes": w.r("assoc/nhanes-baseline","nhanes_baseline.R",str(w.out))
            if cohort == "charls": w.r("assoc/charls","charls.R","assoc",extra=w.part_env(cohort,"charls"))
        w.py("assoc/collect","results.py","collect","--output",w.out)
        if include_dose and "nhanes" in cohorts: w.dose_steps("score","stroke_comparison")
        if a.study in {"all","dose"}:
            settings=w.cfg.get("bayes",{})
            w.py("bayes/dose","results.py","bayes","--output",w.out,"--cohorts",",".join(cohorts),
                 "--studies","dose,charls" if a.study=="all" else "dose","--priors",",".join(map(str,settings["prior_95_ratios"])),
                 "--margins",",".join(map(str,settings["equivalence_ratios"])))
        if include_dose and not a.core:
            # Independent branches continue after a scientific input failure. A composite
            # is never made with a mixture of stale and freshly computed prerequisites.
            branches = [
                ("protein", "mechanism", "protein"),
                ("metabolites", "mechanism", "metabolite,metabolite_plot"),
                ("inflammation", "mechanism", "inflammation,inflammation_plot"),
                ("sem", "mechanism", "sem,sem_plot,sem_sensitivity"),
                ("signatures", "signature", None),
                ("gene_sets", "mechanism", "pathways"),
                ("network", "mechanism", "network"),
                ("imaging", "mechanism", "mri_prepare,mri,mri_refit,mri_plot,mri_check"),
            ]
            failures = {}
            dependencies = {"sem":{"metabolites","inflammation"},"signatures":{"protein","metabolites"},
                            "gene_sets":{"protein"},"network":{"gene_sets"}}
            for name,module,selection in branches:
                blocked = dependencies.get(name,set()).intersection(failures)
                if blocked:
                    failures[name] = "requires " + ", ".join(sorted(blocked))
                    continue
                try:
                    w.dose_steps(module,selection)
                except (RuntimeError,OSError,ValueError) as exc:
                    failures[name] = str(exc)
            if failures:
                raise RuntimeError("Incomplete DOSE analyses: "+str(failures))
        w.extensions()
    return 0
if __name__=="__main__":
    try:sys.exit(main())
    except (OSError,ValueError,RuntimeError) as exc:sys.exit(f"ERROR: {exc}")
