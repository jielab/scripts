#!/usr/bin/env python3
"""Schedule the existing GWAS pipeline as a bounded local or LSF compute job.

Planning and sample-size input validation occur here before submission.
No genotype/reference scans or statistical work run on a login node. The scientific driver keeps
its chromosome dependencies and its existing validated completion markers.
HPC REGENIE submissions use one independently scheduled job per phenotype.
"""
from __future__ import annotations
from dataclasses import replace
import hashlib
import csv
import tempfile
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / "0f"))
import workflow_jobs as workflow
from qiming_resources import cpu_queue
from workflow_cpu import core_budget


def option(argv, name, default=None):
    names = (name,) if isinstance(name, str) else name
    value = default
    for i, token in enumerate(argv):
        if token in names:
            if i + 1 >= len(argv) or argv[i + 1].startswith("--"):
                raise ValueError(f"{token} requires a value")
            value = argv[i + 1]
        elif any(token.startswith(n + "=") for n in names):
            value = token.split("=", 1)[1]
    return value


def set_option(argv, name, value):
    names = (name,) if isinstance(name, str) else name
    out, i = [], 0
    while i < len(argv):
        if argv[i] in names:
            i += 2
        elif any(argv[i].startswith(n + "=") for n in names):
            i += 1
        else:
            out.append(argv[i]); i += 1
    return out + [names[0], str(value)]


def label(value, limit):
    """Keep LSF names readable, safe and distinct after sanitizing/truncation."""
    safe = re.sub(r"[^A-Za-z0-9_.-]", "-", value).strip(".-") or "analysis"
    if safe != value or len(safe) > limit:
        safe = safe[:limit - 9] + "-" + hashlib.sha256(value.encode()).hexdigest()[:8]
    return safe


def regenie_jobs(job):
    args = job.argv[3:]
    names = ("--pheno-name", "--phenotypes", "--traits")
    traits = option(args, names, "height").split(",")
    if any(not t or t in {".", ".."} or any(c.isspace() or c in "/\\" or ord(c) < 32 or ord(c) == 127 for c in t) for t in traits):
        raise ValueError("Empty or invalid trait name in --pheno-name")
    if len(set(traits)) != len(traits):
        raise ValueError("Duplicate trait name in --pheno-name")
    kind = option(args, "--type", "auto")
    if kind not in {"auto", "qt", "ordinal", "bt", "t2e"}:
        raise ValueError("Invalid --type")
    inferred = {"bmi": "qt", "height": "qt", "ldl": "qt", "bald": "ordinal",
                "bald12": "bt", "bald13": "bt", "bald14": "bt", "cvd_cad.Yt2e": "bt", "cvd_cad.t2e": "t2e"}
    jobs = []
    for trait in traits:
        trait_type = kind if kind != "auto" else inferred.get(trait, "qt" if trait.endswith(".adu") else None)
        if trait_type is None:
            raise ValueError(f"Specify --type for {trait}")
        jobs.append(replace(job, key=f"{trait_type}.{label(trait, 64)}",
                            argv=job.argv[:3] + set_option(args, names, trait)))
    return jobs


def screen_eaf(job):
    args=job.argv[3:]
    name=option(args,"--label","main")
    category=option(args,"--category","common")
    project=Path(option(args,"--dir-out",str(Path(os.environ["GWAS_DATA_ROOT"])/"gwas"/name)))
    root=project/category
    selected=option(args,"--gwas","all")
    auto=selected in ("","all")
    tags=sorted(p.name for p in root.iterdir() if p.is_dir() and not p.name.startswith(".")) if auto else selected.split(",")
    if len(set(tags))!=len(tags) or not all(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*",t) for t in [name,category,*tags]):
        raise ValueError("Invalid GWAS selection")
    base=Path(os.environ["GWAS_ANALYSIS_ROOT"])
    report=base/"format"/(name+".check.tsv")
    counts={}
    if report.is_file() and not option(args,"--dir-out"):
        with report.open() as inp:
            for row in csv.DictReader(inp,delimiter="\t"):
                if row.get("Category")==category and row.get("Status")=="OK" and row.get("EAF_missing_or_invalid")=="0":
                    counts[row["GWAS"]]=(0,row["SNP_total"])
    paths={}
    pending=[]
    for t in tags:
        src=root/t/"gwas"/(t+".gz")
        if not src.is_file():
            if not auto:raise FileNotFoundError(src)
            print(f"[SKIP] {src} not found",flush=True)
            continue
        paths[t]=src
        redo=option(args,"--replace-ygb","FALSE").upper()=="TRUE"
        if (t not in counts or src.stat().st_mtime_ns>=report.stat().st_mtime_ns or
                (redo and any((root/t/"qc").glob(t+".ygb.*"))) or
                (redo and any((root/t/"qc").glob("before-eaf-*")))):
            pending.append(t)
    if pending:
        directory=Path(os.environ.get("GWAS_PLAN_DIR",str(base/"logs")))
        directory.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=directory.resolve()) as tmp:
            result=Path(tmp)/"counts.json"
            scan=replace(job,key="screen-eaf",env={**job.env,"GWAS_EAF_SCREEN":str(result)},
                         argv=job.argv[:3]+set_option(args,"--gwas",",".join(pending)))
            path=workflow.write_plan([scan],directory,mode="hpc",name="gwas-screen")
            print(f"[EAF] Checking {len(pending)} files on HPC: {path}",flush=True)
            workflow.run_plan(path,submit="hpc",jobs=1,wait=True)
            counts.update(json.loads(result.read_text()))
    needed=[]
    for t,src in paths.items():
        n,total=counts[t]
        msg=(f"{n}/{total} missing or previously imputed EAF" if option(args,"--replace-ygb","FALSE").upper()=="TRUE"
             else "has no EAF" if n and n==total else f"has {n}/{total} missing EAF")
        print(f"[EAF] {src} {msg}",flush=True)
        if n or option(args,"--round-existing","FALSE").upper()=="TRUE":needed.append(t)
    print(f"[EAF] {len(needed)} selected from {len(paths)} GWAS files",flush=True)
    return replace(job,argv=job.argv[:3]+set_option(args,"--gwas",",".join(needed))) if needed else None


def format_jobs(job):
    """Independent trait allocations; isolate coordinator files and locks."""
    args = job.argv[3:]
    selected = option(args, "--gwas", "")
    # PGS includes a cohort-wide merge; keep its existing coordinator.
    if not selected or selected == "all" or "pgs" in job.key.split("_") or job.key == "all":
        return [job]
    traits = selected.split(",")
    if len(set(traits)) != len(traits) or any(
        not t or t in {".", ".."} or any(c.isspace() or c in "/\\" or ord(c) < 32 for c in t)
        for t in traits
    ):
        raise ValueError("Empty, duplicate or invalid trait in --gwas")
    return [replace(job, key=f"{job.key}.{label(t, 64)}",
                    argv=job.argv[:3] + set_option(set_option(args, "--gwas", t), "--jobs", "1"),
                    env={**job.env, "GWAS_TRAIT_SCOPE": label(t, 64)})
            for t in traits]


def integer(value, name):
    if not str(value).isdigit() or int(value) <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def configure_map(argv, module):
    """Expand a JSON selection before LSF splits the CSV. Read no GWAS data."""
    cfg = option(argv, "--col-map", "")
    if not cfg.endswith(".json"):
        return argv
    label_name = option(argv, "--label", Path(cfg).stem)
    argv = set_option(argv, "--label", label_name)
    if module in ("check","dedup"):
        return argv
    mods = module.split(",")
    if "format" not in mods:
        raise ValueError("A JSON map is for format or check. Omit --col-map on downstream-only runs.")
    meta = json.loads(Path(cfg).read_bytes())["traits"]
    chosen = option(argv, "--gwas", "all")
    ids = list(meta) if chosen == "all" else chosen.split(",")
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Empty or duplicate GWAS selection")
    build = option(argv, "--grch", "auto")
    lift = option(argv, "--liftover", "auto").upper()
    for name in ids:
        if name not in meta or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name):
            raise ValueError(f"Unknown or invalid GWAS name in {cfg}: {name}")
        b = str(meta[name]["grch"])
        if b not in ("37","38") or build not in ("auto", b):
            raise ValueError(f"{name}: GRCh{b} conflicts with --grch {build}")
        if lift not in ("AUTO", "TRUE" if b=="37" else "FALSE"):
            raise ValueError(f"{name}: --liftover conflicts with GRCh{b} in the JSON map")
    if option(argv, "--raw-file") and len(ids) != 1:
        raise ValueError("--raw-file needs exactly one trait")
    if not option(argv, "--dir-raw"):
        project = option(argv, "--dir-out") or str(Path(os.environ["GWAS_DATA_ROOT"])/"gwas"/label_name)
        argv = set_option(argv, "--dir-raw", str(Path(project)/"raw"))
    if not option(argv, "--thin"):
        argv = set_option(argv, "--thin", "FALSE")
    return set_option(argv, "--gwas", ",".join(ids))


def check_plot_inputs(module, argv):
    """Catch missing plot inputs before writing a plan or submitting any trait."""
    steps = set(module.split(","))
    if "mplot" not in steps or steps & {"thin", "format", "liftover", "all"}:
        return
    if option(argv, "--thin", "TRUE").upper() == "FALSE":
        return
    clean = option(argv, "--dir-clean")
    raw = Path(option(argv, "--dir-raw", "met"))
    label = option(argv, "--label", raw.parent.name if raw.name == "raw" else raw.name)
    project = option(argv, "--dir-out")
    base = Path(project) if project else Path(os.environ["GWAS_DATA_ROOT"]) / "gwas" / label
    category = base / option(argv, "--category", "common")
    selection = option(argv, "--gwas", "all")
    if selection == "all":
        traits = [Path(clean).parent.name] if clean else sorted(
            p.name for p in category.iterdir() if (p / "gwas" / (p.name + ".gz")).is_file())
    else:
        traits = selection.split(",")
    failures = []
    for trait in traits:
        folder = Path(clean) if clean else category / trait / "gwas"
        source, thin, index = (folder / (trait + ext) for ext in (".gz", ".thin.gz", ".thin.gz.tbi"))
        try:
            original = source.stat()
        except FileNotFoundError:
            raise ValueError(f"Missing formatted GWAS: {source}") from None
        try:
            data, tbi = thin.stat(), index.stat()
            ready = (data.st_size and tbi.st_size and original.st_mtime_ns <= data.st_mtime_ns <= tbi.st_mtime_ns)
        except FileNotFoundError:
            ready = False
        if ready:
            ready = subprocess.run(["tabix", "-l", str(thin)], stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL).returncode == 0
        if not ready:
            failures.append(str(thin))
    if failures:
        raise ValueError(f"thin is required for mplot: missing, stale or invalid .thin.gz/.tbi "
                         f"for {len(failures)} GWAS ({', '.join(failures[:3])}). "
                         f"Run format.sh thin,{module} with the same options.")


def build(entry, argv):
    if entry not in {"format.sh", "gwas.sh", "compare.sh"}:
        raise ValueError("Unknown GWAS entry")
    if entry == "format.sh":
        # Its historical parser permits the module before or after valued options.
        modules, i = [], 0
        while i < len(argv):
            if argv[i].startswith("--"):
                if "=" in argv[i]:
                    i += 1
                else:
                    if i + 1 >= len(argv) or argv[i + 1].startswith("--"):
                        raise ValueError(f"{argv[i]} requires a value")
                    i += 2
            else:
                modules.append(argv[i]); i += 1
        if len(modules) > 1:
            raise ValueError("Specify one format module or one comma-separated module list")
        module = modules[0] if modules else "all"
    else:
        module = argv[0] if argv and not argv[0].startswith("-") else ""
    allowed = {"format.sh": {"make-raf", "add-eaf", "format", "thin", "magma", "liftover", "cis", "lead", "mplot", "h2", "pgs", "check", "dedup", "all"},
               "gwas.sh": {"sparseGRM", "acount", "regenie", "run_plink2", "run_saige", "prep_gwas", "account", "prep_regenie", "filter_variants", "run_regenie"},
               "compare.sh": {"compare", "ldsc", "shiny"}}
    if {"add-eaf"} & set(module.split(",")) and "," in module:
        raise ValueError("Run add-eaf separately.")
    if "make-raf" in module.split(",") and module != "make-raf":
        raise ValueError("Run make-raf separately")
    if not module or set(module.split(",")) - allowed[entry] or (entry != "format.sh" and "," in module):
        raise ValueError(f"Invalid {entry} module: {module}")
    if entry == "format.sh":
        if "dedup" in module.split(",") and module != "dedup":
            raise ValueError("Run dedup separately on existing formatted files.")
        if "check" in module.split(",") and module != "check":
            raise ValueError("Check runs automatically after format. Use check alone for a new audit.")
        argv = configure_map(argv, module)
    if entry == "gwas.sh":
        build = option(argv, "--grch", "38")
        if build not in {"37", "38"}:
            raise ValueError("--grch requires 38 or 37")
        opposite = "37" if build == "38" else "38"
        for key in ("--typ-dir", "--imputed-dir", "--output-dir"):
            value = option(argv, key, "")
            if opposite in Path(value).parts:
                raise ValueError(f"{key} conflicts with --grch {build}: {value}")
        argv = set_option(argv, "--grch", build)
    mode = os.environ.get("submit", "local")
    if mode not in {"local", "hpc"}:
        raise ValueError("submit must be local or hpc")
    run = option(argv, "--run-cmd", "TRUE").upper()
    if entry == "compare.sh" and module == "ldsc":
        run = option(argv, "--run", "TRUE").upper()
    if run not in {"TRUE", "FALSE"}:
        raise ValueError("--run-cmd/--run must be TRUE or FALSE")
    dry = os.environ.get("GWAS_PLAN_ONLY", "FALSE").upper() == "TRUE" or run == "FALSE"
    if entry == "format.sh" and not dry:
        check_plot_inputs(module, argv)
        # A custom runtime can supply a different installation on the compute node.
        runtime = os.environ.get("GWAS_RUNTIME_ENV")
        if {"h2", "all"} & set(module.split(",")) and (
            not runtime or Path(runtime).resolve() == (ROOT / "f/runtime.env").resolve()
        ):
            ldsc = Path(os.environ["GWAS_SOFTWARE_ROOT"]) / "ldsc"
            missing = [str(ldsc / name) for name in ("munge_sumstats.py", "ldsc.py")
                       if not (ldsc / name).is_file()]
            if missing:
                raise ValueError("h2 requires LDSC. Missing: " + ", ".join(missing) +
                                 ". Configure GWAS_SOFTWARE_ROOT or omit h2.")
    cores = integer(os.environ.get("GWAS_CORES", str(core_budget())), "--cores")
    default_threads = str(min(4, cores))
    memory_budget = float(os.environ.get("GWAS_MEMORY_GIB", os.environ.get("MEMORY_DEFAULT_GIB", "160" if mode == "hpc" else "32")))
    per_process = 1
    if entry == "gwas.sh":
        per_process = max(integer(option(argv, "--threads", default_threads), "--threads"),
                          integer(option(argv, "--step2-threads", option(argv, "--threads", default_threads)), "--step2-threads"))
    elif entry == "format.sh":
        per_process = max(2, integer(option(argv, "--pgs-threads", "1"), "--pgs-threads"),
                          integer(os.environ.get("GWAS_TOOL_THREADS", "2"), "--tool-threads"),
                          integer(os.environ.get("GWAS_EAF_THREADS", "2"), "GWAS_EAF_THREADS"),
                          integer(os.environ.get("GWAS_CLEAN_COMP_THREADS", "1"), "GWAS_CLEAN_COMP_THREADS"))
    per_worker_mb = 0
    if entry == "gwas.sh":
        per_worker_mb = integer(option(argv, "--memory", "24000"), "--memory")
    elif entry == "format.sh":
        per_worker_mb = max(int(os.environ.get("GWAS_PLINK_MEMORY_MB", "8192")),
                            int(os.environ.get("PGS_PLINK_MEMORY_MB", "8192")),
                            int(os.environ.get("GWAS_EAF_MEMORY_MB", "2048")))
    default_count = max(1, cores // per_process)
    if per_worker_mb:
        default_count = min(default_count, max(1, int((memory_budget - 4) * 1024 // per_worker_mb)))
    if entry == "compare.sh": default_count = 1
    count = integer(option(argv, "--jobs", str(default_count)), "--jobs")
    if entry == "format.sh" and count > default_count:
        print(f"[GWAS] --jobs {count}: using {default_count} concurrent workers "
              f"within {cores} CPU / {memory_budget:g} GiB budget; all traits will run.",
              file=sys.stderr, flush=True)
        count = default_count
    if entry == "gwas.sh" and option(argv, "--threads") is None and option(argv, "--step2-threads") is None:
        per_process = max(1, cores // count)
        default_threads = str(per_process)
    required_cores = count * per_process
    queue = os.environ.get("GWAS_QUEUE", os.environ.get("HPC_CPU_QUEUE", "33"))
    if cores < required_cores:
        raise ValueError(f"--cores must cover {required_cores} concurrent worker threads (budget: {cores})")
    if mode == "hpc" and queue == "short" and cores < 40:
        raise ValueError("HPC queue short requires --cores >=40")
    minimum_memory = 1
    if entry == "gwas.sh":
        minimum_memory = math.ceil(integer(option(argv, "--memory", "24000"), "--memory") * count / 1024 + 4)
    elif entry == "format.sh":
        plink_mb = integer(os.environ.get("GWAS_PLINK_MEMORY_MB", "8192"), "--tool-memory-mb")
        if plink_mb < 640:
            raise ValueError("--tool-memory-mb must be at least 640 for PLINK")
        minimum_memory = math.ceil(max(plink_mb,
            integer(os.environ.get("PGS_PLINK_MEMORY_MB", "8192"), "PGS_PLINK_MEMORY_MB"),
            integer(os.environ.get("GWAS_EAF_MEMORY_MB", "2048"), "GWAS_EAF_MEMORY_MB")) * count / 1024 + 4)
    memory = float(os.environ.get("GWAS_MEMORY_GIB", str(max(minimum_memory, int(os.environ.get("MEMORY_DEFAULT_GIB", "160" if mode == "hpc" else "32"))))))
    if memory < minimum_memory:
        raise ValueError(f"--memory-gb must be at least {minimum_memory} for the requested PLINK workers; reduce --jobs/--memory")
    hours = float(os.environ.get("GWAS_HOURS", "120"))
    if mode == "hpc":
        queue = cpu_queue(queue, cores, memory, hours)
    elif queue == "auto":
        queue = os.environ.get("HPC_CPU_QUEUE", "33")
    resources = workflow.resources(dict(queue=queue, cores=cores, memory_gib=memory,
                                       hours=hours,
                                       memory_scope=os.environ.get("GWAS_MEMORY_SCOPE", "site_host")))
    if os.environ.get("GWAS_RUNTIME_ENV") and not Path(os.environ["GWAS_RUNTIME_ENV"]).is_file():
        raise ValueError("--runtime-env must be a readable file on the shared filesystem")
    worker_args = list(argv)
    if entry in {"format.sh", "gwas.sh"}:
        worker_args = set_option(worker_args, "--run-cmd", "TRUE")
        worker_args = set_option(worker_args, "--jobs", str(count))
    if entry == "gwas.sh":
        worker_args = set_option(worker_args, "--threads", option(argv, "--threads", default_threads))
    if entry == "format.sh":
        worker_args = set_option(worker_args, "--foreground", "TRUE")
    if entry == "compare.sh" and module == "ldsc":
        worker_args = set_option(worker_args, "--run", "TRUE")
    keep = {"IMP_FASTA37", "IMP_FASTA38", "CXX", "DIR_WORK", "DIR_DATA", "DIR_SCRATCH", "DIR_SOFTWARE", "DATE_SCRATCH", "SHARED_PYTHON",
            "WORKFLOW_PYTHON", "PATH", "CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_EXE", "LD_LIBRARY_PATH",
            "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE", "SAIGE_ENV_DIR", "CHECK_GRCH_SNP_LIST", "PYTHONPATH", "PGS_PLINK_MEMORY_MB"}
    env = {k: v for k, v in os.environ.items() if k in keep or k.startswith("GWAS_")}
    env.update(WORKFLOW_CORES=str(cores), GWAS_WORKER="1", GWAS_PLAN_ONLY="FALSE", GWAS_PROCESS_THREADS=str(per_process), SCRIPT_CONSOLE_PASSTHROUGH="1",
               # Bound implicit OpenMP/R workers as well as explicit PLINK threads.
               OMP_NUM_THREADS=str(per_process), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", R_DATATABLE_NUM_THREADS=str(per_process))
    if entry == "format.sh":
        # For a split LSF job the whole allocation belongs to one trait.
        fanout = count
        if mode == "hpc" and option(argv, "--gwas", "") not in ("","all") and "pgs" not in module.split(",") and module not in ("all","add-eaf") and not os.environ.get("LSB_JOBID"):
            fanout = 1
        slots = max(1, cores // fanout)
        mib = int(memory * 1024 / fanout)
        env.setdefault("GWAS_SORT_THREADS", str(min(8,slots)))
        env.setdefault("GWAS_CLEAN_COMP_THREADS", str(min(4,max(1,slots//2))))
        env.setdefault("GWAS_FASTA_CACHE_MB",str(min(3200, max(0, (mib-6144)//3))))
        env.setdefault("GWAS_RSID_WORKERS",str(min(4,max(1,slots//3),max(1,mib//4096))))
    job = workflow.Job(key=module.replace(",", "_"), argv=["bash", str(ROOT / "f/worker.sh"), str(ROOT / entry), *worker_args],
                       resources=resources, env=env, cwd=str(Path.cwd()))
    return mode, dry, job


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    in_allocation = bool(args and args[0] == "--in-allocation")
    if in_allocation:
        args.pop(0)
    if not args:
        raise ValueError("An entry script is required")
    entry = args.pop(0)
    mode, dry, job = build(entry, args)
    # Ask on the user's terminal before jobs redirect stdin/stdout to logs.
    if entry == "format.sh" and not dry and not in_allocation and (set(args[0].split(",")) & {"format", "h2", "all"}):
        from format import resolve_h2_n, SampleSizeRequired
        if not option(args, "--fill-n") and not option(args, "--sample-info") and not option(args, "--n-total"):
            project = Path(option(args, "--dir-out", str(Path(os.environ["GWAS_DATA_ROOT"]) / "gwas" / option(args, "--label", "main"))))
            category = option(args, "--category", "common")
            selected = option(args, "--gwas", "all")
            traits = [p.name for p in (project / category).glob("*") if p.is_dir()] if selected == "all" else selected.split(",")
            supplied = {}
            formatting = "format" in args[0].split(",") or args[0] == "all"
            raw_sources = {}
            n_column = None
            if formatting:
                raw_dir = Path(option(args, "--dir-raw", str(project)))
                explicit_raw = option(args, "--raw-file")
                candidates = [Path(explicit_raw)] if explicit_raw else sorted(raw_dir.glob("*")) + sorted(raw_dir.glob(f"*/{category}/*/raw/*")) + sorted(project.glob(f"{category}/*/raw/*"))
                for path in candidates:
                    if not path.is_file() or path.name.startswith("decryption_report_"):
                        continue
                    name = path.name
                    for suffix in (".gz", ".bgz", ".tsv", ".txt", ".sumstats", ".assoc"):
                        if name.endswith(suffix):
                            name = name[:-len(suffix)]
                    if name != path.name or explicit_raw:
                        raw_sources.setdefault(name, path)
                if selected == "all":
                    traits = sorted(raw_sources)
                elif explicit_raw:
                    raw_sources = {trait: Path(explicit_raw) for trait in traits}
                for i, token in enumerate(args):
                    mapping = args[i + 1] if token == "--col-map" else token.split("=", 1)[1] if token.startswith("--col-map=") else ""
                    for pair in mapping.split(","):
                        if ":" in pair and pair.rsplit(":", 1)[1].upper() == "N":
                            n_column = pair.rsplit(":", 1)[0]
            for trait in traits:
                clean = option(args, "--dir-clean")
                source = (Path(clean) if clean else project / category / trait / "gwas") / (trait + ".gz")
                if formatting:
                    source = raw_sources.get(trait, source)
                if not source.is_file():
                    continue
                try:
                    n = resolve_h2_n(source, n_column=n_column, formatting=formatting, header_only=True)
                except SampleSizeRequired as exc:
                    print("[NEEDS INPUT] " + str(exc), file=sys.stderr)
                    return 2
                if n is not None:
                    supplied[trait] = n
            if supplied:
                job.env["GWAS_H2_SAMPLE_SIZES"] = json.dumps(supplied)
    if in_allocation and not dry:
        if mode != "hpc" or not os.environ.get("LSB_JOBID"):
            raise ValueError("--in-allocation requires an LSF job")
        slots = int(os.environ.get("LSB_DJOB_NUMPROC", "0"))
        if slots < job.resources["cores"]:
            raise ValueError(f"Insufficient allocated CPU slots ({slots}); need {job.resources['cores']}. Reduce --jobs/--threads or request a larger job.")
        if os.environ.get("WORKFLOW_MEMORY_GIB") and float(os.environ["WORKFLOW_MEMORY_GIB"]) < job.resources["memory_gib"]:
            raise ValueError("Allocated workflow memory is smaller than the requested GWAS budget")
        os.execvpe(job.argv[0], job.argv, {**os.environ, **job.env})
    if mode=="hpc" and job.key=="add-eaf" and not dry:
        job=screen_eaf(job)
        if job is None:return 0
    split = mode == "hpc" and entry == "gwas.sh" and job.key in {"regenie", "run_regenie"}
    jobs = regenie_jobs(job) if split else format_jobs(job) if mode == "hpc" and entry == "format.sh" else [job]
    concurrent = min(len(jobs), integer(os.environ.get("GWAS_PHENO_JOBS", str(len(jobs))), "--pheno-jobs")) if len(jobs) > 1 else 1
    directory = Path(os.environ.get("GWAS_PLAN_DIR", str(Path(os.environ["GWAS_ANALYSIS_ROOT"]) / "logs")))
    path = workflow.write_plan(jobs, directory, mode=mode,
                               name="regenie" if split else "gwas-" + entry.removesuffix(".sh"))
    _, saved = workflow.load_plan(path)
    r = saved["jobs"][0]["resources"]
    print(f"[GWAS] {len(jobs)} jobs; up to {concurrent} concurrent; each: {r['cores']} CPU slots, {r['memory_gib']:g} GiB RAM, {r['hours']:g} h", flush=True)
    if dry:
        print(f"[GWAS] Plan only. Execute the reviewed plan with: {sys.executable} {ROOT.parent / '0f/workflow_jobs.py'} run {path} --submit {mode} --jobs-N {concurrent} --wait", flush=True)
        return 0
    try:
        workflow.run_plan(path, submit=mode, jobs=concurrent, wait=os.environ.get("SUBMIT_WAIT") == "TRUE")
    finally:
        if mode == "local":
            workflow.relay_local_logs(path)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(2)
