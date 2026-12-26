#!/usr/bin/env python3
"""Independent ARG method x chromosome LSF jobs; no inference on the login node."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))


def get(args, flag, default=None):
    positions = [i for i, value in enumerate(args) if value == flag]
    if len(positions) > 1:
        raise ValueError(f"Duplicate option: {flag}")
    if not positions:
        return default
    i = positions[0]
    if i + 1 == len(args) or args[i + 1].startswith("--"):
        raise ValueError(f"{flag} requires a value")
    return args[i + 1]


def put(args, flag, value):
    args = list(args)
    if flag in args:
        args[args.index(flag) + 1] = value
    else:
        args += [flag, value]
    return args


def worker_environment():
    """Retain resolved project overrides when a saved .cmd is submitted later.

    A copied runtime.env contains default expressions, not the caller's resolved
    DIR_*/GU_* values. LSF inheritance alone does not preserve those values when
    --plan-only and the later submission happen in different shells.
    """
    exact = {
        "DIR_WORK",
        "DIR_DATA",
        "DIR_SCRATCH",
        "DIR_SOFTWARE",
        "CHECK_GRCH_SNP_LIST",
        "WORKFLOW_CORES",
        "GU_PYTHON",
        "GU_ENV_PREFIX",
        "GU_REF_ROOT",
        "GU_ANALYSIS_BASE",
        "GU_SINGER_HOME",
        "GU_SOFT",
        "GU_FILES_ROOT",
        "GU_QUEUE",
    }
    return {key: value for key, value in os.environ.items() if key in exact}


def validate_queue(queue: str, gpu: bool) -> None:
    """Reject known CPU/GPU conflicts; leave unknown site queues available."""
    from qiming_resources import CPU_LIMITS

    if gpu and queue in CPU_LIMITS:
        raise ValueError(
            f"Queue {queue} is in the configured CPU inventory; select a GPU queue for a GPU method"
        )
    configured_gpu = {os.environ.get(name) for name in ("GU_GPU_QUEUE", "HPC_GPU_QUEUE")}
    if not gpu and queue not in CPU_LIMITS and queue in configured_gpu:
        raise ValueError(
            f"Queue {queue} is configured as a GPU queue; select a CPU queue for this CPU stage"
        )


from workflow_cpu import core_budget
from qiming_resources import cpu_slots
import submit_jobs

ROOT = Path(__file__).resolve().parents[1]
METHODS = ("tsinfer", "singer")


def atomic(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(value, indent=2) + "\n")
    tmp.replace(path)


def chromosomes(value):
    result = []
    for token in re.split(r"[,;\s]+", value.strip()):
        token = re.sub(r"^chr", "", token, flags=re.I).upper()
        if token == "AUTOSOME":
            token = "1-22"
        if re.fullmatch(r"\d+-\d+", token):
            a, b = map(int, token.split("-"))
            if not 1 <= a <= b <= 22:
                raise ValueError("Invalid chromosome range")
            result.extend(map(str, range(a, b + 1)))
        else:
            result.append("X" if token == "23" else token)
    if not result or not set(result) <= set(map(str, range(1, 23))) | {"X"}:
        raise ValueError("--chr must select chromosomes 1..22 or X")
    if len(result) != len(set(result)):
        raise ValueError("Duplicate chromosome selection")
    return result


def directory(value):
    path = Path(value).expanduser().resolve()
    if any(c in str(path) for c in ("\n", "\r", '"')):
        raise ValueError("Directory names cannot contain newlines or double quotes")
    return path


def record(task_dir, phase, code=0):
    job = os.environ["LSB_JOBID"]
    path = Path(task_dir) / f"attempt.{job}.json"
    now = time.time()
    data = json.loads(path.read_text()) if path.exists() else {"job_id": job, "started": now}
    data.update(state="RUN" if phase == "start" else ("DONE" if code == 0 else "EXIT"))
    if phase != "start":
        data.update(finished=now, elapsed_seconds=round(now - data["started"], 3), exit_code=code)
    atomic(path, data)


def plan(raw):
    # Serialize planning/submission so repeated public build commands cannot
    # partially overwrite one another's job manifests.
    root = directory(os.environ["GU_ANALYSIS_BASE"]) / "arg"
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".plan.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _plan(raw)


def _plan(raw):
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--queue", default=os.environ.get("GU_QUEUE", "38"))
    parser.add_argument("--slots", type=int)
    parser.add_argument("--walltime", default=os.environ.get("HPC_WALLTIME", "120:00"))
    parser.add_argument("--run-dir")
    parser.add_argument("--plan-only", action="store_true")
    opts, args = parser.parse_known_args(raw)
    if not args or args[0] not in ("build", "prep_gen"):
        raise ValueError("Expected build or prep_gen")
    action = args[0]
    methods = get(args, "--method", "tsinfer").lower().split(",")
    if not methods or not set(methods) <= set(METHODS) or len(methods) != len(set(methods)):
        raise ValueError("--method must contain distinct tsinfer,singer names")
    chrs = chromosomes(get(args, "--chr", "1-22,X"))
    target = get(args, "--target", "1kg")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", target):
        raise ValueError("Invalid --target")
    build = get(args, "--grch", "38")
    if build != "38":
        raise ValueError("Only GRCh38 is supported")
    if "--dir-target" in args and "--dir-gen" in args:
        raise ValueError("Use only --dir-target (or its legacy alias --dir-gen)")
    args = ["--dir-target" if x == "--dir-gen" else x for x in args]
    source = directory(get(args, "--dir-target", str(Path(os.environ["GU_REF_ROOT"]) / target / build)))
    if not source.is_dir():
        raise ValueError(f"Missing target directory: {source}")
    threads, jobs = (
        int(get(args, "--threads", str(core_budget()))),
        int(get(args, "--jobs", str(core_budget()))),
    )
    memory = int(
        get(
            args,
            "--memory-limit-gb",
            os.environ.get("ARG_MEMORY_LIMIT_GB", os.environ.get("MEMORY_DEFAULT_GIB", "32")),
        )
    )
    if min(threads, jobs, memory) < 1:
        raise ValueError("--threads, --jobs, --memory-limit-gb must be positive")
    slots = opts.slots if opts.slots is not None else threads
    if slots < threads:
        raise ValueError("--slots must cover --threads")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", opts.queue) or not re.fullmatch(
        r"\d+:[0-5]\d", opts.walltime
    ):
        raise ValueError("Invalid --queue or --walltime")
    hours, minutes = map(int, opts.walltime.split(":"))
    queue, slots = cpu_slots(opts.queue, slots, memory, hours + minutes / 60)
    validate_queue(queue, False)
    if get(args, "--format", "native") not in ("native", "trace"):
        raise ValueError("--format must be native or trace")
    # Fail typos on the login node, using the same public option names as workers.
    shell = (ROOT / "f/arg.sh").read_text()
    py = (ROOT / "f/arg.py").read_text()
    known = set(re.findall(r"--[a-z][a-z0-9-]*", shell + py))
    for arg in args[1:]:
        if arg.startswith("--") and arg not in known:
            raise ValueError(f"Unknown ARG option: {arg}")
    # Resolve user paths now; compute nodes need not start in the submission CWD.
    for flag in (
        "--dir-target",
        "--dir-pfile",
        "--dir-vcf",
        "--dir-map",
        "--sample-panel",
        "--ancestry-file",
        "--keep",
        "--keep-snv",
        "--demography",
        "--map-pattern",
    ):
        value = get(args, flag)
        if value:
            args = put(args, flag, str(directory(value)))
    root = directory(os.environ["GU_ANALYSIS_BASE"]) / "arg" / target / build
    base = root / "jobs"
    environment = worker_environment()
    key = None
    if opts.run_dir:
        run = directory(opts.run_dir)
        if run.exists():
            raise ValueError(f"Run directory already exists; use submit/retry: {run}")
        run.mkdir(parents=True)
    else:
        base.mkdir(parents=True, exist_ok=True)
        code = {}
        for folder in (ROOT, ROOT.parent / "0f"):
            for path in sorted(folder.rglob("*")):
                if (
                    path.is_file()
                    and path.suffix in (".py", ".sh", ".env", ".yml", ".yaml", ".json")
                    and "__pycache__" not in path.parts
                ):
                    code[str(path.relative_to(ROOT.parent))] = hashlib.sha256(
                        path.read_bytes()
                    ).hexdigest()
        request = dict(
            argv=args,
            source=str(source),
            queue=queue,
            slots=slots,
            walltime=opts.walltime,
            environment=environment,
            code=code,
        )
        key = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()[:20]
        from workflow_layout import new_run_dir

        run = None
        for prev in sorted(base.glob("run*/plan.json")):
            if json.loads(prev.read_text()).get("request_id") == key:
                run = prev.parent
                break
        if run is not None:
            print(f"RUN_DIR={run}\nReuse existing job plan and stable output directories.", flush=True)
            if not opts.plan_only:
                manage("build", run)
            return run
        run = new_run_dir(base)
    environment.update(
        GU_CODE_ROOT=str(ROOT.parent),
        GU_ARG_BATCH_WORKER="1",
        submit="hpc",
        SUBMIT="hpc",
        WORKFLOW_WORKER="1",
        WORKFLOW_CORES=str(threads),
        ARG_RESOURCE_GUARD="scheduler",
    )
    output_base = directory(get(args, "--dir-arg", str(run / "outputs" if opts.run_dir else root)))
    prep_base = directory(
        get(args, "--dir-gen4arg", str(run / "prepared" if opts.run_dir else root / ".prepared"))
    )
    if output_base == prep_base:
        raise ValueError("--dir-arg and --dir-gen4arg must differ")
    scratch_value = get(args, "--scratch")
    scratch_base = directory(scratch_value) if scratch_value else None
    if scratch_base in (output_base, prep_base):
        raise ValueError("--scratch must differ from output/preparation directories")
    q = shlex.quote
    python = str(Path(sys.executable).resolve())
    tasks = []
    for method in methods:
        for chrom in chrs:
            key = f"{method}.chr{chrom}"
            task = run / "jobs" / key
            task.mkdir(parents=True)
            out, prep = output_base / method / f"chr{chrom}", prep_base / method / f"chr{chrom}"
            cmd = list(args)
            values = {
                "--method": method,
                "--chr": chrom,
                "--target": target,
                "--grch": build,
                "--dir-target": str(source),
                "--dir-arg": str(out),
                "--dir-gen4arg": str(prep),
                "--threads": str(threads),
                "--jobs": str(jobs if method == "singer" else 1),
                "--memory-limit-gb": str(memory),
                "--resource-guard": "scheduler",
            }
            if scratch_base:
                if method == "singer":
                    # SINGER's window scratch lives under its isolated output directory.
                    raise ValueError("SINGER does not accept --scratch; omit it for mixed-method runs")
                values["--scratch"] = str(scratch_base / method / f"chr{chrom}")
            for flag, value in values.items():
                cmd = put(cmd, flag, value)
            name = f"gu.arg.{target}.{key}"
            script = task / "job.cmd"
            recorder = shlex.join([python, str(ROOT / "f/arg_batch.py"), "_record", str(task)])
            lines = [
                "#!/bin/bash -l",
                f"#BSUB -q {queue}",
                f"#BSUB -n {slots}",
                f"#BSUB -J {name}",
                f"#BSUB -W {opts.walltime}",
                f'#BSUB -R "span[hosts=1] rusage[mem={memory}GB/host]"',
                f'#BSUB -o "{task}/%J.out"',
                f'#BSUB -e "{task}/%J.err"',
                "set -euo pipefail",
                ': "${LSB_JOBID:?Submit this file through LSF}"',
                f"exec 7>{q(str(task / '.worker.lock'))}",
                'flock -n 7 || { echo "Another worker is using this task" >&2; exit 75; }',
                f"{recorder} start",
                "finish() { code=$?; trap - EXIT; "
                + recorder
                + ' finish "$code" || true; exit "$code"; }',
                "trap finish EXIT",
                'trap "exit 143" TERM',
                'trap "exit 130" INT',
                *[f"export {key}={q(value)}" for key, value in sorted(environment.items())],
                f"export SCRIPT_LOG_DIR={q(str(task / 'console'))}",
                f"cd {q(str(task))}",
                shlex.join(["bash", str(ROOT / "1.arg.sh")] + cmd),
                "",
            ]
            script.write_text("\n".join(lines))
            script.chmod(0o755)
            tasks.append(
                dict(
                    key=key,
                    method=method,
                    chromosome=chrom,
                    cmd=str(script),
                    directory=str(task),
                    output=str(out),
                    prepared=str(prep),
                    argv=cmd,
                )
            )
    manifest = dict(
        version=1,
        request_id=key,
        run_dir=str(run),
        created=time.time(),
        target=target,
        build=build,
        queue=queue,
        slots=slots,
        threads=threads,
        memory_gb=memory,
        tasks=tasks,
    )
    atomic(run / "plan.json", manifest)
    print(
        f"RUN_DIR={run}\nGenerated {len(tasks)} independent LSF jobs ({len(methods)} methods x {len(chrs)} chromosomes).",
        flush=True,
    )
    print(f"Each job: queue={queue}, slots={slots}, threads={threads}, RAM={memory} GiB", flush=True)
    if opts.plan_only:
        print("Plan only: no jobs submitted. Use: ./1.arg.sh submit " + shlex.quote(str(run)))
    else:
        manage("submit", run)
    return run


def task_states(plan):
    run = Path(plan["run_dir"])
    journal = run / "submission.jsonl"
    latest = {}
    if journal.exists():
        for line in journal.read_text().splitlines():
            row = json.loads(line)
            if "cmd" in row:
                latest[row["cmd"]] = row
    ids = [r["job_id"] for r in latest.values() if r.get("job_id")]
    live = {}
    if ids:
        try:
            probe = subprocess.run(
                ["bjobs", "-a", "-noheader", "-o", "jobid stat", *ids],
                capture_output=True,
                text=True,
                timeout=30,
            )
            for line in probe.stdout.splitlines():
                fields = line.split()
                if len(fields) == 2 and fields[0] in ids:
                    live[fields[0]] = fields[1]
        except (OSError, subprocess.SubprocessError):
            pass  # An absent job is UNKNOWN, never an implicit success/failure.
    cache_path = run / "terminal.json"
    terminal = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    terminal.update({job: state for job, state in live.items() if state in ("DONE", "EXIT")})
    atomic(cache_path, terminal)
    result = []
    for task in plan["tasks"]:
        entry = latest.get(task["cmd"])
        job = entry.get("job_id") if entry else None
        receipt = Path(task["directory"]) / f"attempt.{job}.json"
        data = json.loads(receipt.read_text()) if job and receipt.exists() else {}
        state = "NOT_SUBMITTED" if entry is None else "UNKNOWN"
        if job:
            state = live.get(job, terminal.get(job, "UNKNOWN"))
            if state == "UNKNOWN" and data.get("state") in ("DONE", "EXIT"):
                state = data["state"]
        elapsed = data.get("elapsed_seconds")
        if elapsed is None and data.get("started") and state == "RUN":
            elapsed = round(time.time() - data["started"], 1)
        result.append(dict(task=task, job_id=job, state=state, elapsed_seconds=elapsed))
    return result


def manage(action, run, plan_only=False):
    run = directory(run)
    plan_data = json.loads((run / "plan.json").read_text())
    if plan_data.get("build") != "38":
        raise ValueError("Only GRCh38 plans are allowed")
    if Path(plan_data["run_dir"]) != run:
        raise ValueError("Saved batches contain absolute paths; do not move the run directory")
    with (run / ".submit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        rows = task_states(plan_data)
        print("METHOD\tCHR\tJOB_ID\tSTATUS\tELAPSED_SECONDS")
        for row in rows:
            t = row["task"]
            elapsed = row["elapsed_seconds"]
            print(
                f"{t['method']}\t{t['chromosome']}\t{row['job_id'] or '-'}\t{row['state']}\t{elapsed if elapsed is not None else '-'}"
            )
        if action == "status":
            return rows
        wanted = (
            {"NOT_SUBMITTED", "EXIT", "DONE"}
            if action == "build"
            else ({"EXIT"} if action == "retry" else {"NOT_SUBMITTED"})
        )
        paths = [Path(r["task"]["cmd"]) for r in rows if r["state"] in wanted]
        print(
            f"{action}: {len(paths)} eligible jobs; active and UNKNOWN jobs are excluded. Workers verify and skip matching outputs.",
            flush=True,
        )
        if plan_only:
            for p in paths:
                print(p)
        elif paths:
            submit_jobs.run(
                paths,
                mode="hpc",
                wait=os.environ.get("SUBMIT_WAIT") == "TRUE",
                journal=run / "submission.jsonl",
            )
        return rows


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    if args and args[0] == "_record":
        record(args[1], args[2], int(args[3]) if len(args) > 3 else 0)
    elif args and args[0] in ("status", "submit", "retry"):
        p = argparse.ArgumentParser()
        p.add_argument("action", choices=("status", "submit", "retry"))
        p.add_argument("run_dir")
        p.add_argument("--plan-only", action="store_true")
        a = p.parse_args(args)
        manage(a.action, a.run_dir, a.plan_only)
    else:
        args = [
            part
            for arg in args
            for part in (arg.split("=", 1) if arg.startswith("--") and "=" in arg else [arg])
        ]
        plan(args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(2)
