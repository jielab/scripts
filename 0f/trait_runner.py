"""Scheduling, receipts and publication of complete runs. Standard library only."""

import argparse, os, sys, json, platform, datetime, hashlib, fcntl, shlex, subprocess, re, tempfile
from contextlib import contextmanager
from pathlib import Path
from importlib.metadata import version, PackageNotFoundError

SCRIPTS = Path(__file__).resolve().parents[1]
WORK = Path(os.getenv("DIR_WORK", "/work/sph-huangj"))
DATA = Path(os.getenv("DIR_DATA", WORK / "data"))
TRAITS = "cvd_afib,cvd_cad,cvd_hfail,cvd_pad,mi,stroke"


def csv(x):
    names = [v.strip() for v in x.split(",")]
    if len(set(names)) != len(names) or any(
        not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", v) for v in names
    ):
        raise argparse.ArgumentTypeError("Use distinct, nonempty, comma-separated names")
    return names


def parser(project, desc):
    p = argparse.ArgumentParser(
        prog="./" + project + ".sh",
        description=desc,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        allow_abbrev=False,
    )
    p.add_argument("command", nargs="?", choices=["run", "paper"], default="run")
    p.add_argument("--Y", type=csv, default=TRAITS, help="ordered outcomes")
    p.add_argument(
        "--analysis-root",
        type=Path,
        default=Path(os.getenv("DIR_ANALYSIS", WORK / "analysis")) / project,
        help="project output directory",
    )
    p.add_argument(
        "--submit",
        choices=["auto", "local", "hpc"],
        default="auto",
        help="use environment or override",
    )
    p.add_argument("--queue", default=os.getenv("HPC_CPU_QUEUE", "33"), help="LSF queue")
    p.add_argument("--cores", type=int, default=20, help="threads per job")
    p.add_argument(
        "--plan-only",
        action="store_true",
        help="show jobs without reading inputs or writing results",
    )
    p.add_argument("--_worker", help=argparse.SUPPRESS)
    return p


def setup(o, project, units):
    if not 1 <= o.cores <= 256:
        raise SystemExit("Invalid --cores")
    for k, v in vars(o).items():
        if isinstance(v, Path):
            setattr(o, k, v.expanduser().resolve())
    os.environ.update(
        {
            k: str(o.cores)
            for k in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS",
                "BLIS_NUM_THREADS",
            )
        }
    )
    if o.command == "paper":
        units = ["paper"]
    if o._worker:
        if o._worker not in units:
            raise ValueError("Job not in plan")
        return [o._worker]
    hpc = (
        os.getenv("submit") == "hpc" if o.submit == "auto" else o.submit == "hpc"
    ) and (o.command == "run" or project == "le8")
    if o.plan_only:
        print(
            json.dumps(
                dict(vars(o), jobs=units, backend="LSF" if hpc else "local"), default=str, indent=2
            )
        )
        sys.exit(0)
    if hpc:
        logs = o.analysis_root / ("logs" if project == "le8" else "jobs")
        logs.mkdir(parents=True, exist_ok=True)
        for job in units:
            cmd = ["bash", str(SCRIPTS / project / (project + ".sh")), *sys.argv[1:], "--_worker", job]
            log = str(logs / (job + ".%J"))
            subprocess.run(
                [
                    "bsub",
                    "-q",
                    o.queue,
                    "-n",
                    str(o.cores),
                    "-R",
                    "span[hosts=1]",
                    "-J",
                    project + "." + job,
                    "-o",
                    log + ".out",
                    "-e",
                    log + ".err",
                    shlex.join(cmd),
                ],
                check=True,
            )
        sys.exit(0)
    return units


def receipt(o, project, unit):
    root = SCRIPTS / project
    files = sorted(f for f in root.rglob("*") if f.suffix in (".R", ".py", ".sh") and f.is_file())
    h = hashlib.sha256()
    files.append(Path(__file__).resolve())
    if project == "le8":
        files.append(SCRIPTS / "0f/ygb_kinship.py")
        files.append(SCRIPTS / "0f/ygb_medication.R")
    for f in files:
        h.update(str(f.relative_to(SCRIPTS)).encode())
        h.update(f.read_bytes())
    deps = {}
    for x in ["numpy", "scipy", "pandas", "scikit-learn"]:
        try:
            deps[x] = version(x)
        except PackageNotFoundError:
            pass
    return dict(
        project=project,
        unit=unit,
        options=vars(o),
        python=platform.python_version(),
        packages=deps,
        code_sha256=h.hexdigest(),
        completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    )


@contextmanager
def publication_lock(root, project, unit):
    """Protect a worker process. LE8 uses one range-lock file outside its results."""
    root = Path(root).resolve()
    old = root / ("." + unit + ".lock")
    if project != "le8":
        with old.open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            yield
        return

    # All compute nodes must see this same parent on a shared filesystem.
    # A byte-range lock beyond EOF needs no data and expires on process exit.
    # Do not delete the inode, even after the last currently visible job ends.
    folder = root.parent / ".locks"
    folder.mkdir(mode=0o700, exist_ok=True)
    key = (str(root) + "\0" + unit).encode("utf-8")
    slot = int.from_bytes(hashlib.sha256(key).digest()[:7], "big")
    if unit == "1.pQTL":
        old = root / unit / ".lock"
    with (folder / "le8").open("a+b") as handle:
        fcntl.lockf(handle, fcntl.LOCK_EX | fcntl.LOCK_NB, 1, slot, os.SEEK_SET)
        # Cooperate with an already-running pre-upgrade worker if its lock exists.
        try:
            legacy = old.open("r+b")
        except FileNotFoundError:
            legacy = None
        try:
            if legacy is not None:
                fcntl.flock(legacy, fcntl.LOCK_EX | fcntl.LOCK_NB)
            yield
        finally:
            if legacy is not None:
                legacy.close()


@contextmanager
def publish(o, project, relative, unit):
    root = o.analysis_root
    final = root / relative
    final.parent.mkdir(parents=True, exist_ok=True)
    with publication_lock(root, project, unit):
        if final.exists():
            marker = final / "run.json"
            if not marker.is_file() or json.loads(marker.read_text()).get("project") != project:
                raise FileExistsError(
                    f"Existing unowned directory {final}. Choose --analysis-root."
                )
        with tempfile.TemporaryDirectory(prefix="." + unit + ".", dir=final.parent) as raw:
            base = Path(raw)
            out = base / "new"
            tmp = base / "tmp"
            out.mkdir()
            tmp.mkdir()
            yield out, tmp
            (out / "run.json").write_text(
                json.dumps(receipt(o, project, unit), indent=2, default=str)
            )
            previous = None
            if final.exists():
                previous = (
                    root
                    / "previous"
                    / datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f")
                    / relative
                )
                previous.parent.mkdir(parents=True, exist_ok=True)
                final.rename(previous)
            try:
                out.rename(final)
            except BaseException:
                if previous is not None:
                    previous.rename(final)
                raise
        print("Saved", final, flush=True)
