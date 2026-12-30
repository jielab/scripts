"""Small shared utilities for BRICS v2. No cohort or genotype IO at import time."""
from __future__ import annotations

# Core2
# Core2
import contextlib
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import pandas as pd

VERSION = "brics-20261217"
POPS = ("EUR", "AFR", "EAS", "SAS")

def rscript_command(executable):
    """Run the two project Bash launchers as readable files, even on a noexec mount.

    Keep Rscript and custom executables as single argv entries. The caller
    appends R options and script arguments without shell parsing.
    """
    program = os.fspath(executable)
    if os.path.dirname(program) and Path(program).name in ("rscript.sh", "0os.sh"):
        return ["bash", os.path.abspath(program)]
    return [program]


@contextlib.contextmanager
def text_open(path):
    path = Path(path)
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt") as stream: yield stream
    elif str(path).endswith(".zst"):
        import zstandard
        with path.open("rb") as raw, zstandard.ZstdDecompressor().stream_reader(raw) as dec:
            with io.TextIOWrapper(dec) as stream: yield stream
    else:
        with path.open() as stream: yield stream

def read_table(path, columns=None):
    """Keep IDs as strings, preserve empty TSV cells, optionally read RDS columns."""
    path = Path(path)
    if path.suffix.lower() == ".rds":
        with tempfile.TemporaryDirectory(prefix="brics-columns-") as folder:
            out = Path(folder) / "columns.tsv"
            script = Path(folder) / "read.R"
            script.write_text('''a <- commandArgs(TRUE)
x <- readRDS(a[1]); if (is.list(x) && !is.data.frame(x) && length(x)==1) x <- x[[1]]
if (!is.data.frame(x)) stop("RDS must contain a data.frame")
if (length(a)>2) x <- x[, intersect(names(x), a[-c(1,2)]), drop=FALSE]
options(digits=17)
write.table(x, a[2], sep="\\t", row.names=FALSE, quote=TRUE, na="NA")
''')
            subprocess.run([*rscript_command(os.environ.get("BRICS_RSCRIPT", "Rscript")), "--vanilla", str(script), str(path), str(out), *(columns or [])], check=True)
            return pd.read_csv(out, sep="\t", dtype=str)
    skip = 0
    with text_open(path) as stream:
        for line in stream:
            if line.startswith("##") or not line.strip(): skip += 1; continue
            sep = "\t" if "\t" in line else "," if "," in line else r"\s+"
            break
        else: raise ValueError(f"Empty table: {path}")
    with text_open(path) as stream:
        return pd.read_csv(stream, sep=sep, skiprows=skip, dtype=str,
                           usecols=(lambda c: c in columns) if columns else None)

def identified(frame, label="table"):
    frame = frame.copy()
    key = next((c for c in ("id", "eid", "IID", "#IID", "ID_2") if c in frame), None)
    if key is None: raise ValueError(f"{label} needs id/eid/IID")
    frame["id"] = frame[key].astype("string").str.strip().str.replace(r"^([0-9]+)\.0+$", r"\1", regex=True)
    if frame.id.isna().any() or frame.id.isin(["", "NA", "nan"]).any() or frame.id.duplicated().any():
        raise ValueError(f"{label} has missing or duplicate IDs")
    frame["id"] = frame.id.astype(str)
    return frame

def aligned(frame, ids, label="table", allow_missing=False):
    frame = identified(frame, label).set_index("id")
    missing = pd.Index(ids).difference(frame.index)
    if len(missing) and not allow_missing: raise ValueError(f"{label}: {len(missing)} required IDs missing")
    return frame.reindex(ids).rename_axis("id").reset_index()

def atomic_table(frame, path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".{os.getpid()}.partial")
    frame.to_csv(temporary, sep="\t", index=False, na_rep="NA", compression="gzip" if str(path).endswith(".gz") else None)
    temporary.replace(path)

def json_default(obj):
    if isinstance(obj, Path): return str(obj)
    if isinstance(obj, np.ndarray): return obj.tolist()
    if isinstance(obj, np.generic): return obj.item()
    raise TypeError(type(obj).__name__)

def atomic_json(value, path):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".{os.getpid()}.partial")
    temporary.write_text(json.dumps(value, indent=2, default=json_default, ensure_ascii=False) + "\n")
    temporary.replace(path)

def stamp(path):
    path = Path(path).resolve(); stat = path.stat()
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}

def group_fraction(group, seed, salt="split"):
    # Hashing identifiers is deterministic allocation, not a file-integrity workflow.
    keys = pd.Series(group, dtype=str)
    values = {g: int.from_bytes(hashlib.blake2b(f"{seed}:{salt}:{g}".encode(), digest_size=8).digest(), "big") / 2**64 for g in keys.unique()}
    return keys.map(values).to_numpy(float)

def group_folds(group, n_splits=5, seed=20261115):
    groups = pd.Series(group, dtype=str)
    if groups.nunique() < n_splits: raise ValueError("Too few family groups for OOF folds")
    unique = np.array(sorted(groups.unique()), dtype=object)
    rng = np.random.default_rng(seed); rng.shuffle(unique)
    counts = groups.value_counts(); loads = np.zeros(n_splits, dtype=int); mapping = {}
    # Greedy, group-wise balance without inspecting phenotypes.
    for g in unique:
        k = int(np.argmin(loads)); mapping[g] = k; loads[k] += int(counts[g])
    return groups.map(mapping).to_numpy(int)

def check_roles(cohort):
    required = {"id", "group_id", "role", "ancestry"}
    if not required <= set(cohort): raise ValueError(f"Cohort missing {required-set(cohort)}")
    if cohort.group_id.isna().any() or cohort.groupby("group_id").role.nunique().max() != 1:
        raise ValueError("Family group crosses roles or is missing")
    if not cohort.role.isin(["train", "tune", "calibration", "test"]).all():
        raise ValueError("Roles must be train/tune/calibration/test")
    for role in ("train", "tune", "calibration", "test"):
        if not cohort.role.eq(role).any(): raise ValueError(f"Empty {role} role")

def expand(value):
    if isinstance(value, dict): return {k: expand(v) for k, v in value.items()}
    if isinstance(value, list): return [expand(v) for v in value]
    if isinstance(value, str): return os.path.expanduser(os.path.expandvars(value))
    return value

def load_config(path):
    import yaml
    with open(path) as stream: value = yaml.safe_load(stream)
    if not isinstance(value, dict): raise ValueError("Config must be a YAML/JSON mapping")
    cfg = expand(value)
    # Older BRICS installs use imp.LIFT. Prefer the existing configured release;
    # allow a 38/imp-only installation without mixing releases by chromosome.
    inputs=cfg.get("inputs",{})
    if inputs.get("genotype_dir"):
        ref=Path(inputs["genotype_dir"])
        if ref.parts[-3:]==("ygb","38","imp.LIFT") and not ref.exists() and ref.with_name("imp").is_dir():
            inputs["genotype_dir"]=str(ref.with_name("imp"))
    return cfg

class NumericDesign:
    """Training-only median imputation and scaling. No per-test-set normalization."""
    def __init__(self, columns): self.columns = list(columns)
    def fit(self, frame):
        x = frame[self.columns].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        if not np.isfinite(x).any(axis=0).all(): raise ValueError("An input feature is entirely missing in training")
        x[~np.isfinite(x)] = np.nan
        self.median = np.nanmedian(x, axis=0)
        x = np.where(np.isfinite(x), x, self.median)
        self.mean = x.mean(axis=0); self.scale = x.std(axis=0)
        self.scale[self.scale < 1e-12] = 1
        return self
    def transform(self, frame):
        x = frame[self.columns].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        return (np.where(np.isfinite(x), x, self.median) - self.mean) / self.scale
    def fit_transform(self, frame): return self.fit(frame).transform(frame)


# One trait per worker, including its outcome type and output namespace.
import re

def valid_trait(name):
    return bool(re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_-]|\.(?=[A-Za-z0-9]))*", name)) and name not in {
        'main','paper','tmp','jobs','logs','qc','cohort','state','gwas_inputs','pca','prsformer'}

def is_binary(trait):
    if os.environ.get("BRICS_ACTIVE_TRAIT") == trait:
        return os.environ.get("BRICS_OUTCOME_TYPE", "") == "binary"
    return trait == "t2dm"

def set_outcome(cfg, root, trait):
    folder = Path(root)/trait/"cohort"
    people = read_table(folder/"participants.tsv.gz", ["id","role"])
    y = aligned(read_table(folder/f"{trait}.development.tsv.gz"), people.loc[people.role.eq("train"),"id"]).y.to_numpy(float)
    choice=outcome_type(cfg,trait,y)
    os.environ["BRICS_ACTIVE_TRAIT"]=trait
    os.environ["BRICS_OUTCOME_TYPE"]=choice
    return choice


def outcome_type(cfg,trait,y):
    """BRICS and PRSformer resolve the same task from TRAIN only."""
    choice = cfg.get("outcome_types", {}).get(trait, "auto")
    if choice not in {"auto","binary","continuous"}:
        raise ValueError(f"Invalid outcome type for {trait}: {choice}")
    values = np.unique(y[np.isfinite(y)])
    if len(values)<2:
        raise ValueError(f"{trait}: insufficient variation in TRAIN outcomes")
    if choice=="auto":
        choice = "binary" if np.array_equal(values,[0,1]) else "continuous"
    if choice=="binary" and not np.array_equal(values,[0,1]):
        raise ValueError(f"{trait}: binary outcome must be coded 0/1")
    return choice


# Cheap output completeness and file records; no full-file content scans.
def file_record(path):
    p = Path(path)
    stat = p.stat()
    return "file:" + str(stat.st_size) + ":" + str(stat.st_mtime_ns)


def complete_files(paths):
    return all(Path(p).is_file() and Path(p).stat().st_size > 0 for p in paths)


# Ordered process parallelism with one shared CPU and host-memory budget.
import math

def available_memory():
    """Conservative host/cgroup headroom; zero disables RAM staging on unknown hosts."""
    try:
        fields=dict(line.split(":",1) for line in Path("/proc/meminfo").read_text().splitlines())
        available=int(fields["MemAvailable"].split()[0])*1024
        # Resolve this process's cgroup, including nested container limits.
        cgroup=next((line.split(":",2)[2] for line in Path("/proc/self/cgroup").read_text().splitlines()
                     if line.startswith("0::")), "")
        root=Path("/sys/fs/cgroup")
        current=root/cgroup.lstrip("/")
        while current.is_relative_to(root):
            limit=current/"memory.max"
            if limit.is_file() and limit.read_text().strip()!="max":
                available=min(available,max(0,int(limit.read_text())-int((current/"memory.current").read_text())))
            if current==root:break
            current=current.parent
        return available
    except (OSError,ValueError,KeyError):
        return 0



def worker_count(threads, tasks, *, memory_per_worker_gib=.5, reserve_gib=0.):
    if int(threads) != threads or threads < 1:
        raise ValueError("threads must be a positive integer")
    count = min(int(threads), max(1, int(tasks)))
    cap = os.environ.get("BRICS_MEMORY_CAP_GB")
    headroom=available_memory()/2**30
    if cap or headroom:
        budget=min([v for v in (float(cap) if cap else 0,headroom) if v>0])
        available = max(0., budget*.8-float(reserve_gib))
        count = min(count, max(1, int(available/max(.01, memory_per_worker_gib))))
    return max(1, count)


def ordered_map(function, arguments, workers, *, inner_threads=1):
    """Yield in input order; process exceptions propagate before publication.

    Arrays above 1 MiB are shared through read-only joblib memmaps. Dispatch is
    bounded; inner BLAS/OpenMP pools cannot each claim the whole allocation.
    The caller retains all random-number generation and deterministic ordering.
    """
    if workers == 1:
        for args in arguments:
            yield function(*args)
        return
    from joblib import Parallel, delayed, parallel_config
    with parallel_config(backend="loky", inner_max_num_threads=int(inner_threads)):
        with Parallel(n_jobs=int(workers), return_as="generator", pre_dispatch=workers,
                      batch_size=1, max_nbytes="1M", mmap_mode="r") as pool:
            yield from pool(delayed(function)(*args) for args in arguments)


def row_slices(length, workers):
    width = max(1, math.ceil(length/max(1, workers)))
    return [(start, min(length, start+width)) for start in range(0, length, width)]
