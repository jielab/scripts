"""Official LDSC, unconstrained intercepts, one run per pair."""

import shutil, gzip, subprocess, sys, os, itertools, json, shlex
from pathlib import Path
import numpy as np
import pandas as pd
from gwas import bh
import sys as _runner_sys
_runner_sys.path.append(str(Path(__file__).resolve().parents[2] / "0f"))
from trait_runner import WORK


def program(o):
    if o.ldsc_python:
        return shlex.split(o.ldsc_python)
    for prefix in [
        WORK / ".conda/envs",
        Path.home() / "anaconda3/envs",
        Path.home() / ".conda/envs",
        Path.home() / "miniconda3/envs",
    ]:
        p = prefix / "ldsc/bin/python"
        if p.is_file():
            return [str(p)]
    conda = Path(os.getenv("OS_GU_CONDA", WORK / "software/gu/conda")) / "bin/conda"
    if conda.is_file():
        return [str(conda), "run", "-n", "ldsc", "python"]
    if shutil.which("conda"):
        return ["conda", "run", "-n", "ldsc", "python"]
    return [sys.executable]


def execute(cmd, log):
    env = os.environ.copy()
    env.update({k: "1" for k in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"]})
    with log.open("w") as f:
        print(shlex.join(cmd), file=f, flush=True)
        try:
            subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True, env=env)
        except (OSError, subprocess.CalledProcessError) as ex:
            print(ex, file=f)
            return False
    return True


def valid(f):
    if not f.exists():
        return False
    with gzip.open(f, "rt") as h:
        return set("SNP A1 A2 Z N".split()) <= set(h.readline().split()) and bool(
            h.readline().strip()
        )


def prep(o, y, src, tmp, out):
    cache = src.parent / (y + ".sumstats.gz")
    if not o.remunge and valid(cache) and cache.stat().st_mtime >= src.stat().st_mtime:
        return cache, "adjacent_cache_verify_release"
    prog = o.ldsc_dir / "munge_sumstats.py"
    if not prog.is_file() or not o.hm3.is_file():
        return None, "missing_munge_or_HM3"
    prefix = tmp / y / "ldsc"
    fixed = prefix.with_suffix(".gz")
    with gzip.open(src, "rt") as inp:
        header = inp.readline().split()
    if "N" not in header:
        return None, "missing_N"
    keep = set(pd.read_csv(o.hm3, sep=r"\s+", usecols=["SNP"], dtype=str).SNP)
    cols = "SNP EA NEA N BETA P".split()
    with gzip.open(fixed, "wt") as fp:
        fp.write("\t".join(cols) + "\n")
        for t in pd.read_csv(src, sep=r"\s+", usecols=cols + ["CHR"], dtype=str, chunksize=o.chunk):
            t = t[
                t.SNP.isin(keep)
                & t.CHR.str.replace("^chr", "", case=False, regex=True).isin(map(str, range(1, 23)))
            ].copy()
            for k in ["P", "N", "BETA"]:
                t[k] = pd.to_numeric(t[k], errors="coerce")
            t = t[t.P.between(0, 1) & (t.N > 0) & np.isfinite(t.N) & np.isfinite(t.BETA)].copy()
            t["P"] = t.P.clip(lower=1e-300)
            t[cols].to_csv(fp, index=False, header=False, sep="\t")
    cmd = program(o) + [
        str(prog),
        "--sumstats",
        str(fixed),
        "--out",
        str(prefix),
        "--merge-alleles",
        str(o.hm3),
        "--snp",
        "SNP",
        "--a1",
        "EA",
        "--a2",
        "NEA",
        "--signed-sumstats",
        "BETA,0",
        "--p",
        "P",
        "--N-col",
        "N",
        "--chunksize",
        "20000",
    ]
    ok = execute(cmd, out / (y + ".munge.txt"))
    f = Path(str(prefix) + ".sumstats.gz")
    return (f, "munged") if ok and valid(f) else (None, "munge_failed")


def parse(f):
    txt = f.read_text()
    if "Analysis finished at" not in txt:
        raise ValueError("truncated log")
    if "Summary of Genetic Correlation Results" not in txt:
        raise ValueError("No bivariate summary")
    rows = txt.rsplit("Summary of Genetic Correlation Results", 1)[1].splitlines()
    i = next(i for i, r in enumerate(rows) if r.split()[:4] == ["p1", "p2", "rg", "se"])
    hdr = rows[i].split()
    dat = next(r.split() for r in rows[i + 1 :] if len(r.split()) == len(hdr))
    a = {k: pd.to_numeric(v, errors="coerce") for k, v in zip(hdr[2:], dat[2:])}
    if (
        not all(np.isfinite(a[k]) for k in ("rg", "se", "p"))
        or a["se"] <= 0
        or not 0 <= a["p"] <= 1
    ):
        raise ValueError("invalid rg")
    return a


def run(o, files, tmp, out):
    out.mkdir()
    sums = {}
    meta = []
    rows = []
    for y, f in files.items():
        if o.no_ldsc:
            s, why = None, "disabled"
        elif not (o.ldsc_dir / "ldsc.py").is_file():
            s, why = None, "missing_ldsc"
        else:
            s, why = prep(o, y, f, tmp, out)
        if s:
            sums[y] = s
        meta.append(dict(trait=y, status=why))
    pd.DataFrame(meta).to_csv(out / "inputs.csv", index=False)

    def pair(xy):
        x, y = xy
        v = dict(trait1=x, trait2=y, status="inputs_unavailable", rg=np.nan, se=np.nan, p=np.nan)
        if x in sums and y in sums:
            pref = out / (x + "__" + y)
            cmd = program(o) + [
                str(o.ldsc_dir / "ldsc.py"),
                "--rg",
                str(sums[x]) + "," + str(sums[y]),
                "--ref-ld-chr",
                o.ref_ld,
                "--w-ld-chr",
                o.weights,
                "--out",
                str(pref),
            ]
            if execute(cmd, Path(str(pref) + ".console.txt")):
                try:
                    vals = parse(Path(str(pref) + ".log"))
                    v.update(vals, status="ok", out_of_bounds=abs(vals["rg"]) > 1)
                except (OSError, KeyError, StopIteration, ValueError):
                    v["status"] = "invalid_estimate_or_log"
            else:
                v["status"] = "ldsc_failed"
        return v

    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(max_workers=max(1, min(4, o.cores // 4))) as pool:
        rows = list(pool.map(pair, itertools.combinations(files, 2)))
    tab = pd.DataFrame(rows)
    tab["q"] = bh(tab.p)
    tab.to_csv(out / "rg.csv", index=False)
    return sums, tab
