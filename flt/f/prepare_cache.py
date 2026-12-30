"""Atomic, independently reusable FLT preparation stages; never reuse partial output."""
import fcntl
import hashlib
import json
import os
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from gwas_inputs import outcomes
from provenance import prepared_tab
from submission_io import atomic_json

VERSION = 2


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""): h.update(block)
    return h.hexdigest()


def identity(path, content=False):
    path = Path(path).resolve()
    st = path.stat()
    if not path.is_file() or not st.st_size:
        raise ValueError(f"Missing or empty preparation input: {path}")
    # Frozen metadata is copied into each run; its content, not copy path/mtime,
    # identifies it. Large raw inputs retain path, size and nanosecond mtime.
    return {"sha256": digest(path)} if content else dict(path=str(path), size=st.st_size, mtime_ns=st.st_mtime_ns)


def stage_signature(env, script, inputs, metadata=(), selection=None, upstream=None):
    code = Path(env["FLT_CODE"])
    shared = Path(env["FLT_SHARED"])
    sources = [code/script, code/"runtime.R", code/"r_runtime.sh", code/"extract_tab.py", Path(__file__),
               shared/"pheno.R", shared/"0os.sh", shared/"0os.R"]
    return dict(version=VERSION, stage=script,
                code={str(p): digest(p) for p in sources},
                inputs=[identity(p) for p in inputs],
                metadata=[identity(p, content=True) for p in metadata],
                selection=selection, upstream=upstream,
                runtime={k: env.get(k, "") for k in ("FLT_RSCRIPT", "FLT_R_LIBRARY", "DIET_R_LIBRARY")})


def cached_step(env, name, fingerprint, outputs, build):
    """Publish a complete generation, then copy verified products to this run."""
    key = hashlib.sha256(json.dumps(fingerprint, sort_keys=True).encode()).hexdigest()
    parent = Path(env["FLT_CACHE"])/"prepare"/name
    parent.mkdir(parents=True, exist_ok=True)
    target = parent/key
    if target.is_symlink(): raise ValueError(f"Cache generation must be a real directory: {target}")
    receipt = target/"complete.json"
    with (parent/(key+".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        valid = False
        try:
            saved = json.loads(receipt.read_text())
            valid = (saved["fingerprint"] == fingerprint and set(saved["outputs"]) == set(outputs)
                     and all((target/p).is_file() and (target/p).stat().st_size == info["size"]
                             and digest(target/p) == info["sha256"] for p, info in saved["outputs"].items()))
        except (OSError, ValueError, KeyError, TypeError):
            pass
        if not valid:
            print(f"[BUILD] prepare/{name} {key[:12]}", flush=True)
            with tempfile.TemporaryDirectory(prefix=".building-", dir=parent) as temp:
                stage = Path(temp)
                build(stage)
                records = {}
                for rel in outputs:
                    p = stage/rel
                    if not p.is_file() or not p.stat().st_size:
                        raise RuntimeError(f"Preparation did not produce {rel}")
                    records[rel] = dict(size=p.stat().st_size, sha256=digest(p))
                atomic_json(stage/"complete.json", dict(fingerprint=fingerprint, outputs=records))
                if target.exists():
                    # Only this verified, content-addressed cache generation.
                    assert not target.is_symlink() and target.resolve().parent == parent.resolve()
                    shutil.rmtree(target)
                stage.rename(target)
        else:
            print(f"[REUSE] prepare/{name} {key[:12]}", flush=True)
        for rel, dest in outputs.items():
            dest = Path(dest); dest.parent.mkdir(parents=True, exist_ok=True)
            fd, temp = tempfile.mkstemp(prefix="."+dest.name+".", dir=dest.parent)
            os.close(fd)
            try:
                shutil.copy2(target/rel, temp)
                os.replace(temp, dest)
            finally:
                if os.path.exists(temp): os.unlink(temp)
    return key


def prepare(env, invoke):
    ygb = Path(env["FLT_YGB"])
    prep = Path(env["FLT_PREP"])
    cohort = Path(env["FLT_COHORT"])
    reports = Path(env["FLT_REPORTS"])
    dictionary = env.get("FLT_DICTIONARY")
    traits = env.get("FLT_TRAITS") or dictionary
    keys = {}
    budget = max(1, int(env.get("WORKFLOW_CORES", "1")))
    workers = min(3, budget)

    def tab(name):
        existing = prepared_tab(ygb, name)
        return existing if existing.is_file() else Path(env.get("FLT_RAW", str(ygb/"rap/raw/pheno.tab.gz")))

    def run(name, script, inputs, metadata, products, selection=None, upstream=None, cpus=None):
        fingerprint = stage_signature(env, script, inputs, metadata, selection, upstream)
        def build(stage):
            local = dict(env)
            threads = str(cpus or budget // workers)
            local.update(WORKFLOW_CORES=threads, R_DATATABLE_NUM_THREADS=threads)
            for kind, variable in (("prepared", "FLT_PREP"), ("cohort", "FLT_COHORT"), ("flow", "FLT_REPORTS")):
                if kind == "prepared" and name == "cohort": continue
                (stage/kind).mkdir()
                local[variable] = str(stage/kind)
            invoke(script, local)
            if stage_signature(env, script, inputs, metadata, selection, upstream) != fingerprint:
                raise RuntimeError("Preparation inputs changed during execution; cache not published")
        keys[name] = cached_step(env, name, fingerprint, products, build)
        if stage_signature(env, script, inputs, metadata, selection, upstream) != fingerprint:
            raise RuntimeError("Preparation inputs changed during cache reuse; rerun preparation")

    exposure_inputs = [tab("flt")]
    exposure_meta = list(dict.fromkeys([traits,dictionary,ygb/"common/flt.lst"]))
    exposure_products = {"prepared/flt.rds": prep/"flt.rds","prepared/phe.flt0.rds": prep/"phe.flt0.rds"}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        exposure = pool.submit(run, "exposure", "s0_1_flt.R", exposure_inputs, exposure_meta, exposure_products)
        outcome = pool.submit(run, "outcomes", "s0_2_outcome.R",
            [ygb/"Rdata/icd10.code0.rds", ygb/"Rdata/icd10.date0.rds", tab("behavioral")],
            [ygb/"common/icd10.lst", ygb/"common/behavioral.lst"],
            {"prepared/"+n: prep/n for n in ("fod.icd10.rds", "behavioral.rds")})
        lifestyle = pool.submit(run, "lifestyle", "s0_3_lifestyle_36vars.R", [tab("xx.life")],
            [ygb/"common/xx.life.lst"],
            {"prepared/lifestyle_36vars.rds": prep/"lifestyle_36vars.rds"})
        exposure.result()
        outcome.result()
        registry = outcomes(env)
        selection = {key: sorted({r[key] for r in registry if r[key]}) for key in ("cohort", "measure")}
        files = ["fpq-cross-section.rds", "dat.base.rds", "dat.base.imp.rds", "analysis_config.rds"]
        if selection["cohort"]: files.append("recruitment.imp.rds")
        products = {"cohort/"+n: cohort/n for n in files}
        products["flow/cohort-flow.csv"] = reports/"cohort-flow.csv"
        cohort_job = pool.submit(run, "cohort", "s0_4_prepare_data.R", [ygb/"Rdata/all.rds"],
            [traits, ygb/"common/icd10.lst"], products, selection,
            {name: keys[name] for name in ("exposure", "outcomes")},
            cpus=budget if lifestyle.done() or workers == 1 else budget - budget // workers)
        lifestyle.result()
        cohort_job.result()
    atomic_json(reports/"prepare-cache.json", dict(stages=keys, cohort_selection=selection))
