"""Evaluate count-based predictability and LD-boundary specificity on frozen trait rosters."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import shutil
import sys
from tempfile import TemporaryDirectory

THIS = Path(__file__).resolve()
BRICS = THIS.parents[1]
sys.path[:0] = [str(BRICS / "f"), str(BRICS.parent / "0f")]


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def implementation():
    modules = [THIS, THIS.with_name("predictability.py"), THIS.with_name("map_control.py"), THIS.with_name("stability.py")]
    # Include the repository routines called by these tests in the controls cache identity.
    modules += [BRICS/"f"/name for name in ("genomics.py","twin_refit.py","universal_blocks.py","core2.py",
              "block_models.py","block_glmnet.R","benchmark2.py","trait_context.py","parallel_runtime.py")]
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in modules}


def lock_stages(home, names, locks, verify_genotypes):
    from core2 import stamp
    from file_lock import file_lock
    from brics_driver import verified
    docs = {}
    def read(name):
        if name in docs:
            return
        path = home/"state"/(name+".json")
        locks.enter_context(file_lock(path.with_suffix(".lock"),exclusive=False))
        doc = json.loads(path.read_text())
        for parent in doc["inputs"]["parents"]:
            read(Path(parent["path"]).stem)
            if stamp(parent["path"]) != parent:
                raise ValueError(f"Stale {home.name}/{name}: a fitted parent changed")
        if not verified(doc):
            raise ValueError(f"Incomplete {home.name}/{name}: regenerate or restore the original output")
        if verify_genotypes:
            for src in doc["inputs"].get("sources", []):
                if Path(src["path"]).suffix in {".psam",".pgen",".pvar",".zst"} and stamp(src["path"])!=src:
                    raise ValueError("Genotype input differs from the primary fit: " + src["path"])
        docs[name] = doc
    for name in names:
        read(name)
    return docs


def work(options):
    from core2 import atomic_json, atomic_table
    from file_lock import file_lock
    from trait_context import set_outcome
    from map_control import fit_map, map_evaluation
    from predictability import count_analysis
    import pandas as pd
    base, trait = Path(options["root"]), options["trait"]
    home = base/"main"/trait
    out = base/"controls"/trait
    out.mkdir(parents=True, exist_ok=True)
    aim, seeds = options["analysis"], options["seeds"]
    maps = aim in ("all","map")
    support = aim in ("all","count")
    os.environ["BRICS_ACTIVE_TRAIT"] = trait
    with ExitStack() as locks:
        locks.enter_context(file_lock(out/".controls.lock"))
        docs = lock_stages(home, ["single.stack"]+(["abm"] if support else []), locks, maps)
        cfg = dict(docs["single.blocks"]["inputs"]["settings"])
        cfg["runtime"] = dict(plink=cfg["tools"]["plink"], rscript=cfg["tools"]["rscript"],
            threads=options["cores"], plink_memory_mb=options["plink_memory_mb"])
        os.environ["BRICS_RSCRIPT"] = cfg["runtime"]["rscript"]
        binary = set_outcome(cfg,base/"main",trait) == "binary"
        receipt = {name:signature(doc) for name,doc in docs.items()}
        code = implementation()
        token = signature(dict(state=receipt,code=code,analysis=aim,seeds=seeds))[:20]
        report = base/"cache"/"controls"/trait/token
        map_paths = []
        if not report.is_dir():
            report.parent.mkdir(exist_ok=True,parents=True)
            if maps:
                cache = signature(dict(primary=receipt["single.stack"],regions=receipt["single.blocks"],
                                       code=code))[:20]
                parent = home/"_private"/"map_refits"/cache
                # Prediction rows and model bundles never enter aggregate reports.
                parent.mkdir(exist_ok=True,parents=True)
                dispersed_paths=[]
                for dispersed,seed in [(d,s) for d in (False,True) for s in seeds]:
                    dest = parent/f"seed-{seed}"
                    if dispersed:dest=parent/f"dispersed-{seed}"
                    if not dest.exists():
                        print(f"[map] {trait} seed {seed}",flush=True)
                        with TemporaryDirectory(dir=parent, prefix=".build-") as tmp:
                            stage = Path(tmp)/"map"
                            stage.mkdir()
                            fit_map(dict(cfg,dispersed_control=dispersed),home,stage,seed)
                            stage.rename(dest)
                    (dispersed_paths if dispersed else map_paths).append(dest)
            with TemporaryDirectory(dir=report.parent, prefix=".report-") as tmp:
                stage = Path(tmp)/"tables"
                stage.mkdir()
                if maps:
                    from stability import audit_maps
                    map_evaluation(home,map_paths,seeds,stage,binary)
                    audit_maps(home,map_paths,seeds,stage,binary)
                    map_evaluation(home,dispersed_paths,seeds,stage,binary,"dispersed.paired.tsv")
                    pairs=[]
                    for seed,local,scattered in zip(seeds,map_paths,dispersed_paths):
                        map_evaluation(home,[scattered],[seed],stage,binary,"_pair.tsv",comparator=local)
                        z=pd.read_csv(stage/"_pair.tsv",sep="\t")
                        pairs.append(z[z.seed.astype(str)==str(seed)])
                    (stage/"_pair.tsv").unlink()
                    atomic_table(pd.concat(pairs,ignore_index=True).rename(columns={"native":"contiguous","control":"dispersed",
                        "native_minus_control":"contiguous_minus_dispersed"}),stage/"contiguous_vs_dispersed.tsv")
                    audits=[pd.read_csv(p/"boundary_overlap.tsv",sep="\t").assign(seed=s,trait=trait)
                            for p,s in zip(map_paths,seeds)]
                    atomic_table(pd.concat(audits,ignore_index=True),stage/"boundary_overlap.tsv")
                if support:
                    count_analysis(home,stage,trait,cfg["cohort"]["seed"],binary,map_paths=map_paths)
                atomic_json(dict(trait=trait, validation_status=cfg["cohort"]["validation_status"],
                    input_stage_signatures=receipt,code_sha256=code,analysis=aim,
                    map_seeds=seeds if maps else []),
                    stage/"provenance.json")
                stage.rename(report)
        files = sorted(p for p in report.iterdir() if p.is_file())
        expected={"provenance.json"}
        if maps:expected.update(["map.stability.tsv","map.pairs.tsv","map.thresholds.tsv","map.ensemble.tsv","map.paired.tsv","boundary_overlap.tsv","contiguous_vs_dispersed.tsv","dispersed.paired.tsv"])
        if support:expected.update(["predictability.coverage.tsv","predictability.rules.tsv","predictability.discrimination.tsv"])
        if {p.name for p in files}!=expected:raise RuntimeError(f"Invalid aggregate cache {report}")
        summary=out/"summary"
        summary.mkdir(exist_ok=True)
        old_index=out/"index.tsv"
        if old_index.is_file():
            for name in pd.read_csv(old_index,sep="\t")["filename"]:
                if Path(name).name == name and name not in expected and name.endswith(".tsv"):
                    (summary/name).unlink(missing_ok=True)
        for p in files:
            tmp=summary/(p.name+".partial")
            if not (summary/p.name).is_file() or (summary/p.name).read_bytes()!=p.read_bytes():
                shutil.copyfile(p,tmp)
                tmp.replace(summary/p.name)
        files=[summary/p.name for p in files]
        atomic_table(pd.DataFrame([dict(analysis=aim, trait=trait, filename=p.name,
                                 path=str(p.relative_to(out))) for p in files]),out/"index.tsv")
        print(f"[done] {summary}",flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["run"])
    cli.add_argument("--analysis",choices=["all","count","map"],default="all")
    cli.add_argument("--analysis-root", default=os.getenv("BRICS_ANALYSIS_ROOT"))
    cli.add_argument("--traits", default="height,ldl,t2dm")
    cli.add_argument("--map-seeds",default="104729,130363,155921",
                     help="Prespecified control partitions; all reported without selection")
    cli.add_argument("--submit", choices=["auto","local","hpc"],default="auto")
    cli.add_argument("--cores",type=int,default=20)
    cli.add_argument("--plink-memory-mb",type=int,default=8192)
    cli.add_argument("--queue",default=os.environ.get("HPC_CPU_QUEUE","33"))
    cli.add_argument("--wait",choices=["TRUE","FALSE"],default="FALSE")
    cli.add_argument("--plan-only",action="store_true")
    a = cli.parse_args()
    if not a.analysis_root or a.cores<1 or a.plink_memory_mb<640:
        cli.error("Supply a valid analysis root, positive core budget and PLINK memory >=640 MiB")
    try:
        seeds=[int(v) for v in a.map_seeds.split(",")]
    except ValueError:
        cli.error("Map seeds must be comma-separated integers")
    if a.analysis!="count" and len(seeds)<2:
        cli.error("Supply at least two control maps for the stability analysis")
    if min(seeds)<0 or len(set(seeds))!=len(seeds):
        cli.error("Specify unique nonnegative map seeds")
    from trait_context import valid_trait
    from workflow_mode import resolve_mode
    from workflow_layout import new_run_dir
    from core2 import atomic_json
    from cluster import submit, wait_jobs
    base = Path(a.analysis_root).expanduser().resolve()
    traits = [x.strip() for x in a.traits.split(",")]
    if len(set(traits))!=len(traits) or not all(valid_trait(t) for t in traits):
        cli.error("Specify unique valid trait names")
    for t in traits:
        for stage in ["single.stack"] + ([] if a.analysis=="map" else ["abm"]):
            if not (base/"main"/t/"state"/(stage+".json")).is_file():
                cli.error(f"Missing fitted stage {t}/{stage} under {base}/main")
    batch = new_run_dir(base/"controls/jobs")
    logs = base/"controls/logs"/batch.name
    logs.mkdir(parents=True,exist_ok=True)
    jobs = {}
    for trait in traits:
        opts=dict(root=str(base),trait=trait,cores=a.cores,plink_memory_mb=a.plink_memory_mb,
                  analysis=a.analysis,seeds=seeds)
        config=batch/(trait+".json")
        atomic_json(opts,config)
        name="brics.controls."+trait
        job=batch/(name+".sh")
        command=shlex.join([sys.executable,str(THIS),"worker",str(config)])
        job.write_text("#!/usr/bin/env bash\nset -euo pipefail\numask 077\n"
                       +"export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1\n"
                       +f"export WORKFLOW_CORES={a.cores}\nexec {command}\n")
        job.chmod(0o700)
        if a.plan_only:
            print(job)
        elif resolve_mode(a.submit)=="hpc":
            jobs[name]=submit(job,name,a.cores,a.queue,False,logs,
                state_dir=base/"controls/jobs/active",signature={**opts,"implementation":implementation()})
        else:
            subprocess.run([str(job)],check=True)
    if a.wait=="TRUE" and jobs:
        wait_jobs(jobs)


if __name__=="__main__":
    if sys.argv[1:2]==["worker"]:
        work(json.loads(Path(sys.argv[2]).read_text()))
    else:
        main()
