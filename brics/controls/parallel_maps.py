"""Prepare missing map fits before the ordinary evidence worker evaluates them."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import json
import multiprocessing
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from run import implementation, lock_stages, signature
from file_lock import file_lock
from core2 import worker_count
from core2 import set_outcome


def fit(task):
    from map_control import fit_map
    cfg, home, dest, seed, dispersed, code = task
    if implementation() != code:
        raise RuntimeError("Map implementation changed during dispatch")
    os.environ["WORKFLOW_CORES"] = str(cfg["runtime"]["threads"])
    print("Starting", dest, flush=True)
    with TemporaryDirectory(dir=dest.parent, prefix=".build-") as tmp:
        stage = Path(tmp)/"map"
        stage.mkdir()
        fit_map(dict(cfg, dispersed_control=dispersed), home, stage, seed)
        if implementation() != code:
            raise RuntimeError("Map implementation changed during fit")
        stage.rename(dest)
    print("Published", dest, flush=True)


def main(config, check):
    options = json.loads(config.read_text())
    trait = config.stem
    base = Path(options["analysis_root"])
    home = base/"main"/trait
    seeds = options["publication"]["seeds"]
    if len(set(seeds)) != len(seeds) or len(seeds) < 3:
        raise ValueError("Need distinct seeds")
    os.environ["BRICS_ACTIVE_TRAIT"] = trait
    with ExitStack() as locks:
        if not check:
            (base/"controls"/trait).mkdir(parents=True, exist_ok=True)
            locks.enter_context(file_lock(base/"controls"/trait/".controls.lock"))
        docs = lock_stages(home, ["single.stack","abm"], locks, True)
        code = implementation()
        key = signature(dict(primary=signature(docs["single.stack"]),
                             regions=signature(docs["single.blocks"]),code=code))[:20]
        parent = home/"_private"/"map_refits"/key
        if not check:
            parent.mkdir(parents=True, exist_ok=True)
        if not parent.is_dir():
            raise RuntimeError(f"Existing map cache not found: {parent}")
        missing = []
        for dispersed in (True, False):
            for seed in seeds:
                dest = parent/(("dispersed-" if dispersed else "seed-")+str(seed))
                if not dest.exists():
                    missing.append((dest, seed, dispersed))
                elif not all((dest/name).is_file() for name in
                             ("fit.json","variant_bins.tsv.gz","predictions.tsv.gz")):
                    raise RuntimeError(f"Incomplete cache: {dest}")
        print(parent, [p.name for p,_,_ in missing], flush=True)
        if check or not missing:
            return
        slots = min(int(os.environ["LSB_DJOB_NUMPROC"]), options["run_options"]["cores"]["evidence"])
        workers = worker_count(min(slots,3),len(missing),memory_per_worker_gib=32)
        cfg = dict(docs["single.blocks"]["inputs"]["settings"])
        cfg["runtime"] = dict(plink=cfg["tools"]["plink"], rscript=cfg["tools"]["rscript"],
                              threads=slots//workers, plink_memory_mb=options["runtime"]["plink_memory_mb"])
        os.environ["BRICS_RSCRIPT"] = cfg["runtime"]["rscript"]
        set_outcome(cfg,base/"main",trait)
        print(f"Map workers={workers}, threads per fit={slots//workers}", flush=True)
        tasks = [(cfg,home,dest,seed,d,code) for dest,seed,d in missing]
        with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context("spawn")) as pool:
            list(pool.map(fit,tasks))


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:] == ["--check"])
