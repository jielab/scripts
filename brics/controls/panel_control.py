"""Four-panel check for previously reported traits with a fifth AMR/HIS channel.
All work stays within one existing allocation. Never republish primary weights.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from copy import deepcopy
import hashlib
import json
import os
import subprocess
import sys
from core2 import atomic_json,stamp
from file_lock import file_lock
from weight_io import publication_state,primary_tag,raw_source,visible
from weights_driver import complete,signature,inference_sources
from weight_version import equivalent_code,compatible_builds

F=Path(__file__).resolve().parents[1]/"f"
PANELS=["EUR","AFR","EAS","SAS"]


def panel_generation(parent, current, env):
    """Recover only generations with identical data and inference settings."""
    env.pop("BRICS_PANEL_LEGACY_SOURCES", None)
    def location(code):
        payload=json.dumps(dict(current,code=code),sort_keys=True).encode()
        return parent/hashlib.sha256(payload).hexdigest()[:20]
    run=location(current["code"])
    if not (run/"prepared-inputs.json").is_file():
        candidates=[location(code) for code in compatible_builds(current["code"])]
        candidates=[p for p in candidates if (p/"prepared-inputs.json").is_file()]
        if candidates:
            run=max(candidates,key=lambda p:len(list(p.glob("joint/chromosomes/chr*/partition.complete.json"))))
            # The generation key binds the old build. Check the new one before
            # accepting timestamp-only Python records from that generation.
            digest=hashlib.sha256()
            approved={}
            for path in inference_sources():
                data=path.read_bytes()
                digest.update(data)
                approved[str(path.resolve())]=hashlib.sha256(data).hexdigest()
            if digest.hexdigest()!=current["code"]:
                raise ValueError("Inference source changed during planning")
            env["BRICS_PANEL_LEGACY_SOURCES"]=json.dumps(approved)
    required=os.environ.get("BRICS_PANEL_RESUME_DIR")
    if required and run.resolve()!=Path(required).resolve():
        raise ValueError(f"Expected panel checkpoint {required}, selected {run}")
    return run

def matched_sources(prior,current):
    for k in PANELS:
        if prior["source"]["channels"].get(k)!=current["source"]["channels"].get(k):
            return "different shared GWAS for "+k
    keep={str(Path(x).resolve()) for x in current["source"]["channels"].values()}
    records=lambda v:{x["path"]:x for x in v["files"] if x["path"] in keep}
    if len(records(current))!=4 or records(prior)!=records(current):return "different GWAS versions"
    if not equivalent_code(prior,current):return "different inference code"
    for k in ("genotype_dir","input_phi","chromosomes","ld_reference","rsid_map"):
        if prior.get(k)!=current.get(k):return "different "+k
    settings=lambda v:{k:x for k,x in v["inference"].items() if k not in ("panels","cs_controls","jobs","blas_threads")}
    if settings(prior)!=settings(current):return "different inference settings"
    return None


def run_control(cfg,t,batch,threads):
    base=Path(cfg["analysis_root"])
    root=base/"cache/four"
    directory=root/"weights"
    if root.is_symlink() or directory.is_symlink() or directory.resolve()==Path(cfg["weight_root"]).resolve():
        raise ValueError("The four-panel analysis requires an independent physical weight directory")
    root.mkdir(mode=0o700,exist_ok=True,parents=True)
    ignore=root/".gitignore"
    if not ignore.exists():ignore.write_text("*\n!.gitignore\n")
    marker=root/"status"/(t+".json")
    with file_lock(marker.with_suffix(".lock")):
        marker.unlink(missing_ok=True)
        prior=Path(cfg["discovery"]["path"])
        if stamp(prior)!=cfg["discovery"]["manifest_stamp"]:raise ValueError("Five-panel manifest changed")
        existing=json.loads((prior.parent/"posterior.json").read_text())["signature"]
        c=deepcopy(cfg)
        c.update(analysis_root=str(root),weight_root=str(directory),traits=[t])
        c["inputs"]["weights_dir"]=str(directory)
        c["inference"].update(cs_controls=True,panels=PANELS)
        c["single_gwas"].setdefault("population_by_trait",{})[t]="EUR"
        c["runtime"]["threads"]=threads
        cap=max(1,int(c["inference"].get("jobs",1))*int(c["inference"].get("blas_threads",1)))
        try:
            source=raw_source(c,t,"csx")
            c["discovery"]=source
            current=signature(c,t,source)
            why=matched_sources(existing,current)
        except (FileNotFoundError,ValueError) as exc:
            why=str(exc)
        if why:
            print(f"[panel control skipped] {t}: {why}",flush=True)
            atomic_json(dict(trait=t,status="skipped",reason=why,primary=stamp(prior)),marker)
            return
        env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1",
             "NUMEXPR_NUM_THREADS":"1","WORKFLOW_CORES":str(threads)}
        for name in ["BRICS_ACTIVE_TRAIT","BRICS_PUBLISHED_WEIGHTS","BRICS_OUTCOME_TYPE","BRICS_INFERENCE_PANELS"]:
            env.pop(name,None)
        live=directory/primary_tag(t,source)/"gwas"/(primary_tag(t,source)+".csx.raw")
        if not (complete(live,current) and visible(live)):
            run=panel_generation(root/"2.csx/tmp"/t,current,env)
            if (run/"weights/manifest.tsv").exists() and not complete(run/"weights",current):
                if os.environ.get("BRICS_PANEL_RESUME_DIR"):
                    raise ValueError("Incomplete publication in requested panel checkpoint")
                run=run.with_name(run.name+"-"+batch.name)
            print(f"[panel] {t} generation={run}",flush=True)
            settings=dict(c,generation=str(run),input_signature=current,replace_weights=False,
                          previous=publication_state(directory,t))
            snapshot=batch/(t+".four.weights.json")
            atomic_json(settings,snapshot)
            def infer(stage):
                subprocess.run([sys.executable,str(F/"weights_driver.py"),"worker",str(snapshot),stage],env=env,check=True)
            infer("prepare")
            with ThreadPoolExecutor(max_workers=max(1,threads//cap)) as pool:
                list(pool.map(infer,["chr"+str(k) for k in c["chromosomes"]]))
            infer("publish")
            env.pop("BRICS_PANEL_LEGACY_SOURCES",None)
        if not complete(live,current) or not visible(live):raise ValueError("Missing four-panel weights")
        # Downstream fitting uses the original predictors and population settings.
        cfg4=deepcopy(cfg)
        cfg4.update(analysis_root=str(root),weight_root=str(directory),traits=[t])
        cfg4.pop("discovery",None)
        cfg4["single_gwas"].setdefault("population_by_trait",{})[t]="EUR"
        cfg4["inputs"]["weights_dir"]=str(directory)
        snapshot=batch/(t+".four.fit.json")
        atomic_json(cfg4,snapshot)
        methods="single.stack,evidence,block.glmnet,universal.auto"
        subprocess.run([sys.executable,str(F/"brics_driver.py"),"run","--traits",t,
                        "--analysis-root",str(root),"--dir-weights",str(directory),"--config",str(snapshot),
                        "--method",methods,"--submit","local","--cores",str(threads)],env=env,check=True)
        if stamp(prior)!=cfg["discovery"]["manifest_stamp"]:raise ValueError("Five-panel release changed")
        atomic_json(dict(trait=t,status="ready",primary=stamp(prior),control=stamp(live/"manifest.tsv"),
                         cohort=stamp(root/"main"/t/"state/cohort.json")),marker)
