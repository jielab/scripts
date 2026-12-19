"""Execute only manifest-selected pairs, using one isolated directory per pair."""
import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
import re
import shutil
import subprocess
from pathlib import Path
from submission_io import atomic_json

STAGES = {
    "pair-cohort": [], "pair-overlap": [], "pair-placo": [], "pair-smr": [],
    "pair-loci": ["pair-placo"], "pair-annotation": ["pair-loci","pair-smr"],
    "pair-coloc": ["pair-annotation"], "pair-phewas": ["pair-loci"],
}

def rows(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def indexed_coloc(env, foods, outcome):
    """Parallelize only the regional tabix path, never concurrent full GWAS reads."""
    if not shutil.which("tabix", path=env.get("PATH")) or not env.get("FLT_GWAS"):
        return False
    root = Path(env["FLT_GWAS"])
    exposures = Path(env.get("FLT_EXPOSURE_COMMON", root/"flt/common"))
    outcomes = Path(env.get("FLT_OUTCOME_COMMON", root/"main/common"))
    for folder, trait in [(outcomes, outcome)] + [(exposures, food) for food in foods]:
        path = folder/trait/"gwas"/(trait+".gz")
        if not path.is_file() or not any(Path(str(path)+ext).is_file() for ext in (".tbi",".csi")):
            return False
    return True

def run(stage, env, invoke):
    base=Path(env["FLT_OUT"])
    registry=rows(env.get("FLT_OUTCOMES",Path(env["FLT_CONFIG"])/"panels.tsv"))
    outcome=next(r for r in registry if r["id"]==env["FLT_OUTCOME"])
    proxies={r["field"]:r for r in rows(env.get("FLT_PROXIES",Path(env["FLT_CONFIG"])/"intake-proxies.tsv"))}
    flag="cohort_selected" if stage=="pair-cohort" else "genetic_selected"
    selected=[r for r in rows(base/"screen/pairs.tsv") if r["outcome"]==outcome["id"] and (r[flag]=="TRUE" or r.get("sweet_planned")=="TRUE")]
    outcome_dir=base/"followup"/outcome["id"]
    outcome_dir.mkdir(parents=True,exist_ok=True)
    import hashlib
    shard=int(env.get("FLT_FOLLOWUP_SHARD","1"))
    shards=int(env.get("FLT_FOLLOWUP_SHARDS","1"))
    selected=[r for r in selected if int.from_bytes(hashlib.sha256(r["food"].encode()).digest()[:8],"big") % shards == shard-1]
    cores = max(1, int(env.get("WORKFLOW_CORES", "1")))
    default_workers = 1 if stage in {"pair-overlap", "pair-placo", "pair-smr", "pair-coloc"} else min(4, cores)
    if stage == "pair-coloc" and indexed_coloc(env, [r["food"] for r in selected], outcome["id"]):
        default_workers = min(4, max(1, cores // 2))
    workers = min(len(selected) or 1, cores, max(1, int(env.get("FLT_PAIR_WORKERS", str(default_workers)))))
    threads = max(1, cores // workers)
    token = env.get("FLT_PAIR_RESUME_TOKEN", "")
    print(f"[PARALLEL] {stage}: pairs={len(selected)} workers={workers} threads_per_pair={threads} budget={cores}", flush=True)
    def process(row):
        food=row["food"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",food):
            raise ValueError(f"Invalid GWAS identifier {food}")
        folder=outcome_dir/food
        native=folder/"03annotation/native"
        temp=Path(env["FLT_TMP"])/"pairs"/outcome["id"]/food
        for path in (folder,temp,temp/"smr-input"):
            path.mkdir(parents=True,exist_ok=True)
        receipt = folder/".parallel-status"/(stage+".json")
        # SMR's per-fit fingerprint validates references, executable and GWAS on resume.
        if token and receipt.is_file() and stage != "pair-smr":
            saved = json.loads(receipt.read_text())
            if saved.get("token") == token:
                return dict(food=food, status=saved["status"], reused=True)
        proxy=proxies.get(row["field"],{})
        e=dict(env, FLT_OUT=str(folder),FLT_PAPER=str(folder),FLT_TMP=str(temp),FLT_NATIVE=str(native),
               FLT_SMR_INPUT=str(temp/"smr-input"),FLT_PLACO_DIR=str(folder/"03placo"),
               FLT_PLACO_PREFIX=f"{food}-{outcome['id']}_PLACOplus",FLT_PLACO_METHOD="PLACO+",
               FLT_PAIR_FLT=food,FLT_PAIR_BRAIN=outcome["id"],FLT_FIELD=row["field"],
               FLT_COHORT_ID=outcome["cohort"],FLT_FOOD_LABEL=row["food_label"],FLT_OUTCOME_LABEL=outcome["label"],
               FLT_OUTCOME_TYPE=outcome["type"],FLT_PROXY=proxy.get("webq",""),FLT_PROXY_LABEL=proxy.get("label",""))
        pair_tmp = temp/"runtime"/stage
        pair_tmp.mkdir(parents=True, exist_ok=True)
        e.update(WORKFLOW_CORES=str(threads), R_DATATABLE_NUM_THREADS=str(threads),
                 OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                 VROOM_THREADS=str(threads), TMPDIR=str(pair_tmp), VROOM_TEMP_PATH=str(pair_tmp),
                 FLT_PAIR_LOG=str(folder/"parallel-logs"/stage))
        def call(name,*args):
            invoke(name,e,*args)
        detail="complete"
        if stage=="pair-cohort":
            call("cohort_profiles.R")
            if outcome["cohort"]: call("cox_sensitivity.R")
            for name in ("s1_2_intake_spearman.R","s1_3_otherphe_lm.R","s1_4_protein.R","s1_5_mri_lm.R"):
                call(name)
        elif stage=="pair-placo":
            call("s3_2_placo.R")
        elif stage=="pair-smr":
            if e["FLT_SMR_TISSUES"] and shutil.which(e["FLT_SMR"]):
                call("smr_prepare.py")
                try:
                    call("s4_2_flt_smr.sh")
                except subprocess.CalledProcessError as exc:
                    if exc.returncode != 42:
                        raise
                    detail = "skipped_SMR_allele_frequency_QC_failed"
                    qc = folder/"04smr"/"qc-failed.json"
                    atomic_json(qc, {"status": "skipped", "reason": detail,
                        "food": food, "outcome": outcome["id"],
                        "diff_freq": 0.20, "diff_freq_prop": 0.05,
                        "logs": str(folder/"04smr"/"logs")})
                    # Do not reuse evidence from a previous successful attempt.
                    for name in ("matched.tsv", "probe-tests.tsv", "tissues.txt"):
                        stale = folder/"04smr"/name
                        if stale.exists():
                            stale.replace(stale.with_name(name+".before-qc-failure"))
                    print(f"[SKIPPED] SMR {food}/{outcome['id']}: frequency QC failed; {qc}", flush=True)
                else:
                    (folder/"04smr"/"qc-failed.json").unlink(missing_ok=True)
                    panel_rows = rows(folder/"04smr"/"panel-status.tsv")
                    if any(row["Status"] != "completed" for row in panel_rows):
                        detail = "partial_SMR_frequency_QC"
            else: detail="no_available_SMR_panel_or_executable"
        elif stage=="pair-overlap":
            protocol=outcome.get("overlap_protocol","")
            if protocol in {"EA4","MRlap"} and outcome["type"]=="continuous":
                call("education_overlap.R")
            else: detail="no_configured_overlap_protocol"
            independent=outcome.get("independent_key","").strip()
            if independent:
                if independent==f"brain/{outcome['id']}": raise ValueError("Independent replication requires a different GWAS")
                e["FLT_INDEPENDENT_KEY"]=independent
                call("independent_mr.R")
                detail="complete"
        else:
            summary=rows(folder/"03placo"/(e["FLT_PLACO_PREFIX"]+"_summary.tsv"))
            if int(summary[0]["n_hits"])==0:
                detail="no_PLACO_hits"
            elif stage=="pair-loci":
                call("native_loci.py")
            elif not (native/"leadSNPs.txt").is_file():
                if not (native/"no-reference-leads.txt").exists(): raise FileNotFoundError(native/"leadSNPs.txt")
                detail="no_reference_leads"
            elif stage=="pair-annotation":
                e["FLT_SMR_CURRENT"]="TRUE" if (folder/"04smr/matched.tsv").exists() and not (folder/"04smr/qc-failed.json").exists() else "FALSE"
                for name in ("native_annotation.py","gene_evidence.R","enrichment.R","local_enrichment.py"): call(name)
            elif stage=="pair-coloc":
                call("coloc.R")
            elif stage=="pair-phewas":
                call("phewas_reference.py")
                call("s3_3_placo_phewas.R")
        if token:
            receipt.parent.mkdir(parents=True, exist_ok=True)
            atomic_json(receipt, dict(token=token, status=detail))
        return dict(food=food, status=detail, reused=False)
    decisions=[]
    started=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(process,row): row["food"] for row in selected}
        try:
            for future in as_completed(futures):
                decision=future.result()
                decisions.append(decision)
                print(f"[PROGRESS] {stage} {len(decisions)}/{len(selected)} {decision['food']} {decision['status']} reused={decision['reused']} elapsed={time.monotonic()-started:.1f}s", flush=True)
        except BaseException:
            for future in futures: future.cancel()
            raise
    order={row["food"]: i for i,row in enumerate(selected)}
    decisions.sort(key=lambda row: order[row["food"]])
    atomic_json(outcome_dir/((stage if shards==1 else f"{stage}-s{shard}")+".json"),{"outcome":outcome["id"],"selected":len(selected),"pairs":decisions})
