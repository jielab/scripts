"""Execute only manifest-selected pairs, using one isolated directory per pair."""
import csv
import os
import re
import shutil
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

def run(stage, env, invoke):
    base=Path(env["FLT_OUT"])
    registry=rows(env.get("FLT_OUTCOMES",Path(env["FLT_CONFIG"])/"panels.tsv"))
    outcome=next(r for r in registry if r["id"]==env["FLT_OUTCOME"])
    proxies={r["field"]:r for r in rows(env.get("FLT_PROXIES",Path(env["FLT_CONFIG"])/"intake-proxies.tsv"))}
    flag="cohort_selected" if stage=="pair-cohort" else "genetic_selected"
    selected=[r for r in rows(base/"screen/pairs.tsv") if r["outcome"]==outcome["id"] and r[flag]=="TRUE"]
    outcome_dir=base/"followup"/outcome["id"]
    outcome_dir.mkdir(parents=True,exist_ok=True)
    import hashlib
    shard=int(env.get("FLT_FOLLOWUP_SHARD","1"))
    shards=int(env.get("FLT_FOLLOWUP_SHARDS","1"))
    selected=[r for r in selected if int.from_bytes(hashlib.sha256(r["food"].encode()).digest()[:8],"big") % shards == shard-1]
    decisions=[]
    for row in selected:
        food=row["food"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",food):
            raise ValueError(f"Invalid GWAS identifier {food}")
        folder=outcome_dir/food
        native=folder/"03annotation/native"
        temp=Path(env["FLT_TMP"])/"pairs"/outcome["id"]/food
        for path in (folder,temp,temp/"smr-input"):
            path.mkdir(parents=True,exist_ok=True)
        proxy=proxies.get(row["field"],{})
        e=dict(env, FLT_OUT=str(folder),FLT_PAPER=str(folder),FLT_TMP=str(temp),FLT_NATIVE=str(native),
               FLT_SMR_INPUT=str(temp/"smr-input"),FLT_PLACO_DIR=str(folder/"03placo"),
               FLT_PLACO_PREFIX=f"{food}-{outcome['id']}_PLACOplus",FLT_PLACO_METHOD="PLACO+",
               FLT_PAIR_FLT=food,FLT_PAIR_BRAIN=outcome["id"],FLT_FIELD=row["field"],
               FLT_COHORT_ID=outcome["cohort"],FLT_FOOD_LABEL=row["food_label"],FLT_OUTCOME_LABEL=outcome["label"],
               FLT_OUTCOME_TYPE=outcome["type"],FLT_PROXY=proxy.get("webq",""),FLT_PROXY_LABEL=proxy.get("label",""))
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
                call("s4_1_reform_smr.R")
                call("s4_2_flt_smr.sh")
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
                e["FLT_SMR_CURRENT"]="TRUE" if (folder/"04smr/matched.tsv").exists() else "FALSE"
                for name in ("native_annotation.py","gene_evidence.R","enrichment.R","local_enrichment.py"): call(name)
            elif stage=="pair-coloc":
                call("coloc.R")
            elif stage=="pair-phewas":
                call("phewas_reference.py","--offline")
                call("s3_3_placo_phewas.R")
        decisions.append({"food":food,"status":detail})
    atomic_json(outcome_dir/((stage if shards==1 else f"{stage}-s{shard}")+".json"),{"outcome":outcome["id"],"selected":len(selected),"pairs":decisions})
