"""Discover the existing common GWAS layout and record an explicit sample-size manifest."""
from output_layout import project_path, trait_path, module_root
from pathlib import Path
from trait_context import is_binary
import numpy as np
import pandas as pd
from core2 import POPS,read_table,atomic_table,atomic_json

def find_gwas(directory,trait,pop):
    tags=[f"{trait}.{pop}"]+(["t2dm.AFA"] if (trait,pop)==("t2dm","AFR") else [])
    for tag in tags:
        for file in (Path(directory)/tag/"gwas"/f"{tag}.gz",Path(directory)/f"{tag}.gz",Path(directory)/f"{tag}.tsv.gz"):
            if file.is_file():return file.resolve()
    raise FileNotFoundError(f"No GWAS for {trait}.{pop}; setinputs.gwas_manifestexplicitly")

def sample_size(path,trait,snps,effective_n_column=None):
    from infer import gwas_chunks
    from single_gwas import header as source_header
    header=source_header(path)
    lower={c.lower().lstrip("#"):c for c in header}
    def col(*names):return next((lower[n] for n in names if n in lower),None)
    sid=col("snp","rsid","rs_id","markername","rsids","id","variant_id")
    neff=col("neff","n_eff","effective_n","n_effective")
    if effective_n_column:
        if effective_n_column not in header:
            raise ValueError(f"{path}: declared effective-N column {effective_n_column!r} is missing")
        neff=effective_n_column
    cases=col("ncase","n_case","n_cases","ncases","cases")
    controls=col("ncontrol","n_control","n_controls","nctrl","n_ctrl","ncontrols","controls")
    total=col("n","n_total","n_samples","samplesize","totaln")
    if neff:cols=[neff];rule=f"median SNP effective N (column {neff}; " + ("explicit verified mapping" if effective_n_column else "header") + ")"
    elif cases and controls:cols=[cases,controls];rule="median SNP 4/(1/Ncase+1/Ncontrol)"
    elif not is_binary(trait) and total:cols=[total];rule="median SNP N"
    else:raise ValueError(f"{path}: supply effective N or Ncase/Ncontrol for a binary GWAS, a total N column for a quantitative GWAS, or configure inference.n_gwas")
    if not sid:raise ValueError(f"{path}: automatic sample-size detection requires SNP/rsID")
    values=[]
    for chunk in gwas_chunks(path, chunksize=250000, columns=[sid,*cols]):
        chunk=chunk[chunk[sid].astype(str).str.lower().isin(snps)]
        if len(cols)==1:n=pd.to_numeric(chunk[cols[0]],errors="coerce").to_numpy(float)
        else:
            ca=pd.to_numeric(chunk[cases],errors="coerce").to_numpy(float);co=pd.to_numeric(chunk[controls],errors="coerce").to_numpy(float)
            with np.errstate(divide="ignore",invalid="ignore"):n=4/(1/ca+1/co)
            n[(ca<=0)|(co<=0)]=np.nan
        values.append(n[np.isfinite(n)&(n>0)])
    values=np.concatenate(values) if values else np.array([])
    if not len(values):raise ValueError(f"{path}: no valid sample size among reference HM3 SNPs")
    return float(np.median(values)),{"rule":rule,"snp_count":len(values),"min":float(values.min()),"max":float(values.max())}

def ensure_manifest(cfg,root,traits):
    declared=cfg["inputs"].get("gwas_manifest","auto")
    if declared and declared!="auto":return str(Path(declared).resolve())
    from driver2 import manifest_path
    root=Path(root);destination=manifest_path(cfg,root)
    from infer import select_ld_reference
    _, snpinfo, _ = select_ld_reference(cfg["inputs"]["ld_ref"], cfg["chromosomes"])
    reference=read_table(snpinfo,columns=["SNP"])
    if "SNP" not in reference:raise ValueError("LD snpinfo must declare SNP rsIDs")
    snps=set(reference.SNP)
    records=[];provenance=[]
    for trait in traits:
        for pop in cfg.get("discovery", {}).get("channels", POPS):
            path=(Path(cfg["discovery"]["channels"][pop]) if "discovery" in cfg else
                  find_gwas(cfg["inputs"]["gwas_dir"],trait,pop))
            override=cfg["inference"].get("n_gwas",{}).get(trait,{}).get(pop)
            if override:
                n=float(override);detail={"rule":"explicit configuration override"}
            else:n,detail=sample_size(path,trait,snps,cfg["inference"].get("effective_n_columns",{}).get(trait))
            if not np.isfinite(n) or n<=0:raise ValueError(f"InvalidNfor{trait}.{pop}")
            records.append({"trait":trait,"population":pop,"path":str(path),"n_gwas":n,
                "sample_overlap":cfg["inference"].get("discovery_target_overlap","unknown")})
            provenance.append({"trait":trait,"population":pop,"path":str(path),"n_gwas":n,**detail})
    atomic_table(pd.DataFrame(records),destination)
    atomic_json({"sample_size_resolution":provenance,"overlap_status":cfg["inference"].get("discovery_target_overlap","unknown"),
        "note":"GWAS-target and cross-GWAS sample overlap cannot be inferred from summary files; retain source-study documentation"},
        project_path(root, f"qc/gwas_inputs.{cfg['gwas_manifest_scope']}.json" if cfg.get("gwas_manifest_scope") else "qc/gwas_inputs.json"))
    return str(destination)
