"""Derive locus-specific evidence from the distributed summary-statistic releases."""
from pathlib import Path
import csv
import gzip
import json
import os
import re
from phewas_reference import TISSUES, PAIR_SUFFIX
import pandas as pd
import numpy as np
from singlebrain_region import extract

VARIANT="chr1_72263459_A_G_b38"
CELLS={"OPC":"Oligodendrocyte precursor cells","AST":"Astrocytes"}

def gtex(refs,gtf,full=None):
    symbols={}
    with gzip.open(gtf,"rt") as src:
        for line in src:
            if line.startswith("#"): continue
            fields=line.rstrip().split("\t")
            if len(fields)!=9 or fields[2]!="gene":continue
            a=dict(re.findall(r'(\w+) "([^"]+)"',fields[8]))
            if a.get("gene_name") in ("NEGR1","RPL31P12"):
                symbols[a["gene_id"].split(".")[0]]=a["gene_name"]
    if not symbols:raise ValueError("Missing focal GENCODE gene annotations")
    rows=[];covered=[]
    def read(f,tissue,mode):
        covered.append((tissue,mode))
        columns=["variant_id","gene_id","slope","pval_nominal"]
        for z in pd.read_csv(f,sep="\t",usecols=columns,chunksize=200000):
            for x in z[z.variant_id.eq(VARIANT)].itertuples():
                gene=symbols.get(x.gene_id.split(".")[0])
                if not gene:continue
                if not np.isfinite(x.slope) or not 0<=x.pval_nominal<=1:raise ValueError("Invalid GTEx eQTL")
                rows.append(dict(tissue=tissue,gene=gene,variant="rs1620977",variant_id=VARIANT,
                                 effect_allele="G",other_allele="A",nes=x.slope,
                                 NES_A_vs_G=-x.slope,p=x.pval_nominal,source=mode))
    for tissue in TISSUES:
        with gzip.open(refs/(tissue+PAIR_SUFFIX), "rb") as stream:
            read(stream, tissue, "GTEx v8 significant pairs")
    if full:
        with gzip.open(full,"rb") as f:read(f,"Brain_Cortex","GTEx v8 nominal cortex")
    frame=pd.DataFrame(rows,columns=["tissue","gene","variant","variant_id","effect_allele","other_allele","nes","NES_A_vs_G","p","source"])
    return frame.drop_duplicates(["tissue","gene"],keep="last"),covered

def build(env):
    root=Path(env["FLT_OUT"])/"molecular"
    root.mkdir(exist_ok=True)
    refs=Path(env["FLT_REFERENCE_CACHE"])
    status={}
    if (refs/(TISSUES[0]+PAIR_SUFFIX)).is_file():
        result,panels=gtex(refs,refs/"gencode.gtf.gz",env.get("FLT_GTEX_CORTEX_ALL"))
        result.to_csv(root/"gtex.csv",index=False)
        status["GTEx"]=dict(panels=panels,available_pairs=len(result),nominal_cortex=env.get("FLT_GTEX_CORTEX_ALL",""),
                            interpretation="Unlisted pairs have no estimate in the searched release. Absence does not imply a null effect.")
    cells=[]
    for key,label in CELLS.items():
        raw=env.get("FLT_SINGLEBRAIN_"+key)
        if not raw:
            status[key]="full_nominal_input_unavailable"
            continue
        path=root/(key+".tsv")
        extract(Path(raw),path,env.get("FLT_SINGLEBRAIN_COLUMNS"))
        z=pd.read_csv(path,sep="\t")
        lead=z.sort_values(["P","POS"]).iloc[0]
        cells.append(dict(cell=label,gene="NEGR1",lead=f"chr1:{int(lead.POS)}",p=lead.P,variants=len(z),
                          beta=lead.BETA,se=lead.SE,EA=lead.EA,NEA=lead.NEA))
        status[key]=dict(input=str(raw),variants=len(z),statistic="minimum nominal P, not a portal q value")
    pd.DataFrame(cells,columns=["cell","gene","lead","p","variants","beta","se","EA","NEA"]).to_csv(root/"singlebrain.csv",index=False)
    (root/"coverage.json").write_text(json.dumps(status,indent=2)+"\n")
