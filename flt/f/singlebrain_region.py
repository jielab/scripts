"""Extract NEGR1 from published SingleBrain full nominal, major-cell association files."""
import argparse
import gzip
import json
import os
from pathlib import Path
import tempfile
import pandas as pd
import numpy as np
from scipy.stats import norm

# Positional source schema used by Posthuma Lab's published SingleBrain full-sumstats formatter.
DEFAULTS={"gene":0,"chr":2,"pos":3,"a1":4,"a2":5,"ea":6,"beta":19,"p":23}

def extract(file, output, columns):
    header=pd.read_csv(file,sep="\t",nrows=0).columns.tolist()
    if columns:
        fields=json.loads(Path(columns).read_text())
        if not DEFAULTS.keys()<=fields.keys() or not set(fields.values())<=set(header):
            raise ValueError("Column mapping must name the published gene, chr, pos, a1, a2, ea, beta, p columns and optionally se.")
    else:
        if len(header)<24 or header[0].lower()!="feature" or not any(t in header[19].lower() for t in ("beta","effect")) or not any(t in header[23].lower() for t in ("pval","p_val","p.value","p-value","pvalue","p_",".p","pmeta")):
            raise ValueError("Unrecognised release header. Inspect the printed header and supply --columns JSON. Header: "+", ".join(header))
        fields={k:header[i] for k,i in DEFAULTS.items()}
    gathered=[]
    for chunk in pd.read_csv(file,sep="\t",usecols=list(fields.values()),dtype=str,chunksize=250000):
        x=chunk.rename(columns={v:k for k,v in fields.items()})
        x=x.loc[x.gene.str.split(".").str[0].isin(["NEGR1","ENSG00000172260"])].copy()
        if x.empty:continue
        x["CHR"]=x.chr.str.replace("^chr","",regex=True)
        x["POS"]=pd.to_numeric(x.pos,errors="coerce")
        x=x[x.CHR.eq("1")].copy()
        for col in ["a1","a2","ea"]:x[col]=x[col].str.upper()
        x=x[x.a1.isin(list("ACGT")) & x.a2.isin(list("ACGT")) & x.a1.ne(x.a2) & (x.ea.eq(x.a1)|x.ea.eq(x.a2))].copy()
        x["EA"]=x.ea;x["NEA"]=np.where(x.ea.eq(x.a1),x.a2,x.a1)
        x["BETA"]=pd.to_numeric(x.beta,errors="coerce");x["P"]=pd.to_numeric(x.p,errors="coerce")
        if "se" in fields:x["SE"]=pd.to_numeric(x.se,errors="coerce")
        else:
            with np.errstate(divide="ignore",invalid="ignore"):
                x["SE"]=abs(x.BETA)/norm.isf(x.P/2)
        x=x[x.P.gt(0)&x.P.le(1)&np.isfinite(x.SE)&x.SE.gt(0)&np.isfinite(x.BETA)&x.POS.gt(0)].copy()
        gathered.append(x[["CHR","POS","EA","NEA","BETA","SE","P"]])
    if not gathered:raise ValueError("No NEGR1 rows in full nominal file")
    x=pd.concat(gathered,ignore_index=True).drop_duplicates()
    if len(x)<2:raise ValueError("Insufficient usable NEGR1 variants")
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent,delete=False,mode="w") as dest:
        x.sort_values("POS").to_csv(dest,index=False,sep="\t")
    os.replace(dest.name,output)
    output.with_suffix(".metadata.json").write_text(json.dumps(dict(source=str(file.resolve()),build="GRCh38",rows=len(x),columns=fields,standard_error="reported" if "se" in fields else "abs(beta)/abs(two-sided normal z)"),indent=2))
    print(output,len(x),"usable rows")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--columns",help="Optional JSON mapping from semantic keys to source field names")
    a=p.parse_args();extract(a.input,a.out,a.columns)
