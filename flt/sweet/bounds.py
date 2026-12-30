"""LDSC/HDL NonCog minus Cog for the two drinks; arbitrary sampling covariance."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from models import bh
def holm(p):
    a=np.asarray(p,float);o=np.argsort(a);out=np.empty(len(a))
    out[o]=np.minimum(1,np.maximum.accumulate(a[o]*np.arange(len(a),0,-1)));return out
def evaluate(cog,noncog):
    c=pd.read_csv(cog);n=pd.read_csv(noncog)
    for data,label in [(c,"Cog"),(n,"NonCog")]:
        if set(data.trait2)!={label}:raise ValueError(f"Wrong input for {label}")
    x=c.merge(n,on=["trait1","method"],suffixes=("_c","_n"),validate="one_to_one")
    if len(x)!=len(c) or len(x)!=len(n) or "ldsc" not in set(x.method):
        raise ValueError("Mismatched component grids")
    for col in ("rg_c","rg_n","rg_se_c","rg_se_n"):
        if col not in x:raise ValueError("Missing component estimates")
    x["n_planned"]=x.groupby("method").trait1.transform("size")
    x["cog"]=-x.rg_c;x["noncog"]=-x.rg_n
    x["delta"]=x.noncog-x.cog;x["max_se"]=x.rg_se_n+x.rg_se_c
    # Fresh LDSC uses the full delta-method SE for each correlation, including both
    # heritabilities. The sum of the marginal SEs bounds the SE of the difference.
    x.loc[~np.isfinite(x.max_se)|(x.max_se<=0),"max_se"]=np.nan
    x["p_bound_all"]=2*norm.sf(abs(x.delta)/x.max_se)
    x["q_bound_all"]=x.groupby("method").p_bound_all.transform(lambda p: bh(p.fillna(1))).where(x.p_bound_all.notna())
    x=x[x.trait1.isin(["G738","G855"])].copy()
    if set(x.trait1)!={"G738","G855"}:raise ValueError("Missing drink contrasts")
    if not x.loc[x.method.eq("ldsc"),"delta"].notna().all():raise ValueError("Missing focal LDSC fits")
    x["lower_bound95"]=x.delta-norm.ppf(.975)*x.max_se;x["upper_bound95"]=x.delta+norm.ppf(.975)*x.max_se
    x["p_upper"]=2*norm.sf(abs(x.delta)/x.max_se)
    x["p_upper_holm_two"]=x.groupby("method").p_upper.transform(lambda p: holm(p.fillna(1))).where(x.p_upper.notna())
    return x[["trait1","method","cog","rg_se_c","noncog","rg_se_n","delta","max_se","lower_bound95","upper_bound95","p_upper","p_upper_holm_two","n_planned","q_bound_all"]]
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("cog");ap.add_argument("noncog");ap.add_argument("out");a=ap.parse_args()
    evaluate(a.cog,a.noncog).to_csv(a.out,index=False)
