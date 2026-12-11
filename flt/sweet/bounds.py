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
    if any(v!=187 for v in x.groupby("method").size()) or len(x)!=374:raise ValueError("Expected the complete 187-trait component panels")
    x["cog"]=-x.rg_c;x["noncog"]=-x.rg_n
    x["delta"]=x.noncog-x.cog;x["max_se"]=x.rg_se_n+x.rg_se_c
    # The SES source LDSC SE conditions on h2. Propagate all marginal SEs
    # by the triangle inequality. The same food h2 is fitted in both pairs.
    k=x.method.eq("ldsc")
    if not np.allclose(x.loc[k,"h2_exp_c"],x.loc[k,"h2_exp_n"]) or not np.allclose(x.loc[k,"h2_exp_se_c"],x.loc[k,"h2_exp_se_n"]):
        raise ValueError("Different food heritability estimates")
    heritability_error=.5*abs(x.delta)*x.h2_exp_se_c/x.h2_exp_c
    for tag in ("c","n"):
        heritability_error+=.5*abs(x["rg_"+tag])*x["h2_out_se_"+tag]/x["h2_out_"+tag]
    x.loc[k,"max_se"]+=heritability_error[k]
    x["p_bound_all"]=2*norm.sf(abs(x.delta)/x.max_se)
    x["q_bound_all187"]=x.groupby("method").p_bound_all.transform(bh)
    x=x[x.trait1.isin(["G738","G855"])].copy()
    if set(zip(x.trait1,x.method))!={(f,m) for f in ["G738","G855"] for m in ["hdl","ldsc"]}:raise ValueError("Missing focal rows")
    x["lower_bound95"]=x.delta-norm.ppf(.975)*x.max_se;x["upper_bound95"]=x.delta+norm.ppf(.975)*x.max_se
    x["p_upper"]=2*norm.sf(abs(x.delta)/x.max_se)
    x["p_upper_holm_two"]=x.groupby("method").p_upper.transform(holm)
    return x[["trait1","method","cog","rg_se_c","noncog","rg_se_n","delta","max_se","lower_bound95","upper_bound95","p_upper","p_upper_holm_two","q_bound_all187"]]
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("cog");ap.add_argument("noncog");ap.add_argument("out");a=ap.parse_args()
    evaluate(a.cog,a.noncog).to_csv(a.out,index=False)
