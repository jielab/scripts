"""Partial genetic correlations with educational attainment, conditional on household income."""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
from scipy.stats import norm

from item_contrasts import common_inputs

IDS = ("G738","G855","edu","income")


def calculate(s,v):
    """Compute the partial correlations and differentiate their correlation-matrix formula."""
    if s.shape != (4,4) or v.shape != (10,10):
        raise ValueError("Unexpected four-trait LDSC matrix dimensions")
    cols = ["marginal_rg", "income_rg", "edu_income_rg", "partial_rg", "se", "lower", "upper", "p", "p_holm_two"]
    result = pd.DataFrame(dict(drink=["coffee","tea"]))
    result[cols] = np.nan
    if not np.isfinite(s).all() or not np.isfinite(v).all():
        return result.assign(status="nonfinite_covariance")
    if not np.allclose(s,s.T) or not np.allclose(v,v.T):
        raise ValueError("Asymmetric LDSC covariance matrix")
    if np.linalg.eigvalsh(v).min() < -1.e-8*max(1.e-30,abs(v).max()):
        return result.assign(status="invalid_sampling_covariance")
    pairs = [(i,j) for j in range(4) for i in range(j,4)]
    def corr(i,j):
        scale = np.sqrt(s[i,i]*s[j,j]); r = s[i,j]/scale
        g = np.zeros(10)
        g[pairs.index((max(i,j),min(i,j)))] = 1/scale
        g[pairs.index((i,i))] = -r/(2*s[i,i])
        g[pairs.index((j,j))] = -r/(2*s[j,j])
        return r,g
    for i in range(2):
        ids = [i,2,3]
        h2 = s.diagonal()[ids]
        variances = [v[pairs.index((j,j)),pairs.index((j,j))] for j in ids]
        if np.any(h2<=0) or min(variances)<=0 or min(h2/np.sqrt(variances))<4:
            result.loc[i,"status"]="insufficient_heritability_precision"
            continue
        if np.linalg.eigvalsh(s[np.ix_(ids,ids)]).min()<=0:
            result.loc[i,"status"]="invalid_genetic_covariance"
            continue
        a,ga = corr(i,2); b,gb = corr(i,3); c,gc = corr(2,3)
        # The historical contrast is sweetened-minus-unsweetened. Reversing
        # it changes both of the beverage correlations and their gradients.
        a,ga,b,gb = -a,-ga,-b,-gb
        den = np.sqrt((1-b*b)*(1-c*c))
        r = (a-b*c)/den
        g = (ga-c*gb-b*gc)/den + r*(b*gb/(1-b*b) + c*gc/(1-c*c))
        variance = g@v@g
        if not np.isfinite(variance) or variance<=0:
            result.loc[i,"status"]="invalid_contrast_variance"
            continue
        se=np.sqrt(variance)
        result.loc[i,cols[:-1]]=[a,b,c,r,se,r-1.96*se,r+1.96*se,2*norm.sf(abs(r/se))]
        result.loc[i,"status"]="ok"
    order=result.p.dropna().sort_values().index
    if len(order):
        p=result.loc[order,"p"].to_numpy()*np.arange(2,2-len(order),-1)
        result.loc[order,"p_holm_two"]=np.minimum(1,np.maximum.accumulate(p))
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["common","joint"])
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    if args.mode=="common":
        common_inputs(args.source,args.output,IDS)
    else:
        s=pd.read_csv(args.source/"S.csv",index_col=0)
        if tuple(s.index)!=IDS or tuple(s.columns)!=IDS:
            raise ValueError("Incorrect trait order in income-adjusted LDSC")
        v=pd.read_csv(args.source/"V.csv",header=None)
        calculate(s.to_numpy(),v.to_numpy()).to_csv(args.output,index=False)
