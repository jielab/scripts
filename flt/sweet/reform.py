"""England's 1972 minimum school-leaving-age reform; intention-to-treat contrasts."""
import argparse, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from models import load_table,prepare,save
from bounds import holm
FIELDS=("34","52","1647","845")
def read_policy(ygb):
    explicit=os.environ.get("SWEET_SCHOOL_TSV")
    paths=[Path(explicit)] if explicit else [ygb/"rap/vip.tab.gz",ygb/"rap/raw/pheno.tab.gz"]
    parts=[]
    for path in paths:
        if not path.is_file():
            if explicit:raise FileNotFoundError(path)
            continue
        cols=list(pd.read_csv(path,sep="\t",nrows=0))
        mapping={}
        done=set().union(*(set(d.columns) for d in parts))
        for id in FIELDS:
            if id in done:continue
            candidates=[c for c in ("p"+id+"_i0","p"+id,"p"+id+"_i0_a0") if c in cols]
            if candidates:mapping[candidates[0]]=id
        if mapping:
            d=pd.read_csv(path,sep="\t",usecols=["eid",*mapping],dtype={"eid":str}).rename(columns=mapping).set_index("eid")
            if d.index.isna().any() or not d.index.is_unique:raise ValueError(f"Invalid eid in {path}")
            parts.append(d)
        if parts and set(FIELDS)<=set().union(*(set(d.columns) for d in parts)):break
    return pd.concat(parts,axis=1) if parts else pd.DataFrame()
def estimate(d,y,year,bw):
    # Monthly observations sit at +/-0.5 months about 1 September.
    running=(d["34"]-year)*12+d["52"]-9+.5
    ok=running.abs().lt(bw)&d[y].notna()
    g=d.loc[ok];r=running[ok].to_numpy();w=1-abs(r)/bw
    cluster,idx=np.unique(r,return_inverse=True);count=len(cluster);n=len(g)
    info=dict(outcome=y,cutoff=f"{year}-09",bandwidth=bw,n=n,birth_month_clusters=count)
    if count<24 or n<100:return dict(**info,status="insufficient data")
    post=(r>0).astype(float)
    month=pd.get_dummies(g["52"],drop_first=True,dtype=float).to_numpy()
    X=np.column_stack((np.ones(n),post,r,post*r,month))
    cross=X.T@(X*w[:,None])
    if np.linalg.matrix_rank(cross)<X.shape[1]:return dict(**info,status="non-estimable design")
    A=np.linalg.inv(cross);Y=g[y].to_numpy();coef=A@(X.T@(w*Y))
    u=w*(Y-X@coef)*(X@A[:,1]);score=np.bincount(idx,weights=u)
    se=np.sqrt(count/(count-1)*(n-1)/(n-X.shape[1])*np.dot(score,score))
    if not np.isfinite(se) or se<=0:return dict(**info,status="invalid SE")
    b=coef[1];crit=t.ppf(.975,count-1)
    return dict(**info,status="ok",beta=b,se=se,lower=b-crit*se,upper=b+crit*se,p=2*t.sf(abs(b/se),count-1))
def run(cache,ygb,out):
    a=prepare(load_table(cache/"cohort.tsv"));z=read_policy(ygb)
    if not {"34","52","1647"}<=set(z):
        save(pd.DataFrame([dict(status="birth or jurisdiction fields unavailable",available=",".join(z.columns))]),out/"reform.csv")
        return
    a=a.join(z);a=a[a["1647"].eq(1)&a["52"].isin(range(1,13))].copy()
    age=pd.to_numeric(a.get("845",pd.Series(np.nan,index=a.index)),errors="coerce")
    # University degree is taken to indicate schooling past age 15 only when
    # a credible reported leaving age is unavailable. Keep unknowns missing.
    known=age.between(5,90)
    a["stayed_to_16"]=np.where(known,(age>=16).astype(float),np.where(a.degree.eq(1),1.,np.nan))
    if "845" not in z:a["stayed_to_16"]=np.nan
    rows=[estimate(a,y,year,bw) for year,bw in [(1957,36),(1957,24),(1957,48),(1951,36),(1963,36)]
          for y in ("coffee","tea","stayed_to_16")]
    ans=pd.DataFrame(rows);ans["p_holm_primary"]=np.nan
    k=ans.cutoff.eq("1957-09") & ans.bandwidth.eq(36) & ans.outcome.isin(["coffee","tea"]) & ans.status.eq("ok")
    if sum(k)==2:ans.loc[k,"p_holm_primary"]=holm(ans.loc[k,"p"])
    save(ans,out/"reform.csv")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("cache",type=Path);p.add_argument("ygb",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();run(a.cache,a.ygb,a.out)
