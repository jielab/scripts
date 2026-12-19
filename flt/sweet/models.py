"""Joint education and within-drink preference models, in measured UKB participants."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

DRINKS = {"coffee": ("p20644","p20643"), "tea": ("p20735","p20734")}
TERMS = ["degree_at_tie", "preference_no_degree", "preference_degree", "interaction",
         "joint_high_vs_low"]
def load_table(path):
    d = pd.read_csv(path, sep="\t", dtype={"eid":str})
    if d.eid.isna().any() or d.eid.duplicated().any():
        raise ValueError(f"Nonunique or missing eid in {path}")
    return d.set_index("eid")
def prepare(d):
    d = d.copy()
    if not set(d.edu.dropna()).issubset({"high","middle","low"}):
        raise ValueError("Unrecognized degree coding")
    d["degree"] = d.edu.map({"high":1.0, "middle":0.0, "low":0.0})
    for drink,(u,s) in DRINKS.items():
        values = d[[u,s]]
        valid = values.isin(range(1,10)).all(axis=1)
        d[drink] = (d[u]-d[s]).where(valid)
    return d
def profile(cache, target):
    d=prepare(load_table(cache/"cohort.tsv"))
    if target is None:
        return d, "binary"
    meta=pd.read_csv(cache/"manifest.tsv",sep="\t").set_index("outcome").loc[target]
    if meta.status!="measured":
        raise ValueError("No registered cohort measure for "+target)
    observed=load_table(cache/"outcomes.tsv")[target].reindex(d.index)
    if meta.scale=="continuous":
        observed=(observed-observed.mean())/observed.std()
    d["focal"]=observed
    return d,meta.scale

def terms_for(target,scale):
    if target in (None,"edu"):
        return TERMS,"degree_unsweet_vs_nondegree_sweet"
    if scale=="continuous":
        return ["trait_per_sd_at_tie","preference_at_trait_mean","preference_at_trait_plus1sd",
                "interaction","joint_plus1sd_vs_mean"],"trait_plus1sd_unsweet_vs_mean_sweet"
    return ["case_at_tie","preference_controls","preference_cases","interaction",
            "joint_case_vs_control"],"case_unsweet_vs_control_sweet"

def adjust(d, layer):
    names = ["sex","center","inc"] + (["scan_site"] if layer=="img" else [])
    cats = pd.get_dummies(d[names].astype("string"), drop_first=True, dtype=float)
    cats.loc[d[names].isna().any(axis=1),:] = np.nan
    return pd.concat([d[["age","tdi"]],cats],axis=1)
def fit(d, cov, score, outcome, icv=None, strict=False):
    # Ratings enter as raw difference/SD, leaving zero at the meaningful tie.
    focal="focal" if "focal" in d else "degree"
    required = [score,focal,"age","tdi","sex","center","inc"]
    a = cov.to_numpy(float)
    ok = d[required].notna().all(axis=1).to_numpy() & np.isfinite(outcome) & np.isfinite(a).all(axis=1)
    if strict:
        ok &= d[score].ne(0).to_numpy()
    if icv is not None:
        ok &= np.isfinite(icv) & (icv>0)
    y = np.asarray(outcome,float)[ok]
    e = d[focal].to_numpy()[ok]; x = d[score].to_numpy()[ok]
    n=len(y)
    meta=dict(n=n, sd_preference=np.nan, sd_feature=np.nan)
    if n<100 or len(np.unique(e))<2: return meta, None, "insufficient observations or trait variation"
    sx, sy = x.std(ddof=1), y.std(ddof=1)
    meta.update(sd_preference=sx,sd_feature=sy)
    if sx<=0 or sy<=0:return meta,None,"constant measure"
    x = (x>0).astype(float) if strict else x/sx
    covariates = a[ok]
    if icv is not None: covariates=np.column_stack((covariates,icv[ok]))
    sd = covariates.std(axis=0)
    covariates = covariates[:,sd>0]
    covariates = (covariates-covariates.mean(axis=0))/sd[sd>0]
    X = np.column_stack((np.ones(n),e,x,e*x,covariates))
    # A missing reference category in a feature subset can alias indicator columns.
    # Project out a full-rank nuisance basis, retaining all focal contrasts.
    from scipy.linalg import qr
    Z=np.column_stack((X[:,0],X[:,4:]))
    _,r,ix=qr(Z,mode="economic",pivoting=True)
    rank=np.sum(abs(np.diag(r))>max(Z.shape)*np.finfo(float).eps*abs(r[0,0]))
    X=np.column_stack((X[:,1:4],Z[:,ix[:rank]]))
    rank=X.shape[1]
    if n<=rank or np.linalg.matrix_rank(X.T@X)<rank: return meta,None,"non-estimable focal design"
    bread=np.linalg.inv(X.T@X)
    Y=(y-y.mean())/sy
    b=bread@(X.T@Y)
    resid=Y-X@b
    # Four fitted combinations and a difference in slopes; predictions at +/-1 SD
    # use one common covariate profile. A tie equals the zero of the rating contrast.
    L=np.zeros((len(TERMS),rank))
    L[:,:3]=[[1,0,0],[0,1,0],[0,1,1],[0,0,1],[1,2,1]]
    if strict:
        L[-1,:3]=[1,1,1]
    eff=L@b
    influence=X@(bread@L.T)
    se=np.sqrt(n/(n-rank)*np.sum((influence*resid[:,None])**2,axis=0))
    if np.any(se<=0) or not np.isfinite(se).all(): return meta,None,"invalid standard error"
    q=stats.t.ppf(.975,n-rank)
    vals=np.column_stack((eff,se,eff-q*se,eff+q*se,2*stats.t.sf(abs(eff/se),n-rank)))
    return meta,vals,"ok"
def bh(plist):
    p=np.asarray(plist,float); out=np.full(p.shape,np.nan); ok=np.flatnonzero(np.isfinite(p))
    order=ok[np.argsort(p[ok])]; m=len(p)
    out[order]=np.minimum(1,np.minimum.accumulate((p[order]*m/np.arange(1,len(order)+1))[::-1])[::-1])
    return out
def run_layer(cache,out,layer,target=None,workers=1):
    cohort,scale=profile(cache,target)
    terms,group_term=terms_for(target,scale)
    if layer=="webq":
        w=load_table(cache/"webq.tsv")
        d=cohort.loc[cohort.index.intersection(w.index)].copy()
        w=w.loc[d.index]; labels=[("ssb_all","g/day of sugar-sweetened beverages, any valid recall","webq"),("ssb_repeat","g/day, at least two recalls","webq")]
        ys=[w["w.p26127"].where(w.enroll.ge(k)&w["w.p26127"].ge(0)).to_numpy() for k in (1,2)]
        for drink in DRINKS:
            labels.append((drink+"_sugar_dose","fraction of quantified sugar-using recalls with at least two teaspoons","dose"))
            ys.append(w[drink+"_dose"].to_numpy())
    else:
        ids=load_table(cache/f"{layer}.ids.tsv").index
        d=cohort.loc[ids].copy(); meta=pd.read_csv(cache/f"{layer}.fields.tsv",sep="\t")
        labels=list(meta[["field","label","family"]].itertuples(index=False,name=None))
        ys=np.memmap(cache/f"{layer}.bin",dtype="<f8",mode="r",shape=(len(labels),len(ids)))
    if layer=="img":
        icv=load_table(cache/"icv.tsv").reindex(d.index).icv.to_numpy()
        d=d.copy(); d.loc[d.scan_site.isna(),"age"]=np.nan
    cov=adjust(d,layer)
    def fit_feature(j):
        field, label, family = labels[j]
        result = []
        for drink in DRINKS:
            if family=="dose" and not field.startswith(drink):continue
            m,vals,status=fit(d,cov,drink,ys[j],icv if layer=="img" and family in ("WMH","Volume139") else None)
            for i,term in enumerate(terms):
                vals_i=vals[i] if vals is not None else [np.nan]*5
                result.append(dict(field=field,label=label,family=family,drink=drink,term=term,status=status,**m,
                                   **dict(zip(("beta","se","lower","upper","p"),vals_i))))
            strict_m,strict_vals,strict_status=fit(d,cov,drink,ys[j],icv if layer=="img" and family in ("WMH","Volume139") else None, strict=True)
            strict_row=strict_vals[-1] if strict_vals is not None else [np.nan]*5
            result.append(dict(field=field,label=label,family=family,drink=drink,term=group_term,status=strict_status,**strict_m,
                               **dict(zip(("beta","se","lower","upper","p"),strict_row))))
        return result

    indices = range(len(labels))
    if workers == 1:
        rows = [row for j in indices for row in fit_feature(j)]
    else:
        # All threads share the read-only assay mapping. Preserve the input field order.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            rows = [row for feature in pool.map(fit_feature, indices) for row in feature]
    result = pd.DataFrame(rows)
    if target is not None: result["outcome"]=target
    result["q"]=result.groupby("term",sort=False).p.transform(bh)
    save(result,out/f"{layer}.csv")
    if target is None and not result.status.eq("ok").any():raise ValueError(f"No estimable {layer} models")
def save(d,p):
    tmp=p.with_suffix(".partial");d.to_csv(tmp,index=False);os.replace(tmp,p)
def baseline(cache,out,target=None):
    d,scale=profile(cache,target)
    focal="focal" if target else "degree"
    rows=[]
    for drink in DRINKS:
        t=d.dropna(subset=[drink,focal])
        levels=t.groupby(focal) if scale=="binary" else [(None,t)]
        for level,g in levels:
            for name,mask in [("sweetened",g[drink]<0),("tie",g[drink]==0),("unsweetened",g[drink]>0)]:
                row=dict(drink=drink,group=name,n=int(mask.sum()),denominator=len(g),fraction=mask.mean())
                if level is not None:row["degree" if target in (None,"edu") else "case"]=int(level)
                else:row["mean_trait_z"]=g.loc[mask,focal].mean()
                if target:row["outcome"]=target
                rows.append(row)
    save(pd.DataFrame(rows),out/"groups.csv")
    complete=d[list(DRINKS)].dropna()
    if len(complete)<3:raise ValueError("Insufficient paired drink ratings")
    r=stats.spearmanr(complete.coffee,complete.tea)
    save(pd.DataFrame([dict(n=len(complete),rho=r.statistic,p=r.pvalue)]),out/"between_drinks.csv")
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("cache",type=Path);ap.add_argument("out",type=Path)
    ap.add_argument("layer",choices=["groups","img","prot","met","webq"]);ap.add_argument("--target")
    ap.add_argument("--workers",type=int,default=1)
    k=ap.parse_args()
    if k.workers < 1: ap.error("--workers must be positive")
    k.out.mkdir(parents=True,exist_ok=True)
    if k.layer=="groups":baseline(k.cache,k.out,k.target)
    else:run_layer(k.cache,k.out,k.layer,k.target,k.workers)
