"""Held-out performance, paired family contrasts and calibration curves."""
import json

import re

from pathlib import Path

import numpy as np

import pandas as pd

from sklearn.metrics import precision_recall_curve,roc_curve

from core2 import aligned,atomic_json,atomic_table,check_roles,read_table,stamp

from evaluate2 import FrozenDiscrimination,boolean_mask,interval,metrics

from file_lock import file_lock

from output_layout import project_path,trait_path

from methods import published

def bootstrap(y,p,refs,groups,binary,reps,seed):
    """One family resample for each candidate and its references, including ties in ranking."""
    _,ix=np.unique(groups,return_inverse=True)
    ng=int(ix.max())+1
    counts=np.bincount(ix)
    ys=np.bincount(ix,weights=y);sq=np.bincount(ix,weights=y*y)
    diffs=np.array([np.bincount(ix,weights=(p-y)**2-(r-y)**2) for r in refs])
    ranks=[FrozenDiscrimination(y,p),*[FrozenDiscrimination(y,r) for r in refs]] if binary else []
    def draw(w):
        n=w@counts
        delta=diffs@w/n
        if not binary:
            var=w@sq/n-(w@ys/n)**2
            return np.column_stack([delta,-delta/var if var>0 else np.full(len(refs),np.nan)])
        scores=np.array([r.scores(w[ix]) for r in ranks])
        return np.column_stack([delta,scores[0]-scores[1:]])
    point=draw(np.ones(ng))
    rng=np.random.default_rng(seed)
    b=np.empty((reps,*point.shape));b[:]=np.nan
    if ng>=2:
        for i in range(reps):b[i]=draw(np.bincount(rng.integers(0,ng,ng),minlength=ng))
    return point,b

def curve_points(y,p,cal,classification,probability):
    """Calibration-set score deciles, test histograms, and full-score ROC / PR."""
    curves=[]
    def add(kind,x,z,n=None,observed=None):
        curves.append(dict(curve=kind,x=float(x),y=float(z),n=n,observed=observed))
    edges=np.unique(np.quantile(cal,np.arange(.1,1,.1)))
    bins=np.searchsorted(edges,p,side="right")
    for k in np.unique(bins):
        ok=bins==k;n=int(ok.sum());obs=float(y[ok].mean());avg=float(p[ok].mean())
        add("outcome by score bin",k+1,obs,n,avg)
        if probability or not classification:add("calibration",avg,obs,n)
    lo,hi=np.min(p),np.max(p)
    if hi<=lo:hi=lo+1e-8
    breaks=np.linspace(lo,hi,41)
    for label,mask in ([("case",y==1),("control",y==0)] if classification else [("all",np.ones(len(y),bool))]):
        ns,_=np.histogram(p[mask],bins=breaks)
        for x,n in zip((breaks[:-1]+breaks[1:])/2,ns):
            add("score distribution · "+label,x,n/max(1,mask.sum()),int(n))
    if classification and len(np.unique(y))==2:
        fpr,tpr,_=roc_curve(y,p);pr,rec,_=precision_recall_curve(y,p)
        for kind,x,z in (("ROC",fpr,tpr),("precision–recall",rec,pr)):
            for i in np.unique(np.linspace(0,len(x)-1,min(180,len(x)),dtype=int)):add(kind,x[i],z[i])
    return curves

def evaluate_method(t,name,y,p,cal,cohort,calpop,refs,cov,cfg):
    perf=[];pairs=[];curves=[]
    observed=np.isfinite(y)
    for anc in ["ALL",*sorted(cohort.ancestry.unique())]:
        mask=observed.copy()
        if anc!="ALL":mask &= cohort.ancestry.eq(anc).to_numpy()
        if not mask.any():continue
        pc=cal if anc=="ALL" else cal[calpop==anc]
        group=cohort.group_id.to_numpy()[mask];yy=y[mask];pp=p[mask]
        for endpoint in [t]:
            from trait_context import is_binary
            bi=is_binary(t)
            high=endpoint=="ldl.high"
            target=(yy>=cfg["evaluation"].get("ldl_threshold",4.9)).astype(float) if high else yy
            base=dict(trait=t,endpoint=endpoint,ancestry=anc,method=name)
            if high:
                scores=FrozenDiscrimination(target,pp).scores(np.ones(len(pp)))
                row=dict(auroc=scores[0],auprc=scores[1],n_cases=int(target.sum()),event_fraction=target.mean())
            else:row=metrics(target,pp,bi,fit_calibration=True,covariate=cov[mask] if cov is not None else None)
            perf.append(dict(**base,**{**row,"n":len(yy),"families":len(np.unique(group))}))
            others=[k for k in refs if k!=name]
            if others:
                reps=cfg["evaluation"]["bootstrap"];seed=cfg["cohort"]["seed"]
                # A high-LDL ranking score is in mmol/L. Its MSE against a 0/1 label has no interpretation.
                pt,bs=bootstrap(target,pp,[refs[k][mask] for k in others],group,bi,reps,seed)
                labels=("Brier","AUROC","AP") if bi else ("MSE","predictive_R2")
                for j,ref in enumerate(others):
                    for k,label in enumerate(labels):
                        if high and k==0:continue
                        low,up,n,status=interval(bs[:,j,k],reps)
                        pairs.append(dict(**base,reference=ref,metric=label,difference=pt[j,k],
                                          ci_low=low,ci_high=up,valid_draws=n,ci_status=status))
            if len(pc):
                curves.extend(dict(**base,**r) for r in curve_points(target,pp,pc,bi,bi and not high))
    return [pd.DataFrame(x) for x in (perf,pairs,curves)]

def read_scores(path,cols,ids):
    # Read numeric scores directly, keeping the participant IDs as strings.
    d=pd.read_csv(path,sep="\t",usecols=["id",*cols],dtype={"id":str})
    if d.id.isna().any() or d.id.duplicated().any():raise ValueError("Invalid prediction IDs: "+str(path))
    d=d.set_index("id").reindex(ids)
    if not np.isfinite(d.to_numpy(float)).all():raise ValueError("Incomplete CALIBRATION/TEST predictions: "+str(path))
    return d
