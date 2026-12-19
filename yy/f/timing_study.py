"""Day-365 common-test comparison and a blinded baseline molecular profile of early cases."""
import argparse
from pathlib import Path
import json
import os
import subprocess
import tempfile
import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits

from abm import CensoringKM
from c1_protocol import _read_group_file, ensure_roster, roster_record
from file_lock import file_lock

HERE = Path(__file__).resolve().parent
HORIZON = 10.
SEED = 2026


def read_table(path):
    return pd.read_csv(path,sep="\t",dtype={"eid":str,"group":str})


def frozen_scale(x, train):
    """Estimate means/SDs on eligible training rows, in bounded column blocks."""
    keep, mu, sd = [], [], []
    for i in range(0,x.shape[1],32):
        a=np.asarray(x[:,i:i+32][train],float)
        a[~np.isfinite(a)] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            m,s=np.nanmean(a,axis=0),np.nanstd(a,axis=0)
        ok=(np.isfinite(a).sum(axis=0)>=3) & np.isfinite(s) & (s>1e-8)
        keep.extend(i+np.flatnonzero(ok)); mu.extend(m[ok]); sd.extend(s[ok])
    mat=np.empty((len(x),len(keep)),dtype=np.float32,order="C")
    for j, (k,m,s) in enumerate(zip(keep,mu,sd)):
        col=(x[:,k]-m)/s
        mat[:,j]=np.where(np.isfinite(col),np.clip(col,-8,8),0)
    return mat,np.asarray(keep,dtype=int)


def fitted(x, rows, y, weights, target, penalty_scale=100.):
    # Match mean-loss penalty across training populations of different sizes.
    weight=weights[rows]
    model=LogisticRegression(C=penalty_scale/weight.sum(),solver="lbfgs",max_iter=600,tol=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        model.fit(x[rows],y[rows],sample_weight=weight)
    return model.predict_proba(x[target])[:,1]


def auc_layout(scores):
    order=np.argsort(scores,kind="stable")
    first=np.r_[0,1+np.flatnonzero(np.diff(scores[order]))]
    return order,first


def metrics(y,w,p,order,starts):
    # Count concordant pairs, assigning half credit to tied scores.
    cases=np.add.reduceat((w*y)[order],starts)
    controls=np.add.reduceat((w*(1-y))[order],starts)
    mass=cases.sum()*controls.sum()
    auc=np.sum(cases*(controls.cumsum()-.5*controls))/mass if mass>0 else np.nan
    # The upper cap rounds to 1 in float32. Promote before clipping for the log terms.
    log_p=np.clip(np.asarray(p,dtype=np.float64),1.e-8,1.-1.e-8)
    loss=np.where(y==1,-np.log(log_p),-np.log1p(-log_p))
    p=np.clip(p,1.e-8,1-1.e-8)
    return np.array([auc,np.average((p-y)**2,weights=w),
                     np.average(loss,weights=w),
                     np.average(p-y,weights=w)])


def compare(y,w,g,broad,clean,reps,label,reference,model,seed=SEED):
    orders=[auc_layout(p) for p in (broad,clean)]
    _,idx=np.unique(g,return_inverse=True)
    blocks=idx.max()+1
    def score(weights):
        return np.array([metrics(y,weights,p,*order) for p,order in zip((broad,clean),orders)])
    before,after=score(w)
    rng=np.random.default_rng(seed)
    diffs=[]
    for _ in range(reps):
        freq=np.bincount(rng.integers(blocks,size=blocks),minlength=blocks)
        a,b=score(w*freq[idx])
        diffs.append(b-a)
    rows=[]
    for k,metric in enumerate(("AUC_IPCW","Brier_IPCW","LogLoss_IPCW","predicted_minus_observed_risk")):
        d=np.asarray(diffs)[:,k]
        keep=np.isfinite(d)
        lo,hi=np.quantile(d[keep],[.025,.975]) if keep.sum()>=max(20,reps*.8) else (np.nan,np.nan)
        rows.append(dict(analysis=label,reference=reference,model=model,metric=metric,reference_value=before[k],
                    model_value=after[k],difference=after[k]-before[k],lower=lo,upper=hi,
                    test_known_N=len(y),test_cases=int(y.sum()),test_families=blocks,valid_bootstraps=int(keep.sum())))
    return rows


def assign_profile_groups(d):
    early=d["excl.any.b+1_state"].eq("excluded_year1")
    prev=d["excl.any.b+1_state"].eq("prevalent") & d.icd_state.eq("prevalent") & d.ref_state.eq("prevalent")
    late=d["excl.any.b+1_state"].eq("incident") & d.icd_state.eq("incident") & d.ref_state.eq("incident") & d.any_first_days.le(365.25*HORIZON)
    mixed=d.any_prior & d.any_early_days.between(1,365)
    return np.select([mixed,prev,late,early & d.any_undated,
                early & d.any_early_days.le(90),early & d.any_early_days.le(180),early,
                d["excl.any.b+1_state"].eq("uncertain"),d["excl.any.b+1_state"].eq("control")],
               ["early_with_prior","prevalent_anchor","later_incident_anchor","early_with_undated",
                "early_day_1_90","early_day_91_180","early_day_181_365","uncertain_timing","control"],default="other")


def profiles(d,raw,names,train,test,private,groups=None):
    groups=assign_profile_groups(d) if groups is None else groups
    pos=groups=="prevalent_anchor"; neg=groups=="later_incident_anchor"
    fit=train & (pos|neg)
    counts=pd.crosstab(pd.Series(groups,name="profile_group"),pd.Series(np.where(test,"test","training"),name="split")).reset_index()
    out={"timing_groups":counts}
    query=test & (groups!="other")
    if min((fit&pos).sum(),(fit&neg).sum())<10 or not query.any():
        return out,"insufficient_training_anchors_or_test"
    x,sel=frozen_scale(raw,fit)
    if not x.shape[1]:
        return out,"no_estimable_biomarkers"
    weights=np.ones(len(d))
    for mask in (pos,neg):
        weights[fit&mask]=fit.sum()/(2*(fit&mask).sum())
    y=pos.astype(int)
    models={"omics":x}
    # Compare with simple clinical descriptors on the identical anchor sample.
    cv=[];used=[]
    for key in ("age","sex","drug.lipid"):
        if key=="drug.lipid" and os.getenv("LE8_TREATMENT_BASELINE_CONFIRMED","").lower() not in ("true","1","yes"): continue
        if key not in d: continue
        if key=="sex":
            s=d[key].astype("string").str.lower().map({"m":1,"male":1,"f":0,"female":0,"1":1,"0":0,"1.0":1,"0.0":0})
        else: s=pd.to_numeric(d[key],errors="coerce")
        cv.append(s.to_numpy(dtype=float,na_value=np.nan));used.append(key)
    if cv:
        z,available=frozen_scale(np.column_stack(cv),fit)
        if z.shape[1]:
            models["clinical_descriptors"]=z
            models["omics_plus_descriptors"]=np.column_stack((x,z))
    descriptors=",".join(used[i] for i in available) if cv else ""
    scores=[]; feature_rows=[]; validation=[]
    individual=d.loc[query,["eid"]].copy()
    individual["profile_group"]=groups[query]
    for label,matrix in models.items():
        p=fitted(matrix,fit,y,weights,query)
        individual[label]=p
        qg=groups[query]; anchors=(pos|neg)[query]
        if len(np.unique(y[query][anchors]))==2:
            true=y[query][anchors]; pred=p[anchors]
            validation.append(dict(model=label,clinical_variables=descriptors if label!="omics" else "",prevalent_N=int(true.sum()),later_incident_N=int((1-true).sum()),
                heldout_anchor_AUC=roc_auc_score(true,pred),prevalent_sensitivity_at_half=float((pred[true==1]>=.5).mean()),
                later_incident_specificity_at_half=float((pred[true==0]<.5).mean())))
        for g in np.unique(qg):
            ps=p[qg==g]
            scores.append(dict(model=label,profile_group=g,N=len(ps),q25=np.quantile(ps,.25),median=np.median(ps),
                               q75=np.quantile(ps,.75),fraction_above_half=float((ps>=.5).mean())))
    if "baseline_lipid_i0" in d:
        med = pd.to_numeric(d.loc[query,"baseline_lipid_i0"],errors="coerce").to_numpy()
        qg = groups[query]
        score = individual["omics"].to_numpy()
        rows = []
        for label,mask in (("nonuser",med==0),("user",med==1),("unknown",~np.isin(med,[0,1]))):
            anchors = mask & np.isin(qg,["prevalent_anchor","later_incident_anchor"])
            is_prevalent = qg[anchors]=="prevalent_anchor"
            auc = roc_auc_score(is_prevalent,score[anchors]) if len(np.unique(is_prevalent))==2 else np.nan
            for group in np.unique(qg[mask]):
                values = score[mask & (qg==group)]
                rows.append(dict(baseline_lipid_treatment=label,profile_group=group,N=len(values),
                    q25=np.quantile(values,.25),median=np.median(values),q75=np.quantile(values,.75),
                    heldout_anchor_AUC=auc,prevalent_anchor_N=int(is_prevalent.sum()),
                    later_incident_anchor_N=int((~is_prevalent).sum())))
        out["timing_medication"] = pd.DataFrame(rows)
    for j in sel:
        col=np.asarray(raw[:,j],float)
        ref=col[fit & np.isfinite(col)]; center=ref.mean(); scale=ref.std()
        for g in np.unique(groups[query]):
            values=col[query & (groups==g) & np.isfinite(col)]
            if len(values):
                feature_rows.append(dict(feature=names[j],profile_group=g,N=len(values),mean=values.mean(),median=np.median(values),
                    mean_z=(values.mean()-center)/scale))
    individual.to_csv(private,sep="\t",index=False,compression="gzip")
    out.update(timing_scores=pd.DataFrame(scores),timing_anchor_validation=pd.DataFrame(validation),
               timing_biomarkers=pd.DataFrame(feature_rows))
    return out,"estimated"


