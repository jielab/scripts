"""Day-365 common-test comparison and a blinded baseline molecular profile of early cases."""

# Timing study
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


# Held-out sensitivity analyses for recorded disease history and neighbor coverage.
def matched_evidence(data, reps, seed):
    """Within-stratum AUC, weighting strata by their number of comparable pairs."""
    early=data[data.period.eq("first_year_ICD")].copy()
    early["age_band"]=np.floor(pd.to_numeric(early.age,errors="coerce")/10)
    early=early[early.lipid_treatment.isin(["user","nonuser"])].dropna(subset=["sex","age_band","score","group"])
    out=[]
    for prior in ("raw_GP_prior","self_report_prior"):
        src=early[early.history.isin([prior,"no_prior_record_found"])].copy()
        src["case"]=src.history.eq(prior)
        groups=[]
        family,inv=np.unique(src.group,return_inverse=True)
        for _,idx in src.groupby(["age_band","sex","lipid_treatment"],observed=True).indices.items():
            sub=src.iloc[idx]
            if sub.case.nunique()!=2: continue
            ordered=np.argsort(sub.score.to_numpy(),kind="stable")
            y=sub.case.to_numpy()[ordered]
            breaks=np.r_[0,np.flatnonzero(np.diff(sub.score.to_numpy()[ordered]))+1]
            groups.append((y,inv[idx][ordered],breaks))
        def estimate(mult):
            wins=mass=0.
            for y,ids,breaks in groups:
                weights=mult[ids]
                pos=np.add.reduceat(weights*y,breaks)
                neg=np.add.reduceat(weights*(~y),breaks)
                wins+=pos@(neg.cumsum()-.5*neg)
                mass+=pos.sum()*neg.sum()
            return wins/mass if mass else np.nan
        n=len(family)
        row=dict(prior=prior,strata=len(groups),positive_total=int(src.case.sum()),
                 control_total=int((~src.case).sum()),positive_compared=sum(int(y.sum()) for y,_,_ in groups),
                 control_compared=sum(int((~y).sum()) for y,_,_ in groups),age_band_years=10)
        rng=np.random.default_rng(seed)
        if groups and n>1:
            point=estimate(np.ones(n))
            draws=[estimate(np.bincount(rng.integers(n,size=n),minlength=n)) for _ in range(reps)]
            draws=np.asarray(draws);draws=draws[np.isfinite(draws)]
            ci=np.quantile(draws,[.025,.975]) if len(draws)>=max(20,.8*reps) else (np.nan,np.nan)
            row.update(AUC=point,lower=ci[0],upper=ci[1],valid_bootstraps=len(draws),status="estimated")
        else:
            row.update(status="no_comparable_pairs")
        out.append(row)
    return pd.DataFrame(out)


def support_curve(d, gate, valid, count, test, clean, query, y, w, preds):
    """Coverage and clinical/omics/twin performance on identical cutoff-specific rosters."""
    rows=[]
    for target in (1.,.75,.50,.25):
        if not gate.any():continue
        cut=0 if target==1 else max(1,int(np.ceil(np.quantile(count[gate],1-target))))
        accepted=(count>=cut) & (valid if target<1 else True)
        all_test=test & clean
        take=accepted[query] & clean[query]
        ids=query[take]
        for (arm,model),values in preds.items():
            if arm!="clean": continue
            row=dict(target_coverage=target,cutoff=cut,model=model,total_test=int(all_test.sum()),
                     accepted_test=int((accepted & all_test).sum()),known_N=len(ids),
                     cases=int(y[ids].sum()),coverage=(accepted & all_test).sum()/max(1,all_test.sum()))
            if len(ids) and w[ids].sum()>0:
                observed=y[ids]; weight=w[ids];p=values[take]
                row.update(Brier_IPCW=np.average((p-observed)**2,weights=weight),
                           calibration_bias=np.average(p-observed,weights=weight),
                           AUC_IPCW=roc_auc_score(observed,p,sample_weight=weight) if np.unique(observed).size==2 else np.nan)
            rows.append(row)
    return pd.DataFrame(rows)


def paired_assays(scores, reps=300, seed=2026):
    """Compare ICD-trained assay scores among the same held-out people and families."""
    d=scores["prot"].merge(scores["met"],on="eid",suffixes=("_p","_m"),validate="one_to_one")
    if any(not d[k+"_p"].equals(d[k+"_m"]) for k in ("group","history","period")):
        raise ValueError("Inconsistent clinical history or family in paired assay scores")
    outputs=[]
    anchor=d.period_p.isin(["prevalent_anchor","later_ICD"])
    early=d.period_p.eq("first_year_ICD")
    for name,keep,positive in (
        ("ICD_prebaseline_vs_later",anchor,d.period_p.eq("prevalent_anchor")),
        ("early_GP_vs_no_record",early & d.history_p.isin(["raw_GP_prior","no_prior_record_found"]),d.history_p.eq("raw_GP_prior")),
        ("early_SRD_vs_no_record",early & d.history_p.isin(["self_report_prior","no_prior_record_found"]),d.history_p.eq("self_report_prior"))):
        x=d[keep];y=positive[keep].to_numpy()
        row=dict(comparison=name,positive_N=int(y.sum()),reference_N=len(y)-int(y.sum()))
        if min(row["positive_N"],row["reference_N"])<2:
            outputs.append(dict(row,status="insufficient_classes"));continue
        _,family=np.unique(x.group_p,return_inverse=True); nf=max(family)+1
        ranks=[]
        for score in (x.score_p,x.score_m):
            o=np.argsort(score.to_numpy(),kind="stable")
            ranks.append((o,np.r_[0,np.flatnonzero(np.diff(score.to_numpy()[o]))+1]))
        def estimate(m):
            pos=m[family]*y;neg=m[family]*(~y)
            if pos.sum()*neg.sum()==0:return np.array([np.nan,np.nan])
            def auc(o,starts):
                a=np.add.reduceat(pos[o],starts);b=np.add.reduceat(neg[o],starts)
                return a@(b.cumsum()-.5*b)/(a.sum()*b.sum())
            return np.array([auc(*r) for r in ranks])
        pt=estimate(np.ones(nf));rng=np.random.default_rng(seed)
        boot=np.array([estimate(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)])
        boot=boot[np.isfinite(boot).all(axis=1)]
        delta=boot[:,0]-boot[:,1]
        ci=np.quantile(delta,[.025,.975]) if len(delta)>=max(20,.8*reps) else (np.nan,np.nan)
        outputs.append(dict(row,status="estimated",prot_AUC=pt[0],met_AUC=pt[1],difference=pt[0]-pt[1],
                            lower=ci[0],upper=ci[1],valid_bootstraps=len(delta),families=nf,
                            score_spearman=x.score_p.corr(x.score_m,method="spearman")))
    return pd.DataFrame(outputs)


def selective_error(rows,y,w,families,reps,seed):
    """Equal-count policies on held-out baseline scores, before observing follow-up."""
    test=rows.role.eq("test") & rows.score_status.eq("scored")
    test &= rows[["expected_Brier","risk_only_Brier","risk_10y"]].notna().all(axis=1)
    z=rows[test]
    if not len(z):
        return pd.DataFrame([dict(status="no_joint_test_scores")])
    ids=z.index.to_numpy()
    order=[np.lexsort((z.eid.astype(str).to_numpy(),z[key].to_numpy())) for key in ("expected_Brier","risk_only_Brier")]
    _,family=np.unique(families[ids],return_inverse=True)
    nf=family.max()+1
    weight=w[ids];error=(z.risk_10y.to_numpy()-y[ids])**2
    out=[]
    for coverage in (.25,.50,.75,1.):
        k=max(1,int(np.floor(coverage*len(ids))))
        pieces=[];rs=[]
        for o in order:
            ix=o[:k]
            den=np.bincount(family[ix],weights=weight[ix],minlength=nf)
            num=np.bincount(family[ix],weights=weight[ix]*error[ix],minlength=nf)
            pieces.append((num,den))
            rs.append(num.sum()/den.sum() if den.sum() else np.nan)
        a,b=pieces
        block=np.column_stack([*a,*b])
        # Families outside both accepted rosters contribute zero to both policies.
        # Resample on their union, conditional on frozen score order and acceptance.
        block=block[(block[:,1]+block[:,3])>0]
        rng=np.random.default_rng(seed)
        draws=[]
        for _ in range(reps) if len(block)>1 else ():
            freq=np.bincount(rng.integers(len(block),size=len(block)),minlength=len(block))
            sa,wa,sb,wb=freq@block
            if wa>0 and wb>0:draws.append(sa/wa-sb/wb)
        ci=np.quantile(draws,[.025,.975]) if len(draws)>=max(20,reps*.8) else (np.nan,np.nan)
        out.append(dict(status="estimated" if np.isfinite(rs).all() else "no_known_outcomes",
                        coverage=coverage,scored_N=len(z),selected_N=k,overlap_N=len(set(order[0][:k])&set(order[1][:k])),
                        local_Brier=rs[0],risk_only_Brier=rs[1],difference=rs[0]-rs[1],
                        lower=ci[0],upper=ci[1],valid_bootstraps=len(draws)))
    return pd.DataFrame(out)
