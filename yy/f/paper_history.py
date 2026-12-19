"""Validate an ICD-trained molecular history score against concealed baseline records."""
import re

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning

from cad_icd_first import contrast
from c1_four_groups import first_year_groups
from c1_protocol import stable_hash
from timing_study import compare, fitted, frozen_scale

# Positive list of recognizable non-lipid NMR analytes. Ratios are excluded.
NONLIPID = {"alanine","ala","glutamine","gln","glycine","gly","histidine","his","isoleucine","ile",
            "leucine","leu","valine","val","phenylalanine","phe","tyrosine","tyr","glucose","glc",
            "lactate","lac","pyruvate","pyr","citrate","cit","creatinine","crea","albumin","albuminconcentration",
            "acetate","glu","acetoacetate","acac","acetone","ace","3hydroxybutyrate","bhb","glyca","glycoproteinacetyls"}


def partitions(d,seed):
    h=d.group.map({g:stable_hash(g,seed+8417)%100 for g in d.group.unique()}).to_numpy()
    train=d.role.eq("training").to_numpy()
    return train & (h<25),train & (h>=25) & (h<35),train & (h>=35) & (h<85),train & (h>=85)


def evidence_groups(d):
    early,flags=first_year_groups(d)
    sources=d[["src_raw_gp_days","src_gp_days","src_srd_days","src_procedure_days","src_icd9_days","src_death_days"]]
    ref=d.ref_state.eq("prevalent") & d.ref_days.lt(0)
    no=flags.no_prior_any_source & ~sources.le(0).any(axis=1) & ~d.ref_state.isin(["uncertain","unavailable"])
    independent=d[["src_raw_gp_days","src_srd_days","src_icd9_days","src_procedure_days"]].lt(0).any(axis=1)
    return early.to_numpy(),no.to_numpy(),{"REF prior":ref.to_numpy(),"Raw GP prior":d.src_raw_gp_days.lt(0).to_numpy(),
            "Non-REF record":independent.to_numpy(),"REF only":(ref & ~sources.le(0).any(axis=1) & ~d.any_undated).to_numpy()}


def freeze_anchor(d,raw,seed):
    build,cal,_,_=partitions(d,seed)
    previous=(d.icd_state.eq("prevalent") & d.icd_days.lt(0) & ~d.src_icd10_undated).to_numpy()
    later=(d.icd_state.eq("incident") & d.icd_days.between(366,3652) & d.src_icd10_days.gt(365) & ~d.src_icd10_undated).to_numpy()
    fit=build & (previous|later); ref=cal & later
    info=dict(positive_train=int((fit & previous).sum()),later_train=int((fit & later).sum()),cal_later=int(ref.sum()))
    info.update(positive_train_families=d.group[fit & previous].nunique(),
                later_train_families=d.group[fit & later].nunique(),cal_later_families=d.group[ref].nunique())
    if min(info.values())<10:
        return None,np.nan,dict(info,status="insufficient independent anchor families or observations")
    x,keep=frozen_scale(raw,fit)
    if not len(keep):return None,np.nan,dict(info,status="no variable features")
    w=np.ones(len(d))
    for group in (previous,later):w[fit & group]=fit.sum()/(2*(fit & group).sum())
    try:
        score=fitted(x,fit,previous.astype(int),w,np.ones(len(d),bool))
    except ConvergenceWarning:
        return None,np.nan,dict(info,status="anchor failed to converge")
    cut=float(np.quantile(score[ref],.90))
    return score,cut,dict(info,status="estimated",features=len(keep),later_quantile=.90,cut=cut)


def history_analysis(d,raw,names,layer,seed,reps):
    score,cut,info=freeze_anchor(d,raw,seed)
    stats=[dict(panel="All analytes",**info)];summary=[];tests=[];increment=[];features=[];thresholds=[]
    early,no,records=evidence_groups(d)
    test=d.role.eq("test").to_numpy() & early
    meds=d.baseline_lipid_i0.to_numpy()
    rx=d.src_any_rx_days.lt(0).to_numpy()
    modifiers={"All":np.ones(len(d),bool),"No baseline lipid therapy":meds==0,
               "Baseline lipid therapy":meds==1,"Prior GP prescription observed":rx,
               "ICD days 1–90":d.icd_days.between(1,90).to_numpy(),
               "ICD days 91–365":d.icd_days.between(91,365).to_numpy()}
    def evaluate(label,p,c):
        for group,evidence in records.items():
            for subset,mask in modifiers.items():
                positive=test & mask & evidence
                control=test & mask & no
                if (positive & control).any():raise ValueError("Evidence groups overlap")
                take=positive|control
                estimate=contrast(p[take],positive[take],d.group[take],c,reps,seed,"AUC")
                row=dict(panel=label,comparison=group,subgroup=subset,positive_families=d.group[positive].nunique(),
                         reference_families=d.group[control].nunique(),**estimate)
                for tag,m in (("positive",positive),("reference",control)):
                    q=np.quantile(p[m],[.25,.50,.75]) if m.any() else [np.nan]*3
                    row.update({tag+"_"+s:v for s,v in zip(("q25","median","q75"),q)})
                tests.append(row)
                if group=="REF prior" and subset=="All":
                    ids=np.flatnonzero(take)
                    truth=positive[ids];flag=p[ids]>=c
                    _,family=np.unique(d.group.iloc[ids],return_inverse=True)
                    nf=family.max()+1 if len(family) else 0
                    cells=[np.bincount(family,weights=(truth==a)&(flag==b),minlength=nf)
                           for a,b in ((1,1),(1,0),(0,1),(0,0))]
                    block=np.array(cells)
                    def operating(counts):
                        tp,fn,fp,tn=counts;den=np.array([tp+fn,fp+tn,tp+fp,fn+tn])
                        return np.divide([tp,tn,tp,tn],den,out=np.full(4,np.nan),where=den>0)
                    counts=block.sum(axis=1);est=operating(counts)
                    rng=np.random.default_rng(seed)
                    draws=np.array([operating(block@np.bincount(rng.integers(nf,size=nf),minlength=nf))
                                    for _ in range(reps)]) if nf>1 else np.empty((0,4))
                    for j,metric in enumerate(("Sensitivity","Specificity","PPV","NPV")):
                        good=draws[:,j][np.isfinite(draws[:,j])]
                        ci=np.quantile(good,[.025,.975]) if len(good)>=max(20,.8*reps) else (np.nan,np.nan)
                        thresholds.append(dict(panel=label,endpoint="REF prior vs no recorded history",cut=c,metric=metric,
                            estimate=est[j],lower=ci[0],upper=ci[1],TP=int(counts[0]),FN=int(counts[1]),
                            FP=int(counts[2]),TN=int(counts[3]),families=nf,valid_bootstraps=len(good)))
        for tag,mask in {"No prior record":no,**records}.items():
            vals=p[test & mask]
            if not len(vals):continue
            h,b=np.histogram(vals,bins=np.linspace(0,1,21))
            summary.extend(dict(panel=label,group=tag,left=l,right=r,N=int(n),total=len(vals)) for l,r,n in zip(b[:-1],b[1:],h))
    if score is not None:
        evaluate("All analytes",score,cut)
        # Increment beyond verified baseline descriptors. History labels are opened only
        # in distinct development families, then both models are evaluated on identical test families.
        _,_,fit,tune=partitions(d,seed)
        age=pd.to_numeric(d.age,errors="coerce").to_numpy(float)
        sex=d.sex.astype(str).str.lower().map({"female":0,"f":0,"0":0,"0.0":0,"male":1,"m":1,"1":1,"1.0":1}).to_numpy(float)
        x=np.column_stack([age,sex,meds]); verified=np.isfinite(x).all(axis=1) & np.isin(meds,[0,1])
        label=records["REF prior"]; labeled=early & (label|no) & verified
        build=(fit|tune) & labeled; q=test & labeled
        if min((build & label).sum(),(build & no).sum(),(q & label).sum(),(q & no).sum())>=5:
            one=np.ones(len(d))
            predictions=[]
            for matrix in (x,np.column_stack([x,score])):
                mat,ok=frozen_scale(matrix,build)
                if not len(ok):break
                predictions.append(fitted(mat,build,label.astype(int),one,q))
            if len(predictions)==2:
                increment=compare(label[q].astype(int),one[q],d.group[q],*predictions,reps,
                        "first-year REF history classification","age_sex_baseline_lipid","plus_molecular_score",seed)
                for row in increment:row["metric"]=row["metric"].replace("_IPCW","")
    if layer=="met":
        norm=[re.sub(r"[^a-z0-9]","",str(s).lower()) for s in names]
        use=[j for j,s in enumerate(norm) if s in NONLIPID]
        features=[dict(feature=s,in_named_nonlipid_set=i in use) for i,s in enumerate(names)]
        if len(use)>=3:
            p,c,inf=freeze_anchor(d,raw[:,use],seed)
            stats.append(dict(panel="Named non-lipid analytes",**inf))
            if p is not None:evaluate("Named non-lipid analytes",p,c)
        else:stats.append(dict(panel="Named non-lipid analytes",status="fewer than three recognized analytes",features=len(use)))
    tables={"history_status":pd.DataFrame(stats),"history_contrasts":pd.DataFrame(tests),
            "history_distributions":pd.DataFrame(summary),"history_increment":pd.DataFrame(increment),
            "history_threshold":pd.DataFrame(thresholds),"history_feature_set":pd.DataFrame(features)}
    if layer=="met":tables["history_centres"]=center_transport(d,raw,seed,reps)
    return tables,score,cut


def center_transport(d,raw,seed,reps):
    """Train away from each group of recruitment centres, keeping outer test families sealed."""
    if "center" not in d:
        return pd.DataFrame([dict(status="assessment centre unavailable")])
    centres=d.center.astype("string").str.strip().replace("",pd.NA)
    codes=sorted(centres.dropna().unique(),key=lambda g:(stable_hash(g,seed+7429),str(g)))
    if len(codes)<3:return pd.DataFrame([dict(status="fewer than three assessment centres")])
    fold=centres.map({c:i%3 for i,c in enumerate(codes)}).fillna(-1).to_numpy(int)
    pre=(d.icd_state.eq("prevalent") & d.icd_days.lt(0) & ~d.src_icd10_undated).to_numpy()
    late=(d.icd_state.eq("incident") & d.icd_days.between(366,3652) & d.src_icd10_days.gt(365) & ~d.src_icd10_undated).to_numpy()
    early,no,hist=evidence_groups(d);out=[]
    for j in range(3):
        excluded=d.group[fold==j].unique()
        fit=d.role.eq("training").to_numpy() & (fold>=0) & ~d.group.isin(excluded).to_numpy() & (pre|late)
        pos=early & hist["REF prior"]
        query=d.role.eq("test").to_numpy() & (fold==j) & (pos|no)
        info=dict(centre_group=j+1,heldout_centres=", ".join(str(c) for c in codes[j::3]),
                  train_prevalent=int((fit&pre).sum()),train_later=int((fit&late).sum()),
                  positive_N=int((pos&query).sum()),reference_N=int((no&query).sum()))
        if min(info["train_prevalent"],info["train_later"])<10 or min(info["positive_N"],info["reference_N"])<2:
            out.append(dict(info,status="insufficient anchors or first-year contrasts"));continue
        use=fit|query
        x,cols=frozen_scale(raw[use],fit[use])
        if not len(cols):out.append(dict(info,status="no variable features"));continue
        w=np.ones(use.sum())
        for grp in (pre,late):w[(fit & grp)[use]]=fit.sum()/(2*(fit&grp).sum())
        try:p=fitted(x,fit[use],pre[use].astype(int),w,query[use])
        except ConvergenceWarning:
            out.append(dict(info,status="anchor did not converge"));continue
        row=contrast(p,pos[query],d.group[query],0.,reps,seed,"AUC")
        out.append(dict(info,**{k:v for k,v in row.items() if k not in info}))
    return pd.DataFrame(out)
