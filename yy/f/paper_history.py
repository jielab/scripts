"""Validate an ICD-trained molecular history score against concealed baseline records."""

# Baseline biomarker scores in people with first recorded ICD-10 diagnosis on days 1–365.
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from c1_protocol import stable_hash
from timing_study import fitted, frozen_scale

OTHER = ("gp","srd","icd9","procedure","ref","death")
NO_PRIOR = "no_prior_record_found"


def other_history(d):
    dated=d[["src_"+s+"_days" for s in OTHER]]
    raw_gp=d.src_raw_gp_days.lt(0)
    pre=dated.lt(0).any(axis=1)
    same_day=dated.eq(0).any(axis=1)
    group=np.select([raw_gp,d.src_gp_days.lt(0),d.src_icd9_days.lt(0),d.src_procedure_days.lt(0),
                     d.src_srd_days.lt(0),d.src_ref_days.lt(0),pre,same_day,d.any_undated],
                    ["raw_GP_prior","GP_cache_or_other_definition_prior","ICD9_prior","procedure_prior",
                     "self_report_prior","REF_prior","other_prior","day_zero_only","unresolved_timing"],default=NO_PRIOR)
    return group


def contrast(score,label,group,cut,reps,seed,method):
    """Conditional family bootstrap on disjoint test groups; threshold and fit stay frozen."""
    group=np.asarray(group);label=np.asarray(label,bool);score=np.asarray(score,float)
    n1=int(label.sum());n0=len(label)-n1
    unique,inv=np.unique(group,return_inverse=True); n=len(unique)
    row=dict(estimator=method,positive_N=n1,reference_N=n0,families=n)
    if min(n0,n1)<2 or n<2:return dict(row,status="insufficient_test_groups")
    if min(np.unique(group[label]).size,np.unique(group[~label]).size)<2:
        return dict(row,status="insufficient_independent_test_families")
    high=(score>=cut).astype(float)
    order=np.argsort(score,kind="stable")
    start=np.r_[0,np.flatnonzero(np.diff(score[order]))+1]
    def est(w):
        a=w*label;b=w*(~label)
        if min(a.sum(),b.sum())==0:return np.nan
        if method=="fraction_above_cut_difference":
            return a@high/a.sum()-b@high/b.sum()
        pos=np.add.reduceat(a[order],start);neg=np.add.reduceat(b[order],start)
        return pos@(np.cumsum(neg)-.5*neg)/(a.sum()*b.sum())
    rng=np.random.default_rng(seed);boot=[]
    for _ in range(reps):
        mult=np.bincount(rng.integers(n,size=n),minlength=n)
        boot.append(est(mult[inv]))
    boot=np.asarray(boot);boot=boot[np.isfinite(boot)]
    lo,hi=np.quantile(boot,[.025,.975]) if len(boot)>=max(20,reps*.8) else (np.nan,np.nan)
    return dict(row,status="estimated",estimate=est(np.ones(len(score))),lower=lo,upper=hi,valid_bootstraps=len(boot))


def analyze_icd_first(d,raw,train,test,folder,reps,seed):
    required={"src_icd10_days","src_icd10_undated","src_raw_gp_days","any_early_sources",
              *("src_"+s+"_days" for s in OTHER)}
    if not required<=set(d):raise ValueError("Source dates missing. Run the updated AOD preparation with the C1 workflow.")
    canonical=d.icd_state.eq("incident") & d.icd_days.between(1,365)
    conflict=d.src_icd10_days.le(0)
    invalid=d.src_icd10_undated
    early=(canonical & ~conflict & ~invalid).to_numpy()
    # Anchors use ICD-10 alone. Other sources remain concealed until scores and cut are fixed.
    prev=(d.icd_state.eq("prevalent") & d.icd_days.lt(-365) & ~invalid).to_numpy()
    late=(d.icd_state.eq("incident") & d.icd_days.between(366,3652) & d.src_icd10_days.gt(365) & ~invalid).to_numpy()
    cal_family=d.group.map({g:stable_hash(g,seed+711)%5==0 for g in d.group.unique()}).to_numpy()
    build=train & ~cal_family & (prev|late); cal=train & cal_family & late
    history=other_history(d)
    old=(test & d["any.source.b+1"].eq(True) & d.any_prior).to_numpy()
    old_audit=pd.DataFrame({"saved_ICD_first":np.select([canonical,d.icd_state.eq("prevalent"),d.icd_state.eq("incident")],
                             ["days_1_365","baseline_or_earlier","after_year_one"],default="other"),
                            "ICD_any_version_prior_or_day0":conflict,"first_year_sources":d.any_early_sources.fillna(""),
                            "other_history":history}).loc[old]
    result={"icd_source_year_overlap":old_audit.value_counts().rename("N").reset_index()}
    flows=[]
    for name,mask in (("analysis_cohort",np.ones(len(d),bool)),("heldout_test",test)):
        for stage,rows in (("all_assayed",mask),("canonical_first_ICD_days_1_365",mask & canonical),
                           ("earlier_or_day0_ICD_version",mask & canonical & conflict),
                           ("unresolved_ICD_no_dated_conflict",mask & canonical & ~conflict & invalid),
                           ("eligible_first_ICD",mask & early)):
            flows.append(dict(split=name,stage=stage,N=int(rows.sum())))
    result["icd_entry_flow"]=pd.DataFrame(flows)
    query=test & (prev|late|early)
    primary=test & early
    signatures=pd.DataFrame({s+"_pre":d["src_"+s+"_days"].lt(0) for s in ("raw_gp",*OTHER)})
    signatures["any_day0"]=d[["src_"+s+"_days" for s in OTHER]].eq(0).any(axis=1)
    signatures["any_undated"]=d.any_undated
    result["icd_prior_sources"]=signatures.loc[primary].value_counts().rename("N").reset_index()
    summary=dict(build_prevalent_N=int((build & prev).sum()),build_later_N=int((build & late).sum()),
                 threshold_later_N=int(cal.sum()),eligible_test_N=int(primary.sum()))
    def status(msg,**fields):
        result["icd_score_status"]=pd.DataFrame([dict(summary,status=msg,**fields)])
        return result
    if min((build & prev).sum(),(build & late).sum(),cal.sum())<10 or not query.any():
        return status("insufficient_independent_ICD_anchors_or_test")
    z,features=frozen_scale(raw,build)
    if not z.shape[1]:return status("no_estimable_biomarkers")
    weights=np.ones(len(d))
    for cls in (prev,late):
        weights[build & cls]=build.sum()/(2*(build & cls).sum())
    score=np.full(len(d),np.nan);predict=cal|query
    score[predict]=fitted(z,build,prev.astype(int),weights,predict)
    cut=float(np.quantile(score[cal],.90))
    # No outcome-record fields enter this classifier or the training-family cutoff.
    period=np.select([prev,early,late],["prevalent_anchor","first_year_ICD","later_ICD"],default="other")
    s=d.loc[query,["eid","group","icd_days"]].assign(period=period[query],history=history[query],
                  score=score[query],above_cut=score[query]>=cut)
    meds=pd.to_numeric(d.get("baseline_lipid_i0",pd.Series(np.nan,index=d.index)),errors="coerce")
    s["lipid_treatment"]=np.select([meds[query].eq(0),meds[query].eq(1)],["nonuser","user"],default="unknown")
    s.to_csv(folder/"icd_first.tsv.gz",sep="\t",index=False,compression="gzip")
    anchors=s.period.isin(["prevalent_anchor","later_ICD"])
    y=s.period[anchors].eq("prevalent_anchor")
    anchor_auc=roc_auc_score(y,s.score[anchors]) if y.nunique()==2 else np.nan
    rows=[];tests=[]
    for med,data in [("all",s),*list(s.groupby("lipid_treatment"))]:
        for (period_name,hist),v in data.groupby(["period","history"]):
            rows.append(dict(period=period_name,history=hist,baseline_lipid=med,N=len(v),high_N=int(v.above_cut.sum()),
                     fraction_high=v.above_cut.mean(),q25=v.score.quantile(.25),median=v.score.median(),q75=v.score.quantile(.75)))
        e=data.period.eq("first_year_ICD"); no=data.history.eq(NO_PRIOR)
        positive=e & data.history.eq("raw_GP_prior")
        for label,yes,ref,method in (
             ("early_no_record_vs_later_no_record",e & no,data.period.eq("later_ICD") & no,"fraction_above_cut_difference"),
             ("raw_GP_prior_vs_no_record_within_early_ICD",positive,e & no,"record_evidence_AUC")):
            use=yes|ref;part=data[use]
            tests.append(dict(comparison=label,baseline_lipid=med,
                 **contrast(part.score,yes[use],part.group,cut,reps,seed,method)))
    from timing_study import matched_evidence
    covariates=d.loc[query,["age","sex"]].copy()
    result["stratified_record_auc"]=matched_evidence(s.join(covariates),reps,seed)
    result["icd_first_scores"]=pd.DataFrame(rows)
    result["icd_first_tests"]=pd.DataFrame(tests)
    return status("estimated",cut=cut,threshold_percentile=90,features=len(features),heldout_anchor_AUC=anchor_auc)


# ICD-10 first-year cases classified by other sources of pre-baseline records.
from scipy.stats import t
from sklearn.exceptions import ConvergenceWarning

GROUPS = ("no_prior_any_source","REF_prior","GP_prior","SRD_prior")


def first_year_groups(d):
    canonical = d.icd_state.eq("incident") & d.icd_days.between(1,365)
    earlier_icd = d.src_icd10_days.le(0)
    eligible = canonical & ~earlier_icd & ~d.src_icd10_undated
    flags = pd.DataFrame({
        GROUPS[0]: d.any_first_days.gt(0) & ~d.any_undated & ~d.ref_days.le(0) & ~d.src_procedure_days.le(0),
        GROUPS[1]: d.ref_days.lt(0),
        GROUPS[2]: d.src_gp_days.lt(0),
        GROUPS[3]: d.src_srd_days.lt(0)
    },index=d.index) & eligible.to_numpy()[:,None]
    return eligible, flags


def feature_profiles(d,raw,names,flags):
    """Use measured values. Cluster the difference in group means by frozen family."""
    sel=flags.any(axis=1).to_numpy()
    if not sel.any():return pd.DataFrame()
    x=raw[sel]
    masks=flags.loc[sel].to_numpy()
    fam=pd.factorize(d.group[sel],sort=False)[0]; nf=fam.max()+1
    rows=[]
    for j,name in enumerate(names):
        v=np.asarray(x[:,j],float)
        summaries=[];influence=[];families=[]
        for g,col in enumerate(GROUPS):
            mask=masks[:,g] & np.isfinite(v)
            obs=v[mask]; n=len(obs); ids=fam[mask]
            mean=obs.mean() if n else np.nan
            sd=obs.std(ddof=1) if n>1 else np.nan
            quant=np.quantile(obs,[.25,.5,.75]) if n else (np.nan,)*3
            summaries.append(dict(group=col,feature=name,N=n,mean=mean,SD=sd,q25=quant[0],median=quant[1],q75=quant[2]))
            influence.append(np.bincount(ids,weights=(obs-mean)/max(n,1),minlength=nf))
            families.append(np.bincount(ids,minlength=nf)>0)
        ref=summaries[0]
        for g,row in enumerate(summaries):
            row["mean_z_vs_no_prior"]=(row["mean"]-ref["mean"])/ref["SD"] if ref["SD"]>0 else np.nan
            row["group_families"]=int(families[g].sum())
            row["reference_families"]=int(families[0].sum())
            row["inference_status"]="reference" if g==0 else "fewer_than_20_families_in_either_arm"
            if g and min(row["N"],ref["N"])>=2:
                row["mean_difference"]=row["mean"]-ref["mean"]
                row["families"]=int((families[0]|families[g]).sum())
                small_arm=min(row["group_families"],row["reference_families"])
                if small_arm>=20:
                    k=row["families"]
                    se=np.sqrt(k/(k-1)*np.square(influence[g]-influence[0]).sum())
                    row["inference_status"]="zero_standard_error"
                    if se>0:
                        diff=row["mean_difference"]
                        ci=t.ppf(.975,small_arm-1)*se
                        row.update(inference_status="estimated",lower=diff-ci,upper=diff+ci,
                                   p=2*t.sf(abs(diff/se),small_arm-1))
            rows.append(row)
    df=pd.DataFrame(rows)
    df["FDR"]=np.nan
    if "p" in df:
        p=df.p.dropna().sort_values(); n=len(p)
        df.loc[p.index,"FDR"]=np.minimum(1,np.minimum.accumulate((p.to_numpy()*n/np.arange(1,n+1))[::-1])[::-1])
    return df


def four_groups(d,raw,names,train,test,folder,reps,seed):
    eligible,flags=first_year_groups(d)
    # Use strict pre-baseline evidence. Day-zero and unresolved-only records cannot enter group one.
    entered=eligible.to_numpy()
    combos=flags.astype(int).assign(eligible=entered)
    coverage=[]
    for split,subset in (("all_assayed",np.ones(len(d),bool)),("outer_test",test)):
        group_rows=(d.icd_state.eq("incident") & d.icd_days.between(1,365)).to_numpy() & subset
        for k,mask in (("canonical_ICD_days_1_365",group_rows),("same_source_earlier_or_day_zero",group_rows & d.src_icd10_days.le(0)),
                       ("undated_ICD_only_exclusion",group_rows & d.src_icd10_days.gt(0) & d.src_icd10_undated),
                       ("eligible",entered & subset),("distinct_in_four_groups",subset & flags.any(axis=1)),
                       ("overlap_two_or_three_prior_sources",subset & flags.sum(axis=1).gt(1)),
                       ("other_only_day_zero_or_unresolved",subset & entered & ~flags.any(axis=1))):
            coverage.append(dict(split=split,stage=k,N=int(mask.sum())))
    overlap=combos.loc[eligible,list(GROUPS)].value_counts().rename("N").reset_index()
    groups=pd.DataFrame(dict(group=GROUPS,N_all_assayed=flags.sum().to_numpy(),
                             N_outer_test=flags.loc[test].sum().to_numpy()))
    result={"four_groups":groups,"four_flow":pd.DataFrame(coverage),"four_overlap":overlap,
            "four_features":feature_profiles(d,raw,names,flags)}
    # Keep the target cases out of both sides of the training contrast.
    prev=(d.icd_state.eq("prevalent") & d.icd_days.lt(0) & ~d.src_icd10_undated).to_numpy()
    late=(d.icd_state.eq("incident") & d.icd_days.between(366,3652) &
          d.src_icd10_days.gt(365) & ~d.src_icd10_undated).to_numpy()
    fit=train & (prev|late); query=test & (entered|prev|late)
    counts=dict(train_prevalent=int((train & prev).sum()),train_later=int((train & late).sum()),
                test_prevalent=int((test & prev).sum()),test_later=int((test & late).sum()))
    def finish(status,**extra):
        result["four_anchors"]=pd.DataFrame([dict(status=status,**counts,**extra)])
        return result
    if min(counts["train_prevalent"],counts["train_later"])<10 or not query.any():
        return finish("insufficient_anchors_or_test")
    # Scaling and fitting need only anchor training and requested test rows.
    subset=np.flatnonzero(fit|query)
    x,keep=frozen_scale(raw[subset],fit[subset])
    if not len(keep):return finish("no_estimable_features")
    weights=np.ones(len(d))
    for label in (prev,late):weights[fit & label]=fit.sum()/(2*(fit & label).sum())
    score=np.full(len(d),np.nan)
    try:
        score[query]=fitted(x,fit[subset],prev[subset].astype(int),weights[subset],query[subset])
    except ConvergenceWarning:
        return finish("anchor_ridge_did_not_converge",features=len(keep))
    local=d.loc[query,["eid","group"]].rename(columns={"group":"family"}).join(flags.loc[query])
    local["anchor_or_query"]=np.select([prev[query],late[query]],["prevalent_anchor","later_anchor"],default="first_year")
    local["similarity_score"]=score[query]
    local.to_csv(folder/"four_scores.tsv.gz",sep="\t",index=False,compression="gzip")
    stats=[]
    for j,name in enumerate(GROUPS):
        mask=flags[name].to_numpy() & test; p=score[mask]
        row=dict(group=name,score_q25=np.nan,score_median=np.nan,score_q75=np.nan)
        if len(p):row["score_q25"],row["score_median"],row["score_q75"]=np.quantile(p,[.25,.5,.75])
        if j:
            ix=mask|(test & flags[GROUPS[0]].to_numpy())
            est=contrast(score[ix],mask[ix],d.group[ix],0.,reps,seed,"AUC")
            row.update(AUC_vs_no_prior=est.get("estimate"),AUC_lower=est.get("lower"),AUC_upper=est.get("upper"),
                       AUC_status=est["status"])
        stats.append(row)
    result["four_groups"]=groups.merge(pd.DataFrame(stats),on="group",validate="one_to_one")
    ix=test & (prev|late)
    test_auc=contrast(score[ix],prev[ix],d.group[ix],0.,reps,seed,"AUC")
    anchor_scores={}
    for label,mask in (("prevalent",prev),("later",late)):
        values=score[test & mask]
        if len(values):
            for key,value in zip(("q25","median","q75"),np.quantile(values,[.25,.5,.75])):
                anchor_scores[label+"_"+key]=value
    return finish("estimated",**anchor_scores,features=len(keep),anchor_AUC=test_auc.get("estimate"),
                  anchor_lower=test_auc.get("lower"),anchor_upper=test_auc.get("upper"))


# Paper history
import re


from timing_study import compare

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


# ICD-only and history-filtered training using the same 10-year test outcome.
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

from sklearn.metrics import roc_curve

from abm import CensoringKM, _harrell_bootstrap_plan
from timing_study import auc_layout, metrics

HERE=Path(__file__).resolve().parent
ARMS=("ICD only","REF screen","REF + metabolic screen","REF + random screen")
METRICS=("AUC","Brier","Log loss","Calibration bias")


def run_lasso(raw,names,clinical,clin_names,y,w,fit,validation,test,folder,r_bin):
    ids=np.flatnonzero(fit|validation|test); f=fit[ids]
    with TemporaryDirectory(dir=folder) as wd:
        path=Path(wd)
        fields=[]; penalty=[]
        with (path/"x.f32").open("wb") as stream:
            for data,labels,pen in ((clinical,clin_names,0),(raw,names,1)):
                for j in range(0,len(labels),32):
                    x,indices=frozen_scale(data[ids,j:j+32],f)
                    for k,col in enumerate(indices):
                        np.asarray(x[:,k],dtype="<f4").tofile(stream)
                        fields.append(str(labels[j+col]));penalty.append(pen)
        if len(fields)<2 or not any(penalty): return None
        values=pd.DataFrame(dict(role=np.select([f,validation[ids]],["fit","validation"],default="test"),
                                 y=y[ids],w=w[ids]))
        # Test outcomes are never sent to the external model fitter.
        values.loc[values.role=="test",["y","w"]]=np.nan
        values.to_csv(path/"rows.tsv",sep="\t",index=False,na_rep="NA")
        (path/"features.txt").write_text("\n".join(fields)+"\n")
        pd.DataFrame(dict(penalty=penalty)).to_csv(path/"penalty.tsv",sep="\t",index=False)
        subprocess.run([r_bin,str(HERE/"paper_lasso.R"),str(path)],check=True)
        rd=lambda s:pd.read_csv(path/(s+".tsv"),sep="\t")
        p=rd("pred").prob.to_numpy()
        if len(p)!=test.sum() or not (np.isfinite(p)&(p>=0)&(p<=1)).all():raise ValueError("Invalid glmnet predictions")
        return p,rd("path"),rd("coef")


def compare_models(pred,groups,y,w,time,event,reps,seed,cohort):
    # Each draw reuses exactly the same families in every model.
    labels=list(pred); known=w>0
    if min((known & (y==v)).sum() for v in (0,1))<5:return [],[],[]
    info=dict(test_set=cohort,test_N=len(y),known_N=int(known.sum()),cases=int(y[known].sum()),
              horizon_years=10,families=len(set(groups)))
    _,g=np.unique(groups,return_inverse=True); n=g.max()+1
    orders={k:auc_layout(p[known]) for k,p in pred.items()}
    def evaluate(weight):
        if weight[known].sum()==0:return np.full((len(labels),len(METRICS)),np.nan)
        return np.asarray([metrics(y[known],weight[known],pred[k][known],*orders[k]) for k in labels])
    pt=evaluate(w); rng=np.random.default_rng(seed)
    boot=np.asarray([evaluate(w*np.bincount(rng.integers(n,size=n),minlength=n)[g]) for _ in range(reps)])
    def interval(v):
        v=v[np.isfinite(v)]
        lo,hi=np.quantile(v,[.025,.975]) if len(v)>=max(20,.8*reps) else (np.nan,np.nan)
        return dict(lower=lo,upper=hi,valid_bootstraps=len(v))
    perf=[];delta=[];curve=[]
    for i,name in enumerate(labels):
        p=pred[name]
        for j,measure in enumerate(METRICS):
            perf.append(dict(info,arm=name,metric=measure,estimate=pt[i,j],**interval(boot[:,i,j])))
            refs=[k for k in labels[:i] if k==ARMS[0] or (name==ARMS[2] and k==ARMS[1])]
            if name==ARMS[2] and ARMS[3] in labels:refs.append(ARMS[3])
            for r in refs:
                k=labels.index(r)
                delta.append(dict(info,arm=name,reference=r,metric=measure,difference=pt[i,j]-pt[k,j],
                                  **interval(boot[:,i,j]-boot[:,k,j])))
        c,pairs=_harrell_bootstrap_plan(np.minimum(time,10.),event & (time<=10),p)(np.ones(len(y)))
        perf.append(dict(info,arm=name,metric="Harrell C (10 y)",estimate=c,comparable_pairs=pairs))
        fpr,tpr,_=roc_curve(y[known],p[known],sample_weight=w[known]);grid=np.linspace(0,1,101)
        curve.extend(dict(test_set=cohort,arm=name,FPR=a,TPR=b) for a,b in zip(grid,np.interp(grid,fpr,tpr)))
    return perf,delta,curve


def prediction(d,raw,names,score,cut,folder,r_bin,seed,reps):
    _,_,fit,val=partitions(d,seed)
    broad=(d.icd_state.isin(["incident","control"]) & d.icd_t2e.gt(0)).to_numpy()
    test=d.role.eq("test").to_numpy() & broad
    ref_ok=d.ref_state.isin(["incident","control"]).to_numpy()
    early,_,_=evidence_groups(d)
    t=d.icd_t2e.to_numpy(float);e=d.icd_state.eq("incident").to_numpy()
    y=np.zeros(len(d),int);w=np.zeros(len(d))
    def stop(msg):return {"lasso_status":pd.DataFrame([dict(status=msg)])}
    if not (fit & broad).any() or not test.any():return stop("no fit or test risk set")
    km=CensoringKM().fit(t[fit & broad],e[fit & broad],10.,.01)
    try:y[broad],w[broad]=km.labels_weights(t[broad],e[broad])
    except ValueError:return stop("insufficient censoring support")
    build=fit & broad & (w>0)
    tune=val & broad & ref_ok & (w>0)
    if min((tune & (y==c)).sum() for c in (0,1))<10:return stop("insufficient REF-screened validation events or controls")
    clin=d[["age","bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C"]].apply(pd.to_numeric,errors="coerce")
    clin["sex"]=d.sex.astype(str).str.lower().map({"m":1,"male":1,"1":1,"1.0":1,"f":0,"female":0,"0":0,"0.0":0})
    clin_names=list(clin);clinical=clin.to_numpy(float)
    clean=build & ref_ok
    arms={ARMS[0]:build,ARMS[1]:clean}; info=[];paths=[];coefs=[];pred={}; stored={}
    if score is not None and np.isfinite(cut):
        pool=np.flatnonzero(clean & early)
        drop=pool[score[pool]>=cut];k=len(drop)
        ordered=sorted(pool,key=lambda i:stable_hash(d.eid.iat[i],seed+778))
        for tag,exclude in ((ARMS[2],drop),(ARMS[3],ordered[:k])):
            m=clean.copy();m[exclude]=False;arms[tag]=m
    else:info.append(dict(arm=ARMS[2],status="no independent metabolic cutoff"))
    for name,mask in arms.items():
        row=dict(arm=name,train_N=int(mask.sum()),train_events=int(y[mask].sum()),validation_N=int(tune.sum()),
                 validation_events=int(y[tune].sum()),removed_vs_ICD=int((build & ~mask).sum()),
                 removed_REF_prevalent=int((build & ~mask & d.ref_state.eq("prevalent").to_numpy()).sum()),
                 removed_REF_unresolved=int((build & ~mask & ~ref_ok & ~d.ref_state.eq("prevalent").to_numpy()).sum()),
                 metabolic_or_random_exclusions=int((clean & ~mask).sum()),high_score_cut=cut,risk_assay="protein on paired assay cohort" if "prot" in d and "met" in d else "requested molecular assay")
        if min((mask & (y==v)).sum() for v in (0,1))<10:
            info.append(dict(row,status="insufficient fit events or controls"));continue
        key=mask.tobytes()
        if key not in stored:stored[key]=run_lasso(raw,names,clinical,clin_names,y,w,mask,tune,test,folder,r_bin)
        result=stored[key]
        if result is None:info.append(dict(row,status="no usable omics"));continue
        p,path,coef=result;pred[name]=p;paths.append(path.assign(arm=name));coefs.append(coef.assign(arm=name))
        info.append(dict(row,status="estimated"))
    out=[];diff=[];roc=[]
    for label,mask in (("REF baseline eligible",ref_ok[test]),("All ICD eligible",np.ones(test.sum(),bool))):
        if pred and mask.any():
            items=compare_models({k:v[mask] for k,v in pred.items()},d.group[test].to_numpy()[mask],
                                 y[test][mask],w[test][mask],t[test][mask],e[test][mask],reps,seed,label)
            for a,b in zip((out,diff,roc),items):a.extend(b)
    return {"lasso_status":pd.DataFrame(info),"lasso_performance":pd.DataFrame(out),
            "lasso_differences":pd.DataFrame(diff),"lasso_roc":pd.DataFrame(roc),
            "lasso_path":pd.concat(paths) if paths else pd.DataFrame(),
            "lasso_coefficients":pd.concat(coefs) if coefs else pd.DataFrame()}


# Family-held-out record review among patients first coded after enrollment.
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from full_followup import SOURCES


def history_twins(d, geo, sex, valid, fit, test, workers, reps, seed, folder=None):
    post = (d.icd_state.eq("incident") & d.icd_days.gt(0) &
            d.icd_days.le(d.any_followup_days))
    prior = d.ref_days.lt(0) & d.ref_state.eq("prevalent")
    resolved = (d.any_first_days.gt(0) & ~d.any_undated & ~d.ref_days.le(0) &
                ~d.ref_state.isin(["uncertain", "unavailable"]) &
                ~d[SOURCES].le(0).any(axis=1) & ~d.src_icd10_days.le(0) &
                ~d.src_icd10_undated)
    if (prior & resolved).any():
        raise ValueError("Overlapping prior-history labels")
    known = post & (prior | resolved)
    donor = d.loc[fit & known & valid].sort_values("eid").drop_duplicates("group").index.to_numpy()
    query = d.index[test & known].to_numpy()
    if set(d.group.iloc[donor]) & set(d.group.iloc[query]):
        raise ValueError("Family overlap between reference bank and test set")
    screen = d.index[test & post].to_numpy()
    counts = np.zeros(len(d), int)
    positives = counts.copy()
    for code in (0, 1):
        bank = donor[sex[donor] == code]
        rows = screen[valid[screen] & (sex[screen] == code)]
        for label, target in [(False, counts), (True, positives)]:
            refs = bank[prior.iloc[bank].to_numpy()] if label else bank
            if len(refs) and len(rows):
                target[rows] = cKDTree(geo[refs]).query_ball_point(
                    geo[rows], 1., p=np.inf, workers=workers, return_length=True)
    matched = counts > 0
    score = np.divide(positives, counts, out=np.full(len(d), np.nan), where=matched)
    # Comparator uses only baseline age, sex and reported treatment on the same test cases.
    meds = d.baseline_lipid_i0
    clinical = np.column_stack([geo[:, 0], sex, meds.eq(1).fillna(False),
                                ~meds.isin([0, 1])]).astype(float)
    clinical_score = np.full(len(d), np.nan)
    if len(donor) and prior.iloc[donor].nunique() == 2 and matched.any():
        model = LogisticRegression(max_iter=1000).fit(clinical[donor], prior.iloc[donor])
        clinical_score[matched] = model.predict_proba(clinical[matched])[:, 1]
    if folder is not None:
        pd.DataFrame({
            "eid": d.eid.iloc[screen], "family": d.group.iloc[screen],
            "history": np.select([prior.iloc[screen], resolved.iloc[screen]],
                                 ["documented_prior", "no_prior_evidence"], default="unresolved"),
            "complete": valid[screen], "donor_families": counts[screen],
            "prior_donors": positives[screen], "twin_prior_fraction": score[screen],
            "clinical_score": clinical_score[screen]
        }).to_csv(folder / "history_twins.tsv.gz", sep="\t", index=False)
    output = []
    for period, scope in [("all_followup", query), ("first_year", query[d.icd_days.iloc[query].le(365)])]:
        for treatment, rows in [("all", scope)] + [
            (label, scope[d.baseline_lipid_i0.iloc[scope].eq(value).fillna(False)])
            for label, value in [("nonuser", 0), ("user", 1)]]:
            take = rows[matched[rows]]
            row = dict(period=period, lipid_treatment=treatment, donor_families=len(donor),
                       donor_prior=int(prior.iloc[donor].sum()), eligible=len(rows),
                       incomplete=int((~valid[rows]).sum()), matched=len(take),
                       eligible_prior=int(prior.iloc[rows].sum()), matched_prior=int(prior.iloc[take].sum()))
            if len(take):
                y = prior.iloc[take].to_numpy()
                row.update(mean_twin_prior_fraction=score[take].mean(),
                           Brier=np.mean((score[take]-y)**2), median_matches=np.median(counts[take]))
                # Fractional inclusion at the boundary gives a fixed 10% review workload.
                for name, estimates in [("twin", score[take]), ("clinical", clinical_score[take])]:
                    if np.isfinite(estimates).all():
                        budget = len(take) * .10
                        cut = np.sort(estimates)[-int(np.ceil(budget))]
                        above, tied = estimates > cut, estimates == cut
                        found = y[above].sum() + (budget-above.sum()) * y[tied].mean()
                        row[name+"_yield_at_10pct"] = found / budget
                        if name == "clinical" and np.unique(y).size == 2:
                            row["clinical_AUC"] = roc_auc_score(y, estimates)
                row.update(contrast(score[take], y, d.group.iloc[take], .5, reps, seed,
                                    "record_evidence_AUC"))
            else:
                row["status"] = "no_matched_test_cases"
            output.append(row)
            if treatment == "all":
                for low, high in [(1, 1), (2, 9), (10, np.inf)]:
                    ix = take[(counts[take] >= low) & (counts[take] <= high)]
                    if len(ix):
                        y = prior.iloc[ix].to_numpy()
                        output.append(dict(period=period, lipid_treatment="all",
                            match_band=f"{low}-{high}", matched=len(ix), matched_prior=int(y.sum()),
                            observed_prior=y.mean(), mean_twin_prior_fraction=score[ix].mean(),
                            Brier=np.mean((score[ix]-y)**2),
                            **contrast(score[ix], y, d.group.iloc[ix], .5, reps, seed, "record_evidence_AUC")))
    return pd.DataFrame(output)
