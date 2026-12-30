"""Family-held-out, ten-year timing and molecular-twin experiments on a single ICD outcome."""

# Outcome-blind prediction of 10-year risk and expected Brier loss for each at-risk participant.
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.exceptions import ConvergenceWarning
from abm import CensoringKM
from c1_protocol import stable_hash
from timing_study import fitted, HORIZON

PRIOR = 10.
MAX_DONORS = 32


def calibrated_errors(d, query, donors, risk, y, w, geo, sex, valid, cores):
    """Learn a risk-only expected error and a locally weighted error on independent donor families."""
    edges=np.unique(np.quantile(risk[donors],np.arange(1,10)/10))
    bins=np.searchsorted(edges,risk,side="right")
    known=donors[w[donors]>0]
    loss=(y[known]-risk[known])**2
    prior=np.average(loss,weights=w[known])
    size=len(edges)+1
    mass=np.bincount(bins[known],weights=w[known],minlength=size)
    sums=np.bincount(bins[known],weights=w[known]*loss,minlength=size)
    reference=(sums+PRIOR*prior)/(mass+PRIOR)
    background=reference[bins[query]]
    expected=background.copy()
    used=np.zeros(len(query),int); ess=np.zeros(len(query))
    # Eligible outcome donors come from other families than all queries. Tie choices use eid only.
    loc=known[valid[known]]
    order=np.argsort(d.eid.to_numpy()[loc],kind="stable")
    loc=loc[order];loc=loc[~d.group.iloc[loc].duplicated().to_numpy()]
    for b in np.unique(bins[query]):
        for code in (0,1):
            bank=loc[(bins[loc]==b) & (sex[loc]==code)]
            target=np.flatnonzero(valid[query] & (bins[query]==b) & (sex[query]==code))
            if not len(bank) or not len(target):continue
            tree=cKDTree(geo[bank])
            ranks=list(range(1,min(MAX_DONORS,len(bank))+1))
            for start in range(0,len(target),4096):
                ix=target[start:start+4096]
                dist,j=tree.query(geo[query[ix]],k=ranks,p=np.inf,workers=cores,
                                  distance_upper_bound=np.nextafter(1.,np.inf))
                ok=np.isfinite(dist); near=bank[np.minimum(j,len(bank)-1)]; weight=w[near]*ok
                total=weight.sum(axis=1);used[ix]=ok.sum(axis=1)
                eff=np.divide(total**2,(weight**2).sum(axis=1),out=np.zeros(len(ix)),where=total>0)
                local=np.divide((weight*(y[near]-risk[near])**2).sum(axis=1),total,
                                out=np.zeros(len(ix)),where=total>0)
                expected[ix]=(eff*local+PRIOR*background[ix])/(eff+PRIOR)
                ess[ix]=eff
    return expected,background,used,ess,bins[query]


def evaluation(rows,y,w,groups,reps,seed):
    test=rows.role.eq("test") & rows.score_status.eq("scored")
    known=test & (w>0)
    q=np.flatnonzero(known)
    calibrated=[]
    for band in ("all","lower","middle","higher"):
        elig=test if band=="all" else test & rows.reliability_band.eq(band)
        ix=np.flatnonzero(elig & (w>0))
        row=dict(band=band,eligible_N=int(elig.sum()),known_N=len(ix),cases=int(y[ix].sum()))
        if len(ix):
            risk=rows.risk_10y.to_numpy()[ix]; loss=(risk-y[ix])**2
            for column,key in (("risk_10y","mean_risk"),("predictivity","mean_predictivity"),
                               ("expected_Brier","mean_expected_Brier"),("risk_only_Brier","mean_risk_only_Brier")):
                row[key]=np.average(rows[column].to_numpy()[ix],weights=w[ix])
            row.update(observed_Brier=np.average(loss,weights=w[ix]),neighbor_coverage=float((rows.donor_families.to_numpy()[ix]>0).mean()))
        calibrated.append(row)
    if not len(q):return pd.DataFrame(calibrated),pd.DataFrame([dict(status="no_known_test_outcomes")])
    z=rows.iloc[q]; weight=w[q];err=(z.risk_10y.to_numpy()-y[q])**2
    # Test whether the local estimator predicts realized loss better than an estimator using risk alone.
    gain=(err-z.expected_Brier.to_numpy())**2-(err-z.risk_only_Brier.to_numpy())**2
    bins=z.risk_bin.to_numpy(int); levels=z.within_risk_level.to_numpy()
    hi=levels=="higher";lo=levels=="lower";size=int(bins.max()+1)
    mh=np.bincount(bins[hi],weights=weight[hi],minlength=size)
    ml=np.bincount(bins[lo],weights=weight[lo],minlength=size)
    shared=(mh>0)&(ml>0)
    target=(mh+ml)[shared]
    if len(target):target/=target.sum()
    def estimates(wt):
        added=np.average(gain,weights=wt)
        means=[]
        for m in (hi,lo):
            mass=np.bincount(bins[m],weights=wt[m],minlength=size)[shared]
            if not len(mass) or (mass<=0).any():return added,np.nan
            losses=np.bincount(bins[m],weights=wt[m]*err[m],minlength=size)[shared]
            means.append(target@(losses/mass))
        return added,means[0]-means[1]
    point=estimates(weight)
    _,fam=np.unique(groups[q],return_inverse=True);n=fam.max()+1;rng=np.random.default_rng(seed)
    boot=[]
    for _ in range(reps):
        mult=np.bincount(rng.integers(n,size=n),minlength=n)
        boot.append(estimates(weight*mult[fam]))
    out=[]
    for j,name in enumerate(("local_minus_risk_only_error_prediction_MSE","higher_minus_lower_observed_Brier_within_risk")):
        samp=np.asarray(boot)[:,j];samp=samp[np.isfinite(samp)]
        ci=np.quantile(samp,[.025,.975]) if len(samp)>=max(20,.8*reps) else [np.nan,np.nan]
        selected=np.ones(len(q),bool) if j==0 else (hi|lo)&shared[bins]
        out.append(dict(contrast=name,estimate=point[j],lower=ci[0],upper=ci[1],
                        N=int(selected.sum()),cases=int(y[q][selected].sum()),
                        families=len(np.unique(groups[q][selected])),shared_risk_bins=int(shared.sum()),
                        valid_bootstraps=len(samp),status="estimated" if np.isfinite(point[j]) else "no_within_risk_separation"))
    return pd.DataFrame(calibrated),pd.DataFrame(out)


def score_roster(d, eligible, count, valid, unavailable_reason):
    """Retain every assayed person with an explicit reason when a risk score is unavailable."""
    rows=d[["eid","role"]].copy()
    rows["score_status"]=np.where(eligible,unavailable_reason,"outside_ICD_incident_risk_set")
    for name in ("risk_10y","expected_Brier","predictivity","risk_only_Brier","family_ESS","donor_families","risk_bin"):
        rows[name]=np.nan
    rows["reference_twin_families"]=count;rows["geometry_complete"]=valid
    rows["model_rotation"]=-1;rows["reliability_band"]="unavailable";rows["within_risk_level"]="unavailable"
    return rows


def unavailable_predictivity(d, eligible, folder, reason):
    rows=score_roster(d,eligible,np.nan,False,reason)
    rows.to_csv(folder/"predictivity.tsv.gz",sep="\t",index=False,compression="gzip")
    validation,tests=evaluation(rows,np.zeros(len(d)),np.zeros(len(d)),d.group.to_numpy(),0,0)
    return {"predictivity":validation,"predictivity_test":tests,
            "predictivity_fit":pd.DataFrame([dict(status=reason)])}


def personal_predictivity(d,full_x,geo,sex,valid,count,eligible,folder,cores,seed,reps):
    """In each rotation two development folds fit risk, a third supplies honest losses, and the fourth is scored."""
    train=d.role.eq("training").to_numpy();test=d.role.eq("test").to_numpy()
    fold=d.group.map({g:stable_hash(g,seed+3109)%4 for g in d.group.unique()}).to_numpy()
    time=d.icd_t2e.to_numpy(float);event=d.icd_state.eq("incident").to_numpy(int)
    rows=score_roster(d,eligible,count,valid,"insufficient_development_support")
    known_y=np.zeros(len(d),int);known_w=np.zeros(len(d));audit=[]
    for rotation in range(4):
        donor_fold=(rotation+1)%4
        fit=train & eligible & (fold!=rotation)&(fold!=donor_fold)
        donor=np.flatnonzero(train & eligible & (fold==donor_fold))
        check=train & eligible & (fold==rotation)
        query=np.flatnonzero(check | (test & eligible & (rotation==0)))
        info=dict(rotation=rotation,fit_eligible_N=int(fit.sum()),donor_eligible_N=len(donor),score_N=len(query))
        if not fit.any() or not len(donor) or not len(query):
            audit.append(dict(info,status="empty_partition"));continue
        km=CensoringKM().fit(time[fit],event[fit],HORIZON,.01)
        y=np.zeros(len(d),int);w=np.zeros(len(d))
        try:
            y[fit],w[fit]=km.labels_weights(time[fit],event[fit])
            y[donor],w[donor]=km.labels_weights(time[donor],event[donor])
        except ValueError as exc:
            if "Insufficient training censoring support" not in str(exc):raise
            audit.append(dict(info,status="insufficient_censoring_support"));continue
        build=fit & (w>0);known=donor[w[donor]>0]
        for label,idx in (("fit",build),("donor",known)):
            info[label+"_cases"]=int(y[idx].sum());info[label+"_controls"]=int((y[idx]==0).sum())
        if min(info["fit_cases"],info["fit_controls"],info["donor_cases"],info["donor_controls"])<5:
            audit.append(dict(info,status="insufficient_known_cases_or_controls"));continue
        ix=np.r_[donor,query];risk=np.full(len(d),np.nan)
        try:
            risk[ix]=fitted(full_x,build,y,w,ix)
        except ConvergenceWarning:
            audit.append(dict(info,status="risk_ridge_did_not_converge"))
            continue
        e,b,n,ess,bins=calibrated_errors(d,query,donor,risk,y,w,geo,sex,valid,cores)
        reliability=1-e
        rows.loc[query,["risk_10y","expected_Brier","predictivity","risk_only_Brier",
                        "donor_families","family_ESS","risk_bin"]]=np.column_stack([risk[query],e,reliability,b,n,ess,bins])
        rows.loc[query,"model_rotation"]=rotation
        rows.loc[query,"score_status"]="scored"
        # Define validation bands on held-out development features, independently of all test features/outcomes.
        calibration=check[query]
        if calibration.any():
            cut=np.quantile(reliability[calibration],[1/3,2/3])
            rows.loc[query,"reliability_band"]=np.select([reliability<cut[0],reliability>cut[1]],
                                                         ["lower","higher"],default="middle")
            info.update(band_cut_low=cut[0],band_cut_high=cut[1])
            for bnum in np.unique(bins[calibration]):
                sub=bins==bnum;med=np.median(reliability[sub & calibration])
                rows.loc[query[sub],"within_risk_level"]=np.select([reliability[sub]>med,reliability[sub]<med],
                                                                   ["higher","lower"],default="tied")
        audit.append(dict(info,status="estimated",donors_with_measured_geometry=int(valid[known].sum())))
        if rotation==0:
            outer_km=km
    # Outcome read for test evaluation occurs after every risk and predictivity score is frozen.
    rows.to_csv(folder/"predictivity.tsv.gz",sep="\t",index=False,compression="gzip",float_format="%.17g")
    qt=np.flatnonzero(test & rows.score_status.eq("scored").to_numpy())
    if len(qt):
        try:known_y[qt],known_w[qt]=outer_km.labels_weights(time[qt],event[qt])
        except ValueError as exc:
            if "Insufficient training censoring support" not in str(exc):raise
            audit.append(dict(rotation=0,status="test_IPCW_unavailable"))
    validation,contrasts=evaluation(rows,known_y,known_w,d.group.to_numpy(),reps,seed)
    from timing_study import selective_error
    return {"equal_coverage_error":selective_error(rows,known_y,known_w,d.group.to_numpy(),reps,seed),"predictivity":validation,"predictivity_test":contrasts,"predictivity_fit":pd.DataFrame(audit)}


# C1 timing twins
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits

from c1_twin_policy import BEHAVIORS, twin_policy
from c1_protocol import ensure_roster, roster_record, _cohort_projection, sha, _read_group_file
from file_lock import file_lock
from timing_study import HERE, read_table, frozen_scale, profiles, compare, metrics, auc_layout

ROUTINE = ("bmi", "sbp", "dbp", "bb_TC", "bb_HDL", "bb_HBA1C")
SEX = {"male":1, "m":1, "1":1, "1.0":1, "female":0, "f":0, "0":0, "0.0":0}
SHEETS = ("study_status","exclusions","fit_test","contrasts","selection","twin_geometry",
          "twin_counts","timing_groups","timing_scores","timing_anchor_validation","timing_medication","timing_biomarkers")
METRICS = ("AUC_IPCW","Brier_IPCW","LogLoss_IPCW","predicted_minus_observed_risk")
from scipy.stats import t


# Fit metabolic timing anchors and quantify the early-case contrast in the selected trait.
EARLY=("early_day_1_90","early_day_91_180","early_day_181_365")


def evidence(d,raw,names,train,test,path,reps,seed):
    tables,msg=profiles(d,raw,names,train,test,path)
    keep=("timing_scores","timing_anchor_validation","timing_medication","timing_groups","timing_biomarkers")
    result={"original_"+k.removeprefix("timing_"):tables[k] for k in keep if k in tables}
    if "original_anchor_validation" in result:result["original_validation"]=result.pop("original_anchor_validation")
    result["original_status"]=pd.DataFrame([dict(analysis="original_excl.any.b+1_anchor_protocol",status=msg)])
    if not path.is_file():return result
    s=pd.read_csv(path,sep="\t",dtype={"eid":str}).merge(d,on="eid",validate="one_to_one")
    s=s[s.profile_group.isin(["early_with_prior",*EARLY])].copy()
    s["prior"]=s.profile_group.eq("early_with_prior")
    meds=pd.to_numeric(s.get("baseline_lipid_i0",pd.Series(np.nan,index=s.index)),errors="coerce")
    rows=[]
    for stratum,mask in (("all",s.prior.notna()),("prior_also_dated",~s.any_undated),
                         ("baseline_nonuser",meds.eq(0)),("baseline_user",meds.eq(1))):
        a=s[mask]
        if a.prior.nunique()<2:continue
        g,inverse=np.unique(a.group,return_inverse=True); z=a.omics.to_numpy(); prior=a.prior.to_numpy()
        idx0=np.argsort(z[~prior]); idx1=np.argsort(z[prior])
        z0,z1=z[~prior][idx0],z[prior][idx1];g0,g1=inverse[~prior][idx0],inverse[prior][idx1]
        def median(vals,weight):
            cs=np.cumsum(weight); n=cs[-1]
            if n==0:return np.nan
            return (vals[np.searchsorted(cs,(n+1)//2)]+vals[np.searchsorted(cs,n//2+1)])/2
        rng=np.random.default_rng(seed);dif=[]
        for _ in range(reps):
            freq=np.bincount(rng.integers(len(g),size=len(g)),minlength=len(g))
            dif.append(median(z1,freq[g1])-median(z0,freq[g0]))
        valid=np.asarray(dif);valid=valid[np.isfinite(valid)]
        ci=np.quantile(valid,[.025,.975]) if len(valid)>=max(20,.8*reps) else [np.nan,np.nan]
        rows.append(dict(stratum=stratum,prior_N=len(z1),no_prior_N=len(z0),families=len(g),
                    prior_median=np.median(z1),no_prior_median=np.median(z0),
                    median_difference=np.median(z1)-np.median(z0),lower=ci[0],upper=ci[1],valid_bootstraps=len(valid)))
    result["early_median_contrast"]=pd.DataFrame(rows)
    # The molecular score is frozen. Model its mean among early cases with and without a prior record.
    s["age_numeric"]=pd.to_numeric(s.get("age"),errors="coerce")
    s["sex_numeric"]=s.get("sex",pd.Series(index=s.index,dtype=float)).astype(str).str.lower().map(
        {"male":1,"m":1,"1":1,"1.0":1,"female":0,"f":0,"0":0,"0.0":0})
    s["lipid_i0"]=meds.where(meds.isin([0,1]))
    rows=[]
    for cov in ([],["age_numeric","sex_numeric"],["age_numeric","sex_numeric","lipid_i0"]):
        cols=["prior",*cov]; a=s.dropna(subset=cols)
        x=np.column_stack([np.ones(len(a)),a[cols].to_numpy(float)])
        n,k=x.shape;groups,g=np.unique(a.group,return_inverse=True);m=len(groups)
        if n<=k or m<=k or np.linalg.matrix_rank(x)<k:continue
        z=a.omics.to_numpy(); beta=np.linalg.lstsq(x,z,rcond=None)[0]
        meat=np.zeros((m,k));np.add.at(meat,g,x*(z-x@beta)[:,None])
        bread=np.linalg.inv(x.T@x);var=bread@(meat.T@meat)@bread*m/(m-1)*(n-1)/(n-k)
        se=np.sqrt(max(0,var[1,1]));radius=t.ppf(.975,m-1)*se
        rows.append(dict(adjustment=",".join(cov) or "none",N=n,families=m,prior_N=int(a.prior.sum()),
                         mean_score_difference=beta[1],lower=beta[1]-radius,upper=beta[1]+radius))
    result["early_adjusted_contrast"]=pd.DataFrame(rows)
    return result


def timing(d):
    """Apply exclusions without changing ICD times or events for retained people."""
    broad = d.icd_state.isin(["incident","control"]) & d.icd_t2e.gt(0)
    early = d.any_early_days.between(1,365)
    near_before = d.any_near_before_days.between(-365,0)
    observed = d.any_first_days.le(d.any_followup_days)
    cross = (d.any_prior | d.ref_days.le(0)) & d.icd_state.isin(["incident","control"])
    other_case = (d.icd_state.eq("control") | d.icd_t2e.gt(HORIZON)) & observed & d.any_first_days.between(1,365.25*HORIZON)
    gap = d.source_first_span_days.gt(365)
    flags = {"first_year_any_source":early, "year_before_or_day_zero":near_before,
             "prior_vs_ICD_at_risk":cross, "other_case_vs_ICD_10y_none":other_case,
             "source_first_span_gt365":gap, "unresolved_date":d.any_undated,
             "short_followup":d.any_followup_days.le(365), "sources_unavailable":d["excl.any.b+1_state"].eq("unavailable")}
    clean = broad & ~pd.DataFrame(flags).any(axis=1)
    prev = d.icd_days.lt(-365) & d.ref_days.lt(-365) & ~d.any_undated & ~early & ~near_before & ~gap
    later = clean & d.icd_days.gt(365) & d.ref_days.gt(365) & d.icd_t2e.le(HORIZON)
    groups = np.select([prev,later,early & d.any_prior,near_before,early & d.any_undated,
                        early & d.any_early_days.le(90),early & d.any_early_days.le(180),early,
                        cross,other_case,gap,d.any_undated,clean & d.icd_state.eq("control")],
                ["prevalent_anchor","later_incident_anchor","early_with_prior","year_before_or_day_zero",
                 "early_with_undated","early_day_1_90","early_day_91_180","early_day_181_365",
                 "other_source_prior","other_source_case_vs_ICD_10y_none","source_gap_gt365",
                 "uncertain_timing","control"],default="other")
    return broad.to_numpy(), clean.to_numpy(), flags, groups


def representatives(d,mask):
    loc = np.flatnonzero(mask)
    order = np.argsort(d.eid.to_numpy()[loc],kind="stable")
    loc = loc[order]
    return loc[~d.group.iloc[loc].duplicated().to_numpy()]


def coordinates(d, mats, reference, seed):
    """Learn each assay projection in reference families only. One unit is one matching caliper."""
    missing=pd.Series(np.nan,index=d.index)
    age=pd.to_numeric(d.get("age",missing),errors="coerce").to_numpy(float)
    sex=d.get("sex",missing).astype("string").str.strip().str.lower().map(SEX).to_numpy(dtype=float,na_value=np.nan)
    clinical=[age,sex]
    axes=[age/5.]
    details=["exact sex","age within 5 years"]
    valid=np.isfinite(age) & np.isfinite(sex)
    for col in ROUTINE:
        if col not in d: continue
        v=pd.to_numeric(d[col],errors="coerce").to_numpy(float)
        observed=v[reference]; observed=observed[np.isfinite(observed)]
        if len(observed)<3 or observed.std()<1e-8: continue
        clinical.append(v)
        axes.append((v-observed.mean())/(1.5*observed.std()))
        valid &= np.isfinite(v)
        details.append(col)
    if len(clinical)<4:valid[:]=False
    clin_x,_=frozen_scale(np.column_stack(clinical),reference)
    if not clin_x.shape[1]:clin_x=np.zeros((len(d),1))
    standardized=[]
    for layer,raw in mats.items():
        # At least half of each requested assay must actually be measured for a twin match.
        nobs=np.zeros(len(d),int)
        for start in range(0,raw.shape[1],32):
            nobs+=np.isfinite(raw[:,start:start+32]).sum(axis=1)
        valid &= nobs >= raw.shape[1]/2
        x,_=frozen_scale(raw,reference)
        rank=min(3,x.shape[1],len(reference)-1)
        if rank<1: return None
        pca=PCA(n_components=rank,svd_solver="randomized",random_state=seed)
        pca.fit(x[reference])
        useful=pca.explained_variance_>1.e-8
        if not useful.any(): return None
        z=pca.transform(x)[:,useful]/np.sqrt(pca.explained_variance_[useful])
        axes.extend((z/1.5).T)
        details.append(layer+"_PCs="+str(int(useful.sum())))
        standardized.append(x)
    return np.column_stack(axes),sex,valid,clin_x,np.column_stack([clin_x,*standardized]),details


def twin_counts(d,geo,sex,valid,ref,cores):
    count=np.zeros(len(d),int)
    for code in (0,1):
        bank=ref[valid[ref] & (sex[ref]==code)]
        query=np.flatnonzero(valid & (sex==code))
        if len(bank) and len(query):
            tree=cKDTree(geo[bank])
            count[query]=tree.query_ball_point(geo[query],1.,p=np.inf,workers=cores,return_length=True)
    # Reference relatives can see their own family's representative. Remove that match.
    family_bank=pd.Series(ref,index=d.group.iloc[ref])
    own=d.group.map(family_bank)
    loc=np.flatnonzero(own.notna() & valid)
    donor=own.iloc[loc].to_numpy(int)
    same=valid[donor] & (sex[loc]==sex[donor]) & (np.max(np.abs(geo[loc]-geo[donor]),axis=1)<=1.)
    count[loc[same]]-=1
    return count


def neighbor_risk(d,geo,sex,valid,train,query,y,w,background,cores,residual=False):
    # Restrict outcome donors to one per family. Match in baseline coordinates only.
    donor=representatives(d,train & valid)
    pred=background.copy()
    for code in (0,1):
        bank=donor[sex[donor]==code]
        ix=np.flatnonzero(valid[query] & (sex[query]==code))
        if not len(bank) or not len(ix): continue
        tree=cKDTree(geo[bank]); k=min(32,len(bank))
        for start in range(0,len(ix),4096):
            sel=ix[start:start+4096]
            dist,idx=tree.query(geo[query[sel]],k=list(range(1,k+1)),p=np.inf,
                                distance_upper_bound=np.nextafter(1.,np.inf),workers=cores)
            ok=np.isfinite(dist); matched=bank[np.minimum(idx,len(bank)-1)]
            wm=w[matched]*ok
            mass=wm.sum(axis=1)
            local=np.divide((wm*y[matched]).sum(axis=1),mass,out=np.zeros(len(sel)),where=mass>0)
            eff=np.divide(mass**2,(wm**2).sum(axis=1),out=np.zeros(len(sel)),where=mass>0)
            if residual:
                pred[sel]=np.clip(background[sel]+eff*local/(eff+10),1.e-8,1-1.e-8)
            else:
                pred[sel]=(eff*local+10*background[sel])/(eff+10)
    return pred


def study(d,mats,names,folder,seed,cores,reps,trait=None,r_bin=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"),met_screen=None):
    d=d.reset_index(drop=True)
    dev=d.role.eq("training").to_numpy(); test=d.role.eq("test").to_numpy()
    u=d.group.map({g:stable_hash(g,seed+2027)%100 for g in d.group.unique()}).to_numpy()
    ref=representatives(d,dev & (u<20))
    gate=dev & (u>=20) & (u<35)
    fit=dev & (u>=35)
    broad,clean,flags,groups=timing(d)
    rows={key:[] for key in SHEETS}
    profiles_out={"history_twins": pd.DataFrame([{"status": "insufficient_matching_geometry"}])}
    def status(part,reason,**kw):rows["study_status"].append(dict(analysis=part,status=reason,**kw))
    def finish():
        return {**{k:pd.DataFrame(v) for k,v in rows.items() if v},**profiles_out}
    for split,mask in (("train",dev),("test",test)):
        for flag,values in {"broad_eligible":broad,"clean_eligible":clean,**flags}.items():
            rows["exclusions"].append(dict(split=split,reason=flag,N=int((mask & values).sum()),
                     among_broad=int((mask & broad & values).sum()),denominator=int(mask.sum())))
    if len(mats)==1:
        layer=next(iter(mats))
        profiles_out,msg=profiles(d,mats[layer],names[layer],dev,test,folder/"scores.tsv.gz",groups=groups)
        status("profile",msg)
        from paper_history import four_groups
        profiles_out.update(four_groups(d,mats[layer],names[layer],dev,test,folder,reps,seed))
        if layer=="met":
            profiles_out.update(evidence(d,mats[layer],names[layer],dev,test,
                                folder/"original_scores.tsv.gz",reps,seed))
        from paper_history import analyze_icd_first
        profiles_out.update(analyze_icd_first(d,mats[layer],dev,test,folder,reps,seed))
    if len(mats)==1:
        from paper_history import history_analysis
        tables,anchor,threshold=history_analysis(d,mats[layer],names[layer],layer,seed,reps)
        profiles_out.update(tables)
        if layer=="met":
            from paper_history import prediction
            profiles_out.update(prediction(d,mats[layer],names[layer],anchor,threshold,folder,r_bin,seed,reps))
            if anchor is not None:
                # Only first-year rows require a metabolic adjudication score in the protein comparison.
                from paper_history import evidence_groups
                early,_,_=evidence_groups(d)
                d.loc[early,["eid"]].assign(score=anchor[early],cut=threshold).to_csv(
                    folder/"met_screen.tsv.gz",sep="\t",index=False,float_format="%.17g")
    elif set(mats)=={"prot","met"}:
        from paper_history import prediction
        from paper_history import evidence_groups
        projected,cut=None,np.nan
        if met_screen is not None and not met_screen.empty:
            if met_screen.cut.nunique()!=1 or met_screen.eid.duplicated().any():
                raise ValueError("Invalid full-metabolic-assay screening scores")
            projected=d.eid.map(met_screen.set_index("eid").score).to_numpy()
            early,_,_=evidence_groups(d)
            if not np.isfinite(projected[early]).all():raise ValueError("Missing full-assay score in paired first-year cohort")
            cut=float(met_screen.cut.iloc[0])
        profiles_out.update(prediction(d,mats["prot"],names["prot"],projected,cut,folder,r_bin,seed,reps))
    if len(ref)<3 or not broad.any():
        profiles_out.update(unavailable_predictivity(d,broad,folder,"insufficient_reference_or_risk_set"))
        status("risk","insufficient_partition"); return finish()
    geometry=mats
    if "bbc" in mats:
        # Routine chemistry already enters both the clinical calipers and linear predictors.
        ix=[i for i,name in enumerate(names["bbc"]) if name not in ROUTINE]
        geometry={k:v for k,v in mats.items() if k!="bbc"}
        if ix:geometry["bbc"]=mats["bbc"][:,ix]
    coord=coordinates(d,geometry,ref,seed)
    if coord is None:
        profiles_out.update(unavailable_predictivity(d,broad,folder,"insufficient_baseline_dimensions"))
        status("risk","insufficient_baseline_dimensions"); return finish()
    geo,sex,valid,clin_x,full_x,details=coord
    from paper_history import history_twins
    profiles_out["history_twins"] = history_twins(d, geo, sex, valid, fit, test, cores, reps, seed, folder)
    twin_available=bool(valid[ref].any())
    if not twin_available:status("twins","no_reference_family_with_complete_matching_variables")
    count=twin_counts(d,geo,sex,valid,ref,cores)
    profiles_out.update(personal_predictivity(d,full_x,geo,sex,valid,count,broad,folder,cores,seed,reps))
    if not (gate & broad).any() or not (fit & broad).any() or not (test & broad).any():
        status("risk","insufficient_partition"); return finish()
    # Threshold is frozen before looking at risk outcomes. Ties are retained, zero never qualifies.
    # Use the entire baseline gate, so the rule never requires a future timing classification.
    cut=max(1,int(np.ceil(np.median(count[gate]))))
    high=count>=cut
    members=d[["eid","role"]].assign(reference_fold=np.select([dev & (u<20),gate,fit],
                   ["reference","gate","fit"],default="test"),twin_families=count,
                   geometry_complete=valid,high_support=high,rule_threshold=cut)
    members.to_csv(folder/"twins.tsv.gz",sep="\t",index=False,compression="gzip")
    rows["twin_geometry"].append(dict(variables="; ".join(details),reference_families=len(ref),
        valid_reference_families=int(valid[ref].sum()),gate_N=int(gate.sum()),threshold=cut,
        gate_coverage=float(high[gate].mean()),max_risk_donors=32,prior_strength=10,
        caliper_in_reference_SD=1.5,assay_observed_fraction=.5))
    time=d.icd_t2e.to_numpy(float)
    event=d.icd_state.eq("incident").to_numpy(int)
    y=np.zeros(len(d),int); w=np.zeros(len(d))
    try:
        km=CensoringKM().fit(time[fit & broad],event[fit & broad],HORIZON,.01)
        y[broad],w[broad]=km.labels_weights(time[broad],event[broad])
    except ValueError as exc:
        if "Insufficient training censoring support" not in str(exc):raise
        status("risk",str(exc));return finish()
    profiles_out.update(twin_policy(d, clin_x, full_x, geo, sex, valid, ref, gate, fit, test,
                                    broad, y, w, folder, cores, seed, reps,
                                    n_assay_axes=sum(int(v.split("=")[1]) for v in details if "_PCs=" in v)))
    for tag,mask in (("fit",fit),("gate",gate),("test",test)):
        for risk,cohort in (("broad",broad),("clean",clean)):
            for name,level in (("all",np.ones(len(d),bool)),("high",high),("low",~high)):
                m=mask & cohort & level
                rows["twin_counts"].append(dict(split=tag,cohort=risk,support=name,N=int(m.sum()),
                    denominator=int((mask & cohort).sum()),geometry_complete=int((m & valid).sum()),
                    known_10y_N=int((m & (w>0)).sum()),cases_10y=int((m & (w>0) & (y==1)).sum()),
                    p25=np.quantile(count[m],.25) if m.any() else np.nan,
                    median=np.median(count[m]) if m.any() else np.nan,p75=np.quantile(count[m],.75) if m.any() else np.nan))
    query=np.flatnonzero(test & broad & (w>0))
    preds={}; train_ns={}; residual_ns={}
    def enough(m):return min((y[m]==0).sum(),(y[m]==1).sum())>=5
    for arm,include in (("broad",broad),("clean",clean),("clean_high",clean & high)):
        use=fit & include & (w>0)
        if not enough(use) or not len(query):
            status("risk_"+arm,"insufficient_known_cases_or_controls",train_N=int(use.sum()));continue
        train_ns[arm]=int(use.sum())
        base=fitted(clin_x,use,y,w,query)
        preds[arm,"clinical_ridge"]=base
        donor_mask=gate & include & (w>0) & valid
        donor_rows=np.flatnonzero(donor_mask)
        out_sample=fitted(full_x,use,y,w,np.r_[query,donor_rows])
        molecular=out_sample[:len(query)]
        preds[arm,"clinical_omics_ridge"]=molecular
        # Gate outcomes are opened only after the support cut and the ridge model are frozen.
        # Estimate the molecular model's out-of-family errors, then borrow those errors locally.
        residual=np.zeros(len(d))
        residual[donor_rows]=y[donor_rows]-out_sample[len(query):]
        residual_ns[arm]=len(representatives(d,donor_mask))
        if not twin_available:continue
        preds[arm,"omics_ridge_residual_twins"]=neighbor_risk(
            d,geo,sex,valid,donor_mask,query,residual,w,molecular,cores,residual=True)
        preds[arm,"twins"]=neighbor_risk(d,geo,sex,valid,use,query,y,w,base,cores)
    from timing_study import support_curve
    profiles_out["twin_coverage_curve"]=support_curve(d,gate,valid,count,test,clean,query,y,w,preds)
    scopes={"broad_all":np.ones(len(query),bool),"clean_all":clean[query],
            "clean_high":(clean & high)[query],"clean_low":(clean & ~high)[query]}
    for scope,m in scopes.items():
        q=query[m]
        if not enough(q):
            status(scope,"insufficient_test_cases_or_controls",N=len(q)); continue
        for (arm,model),scores in preds.items():
            p=scores[m]; val=metrics(y[q],w[q],p,*auc_layout(p))
            rows["fit_test"].append(dict(test_set=scope,train_set=arm,model=model,train_N=train_ns[arm],
                residual_donor_families=residual_ns[arm] if model=="omics_ridge_residual_twins" else 0,
                test_known_N=len(q),test_cases=int(y[q].sum()),**dict(zip(METRICS,val))))
        def pair(label,a,b):
            if a not in preds or b not in preds:return
            results=compare(y[q],w[q],d.group.to_numpy()[q],preds[a][m],preds[b][m],reps,label,
                            "/".join(a),"/".join(b))
            rows["contrasts"].extend(dict(item,test_set=scope) for item in results)
        for model in ("clinical_ridge","clinical_omics_ridge","twins","omics_ridge_residual_twins"):
            pair("H1_remove_ambiguous",("broad",model),("clean",model))
            if scope.startswith("clean"):
                pair("H2_remove_low_support_train",("clean",model),("clean_high",model))
        if scope.startswith("clean"):
            pair("strong_model_neighbor_increment",("clean","clinical_omics_ridge"),("clean","omics_ridge_residual_twins"))
            pair("ABM_vs_molecular_ridge",("clean","clinical_omics_ridge"),("clean","twins"))
    if all(("clean",m) in preds for m in ("clinical_ridge","clinical_omics_ridge","twins","omics_ridge_residual_twins")):
        for target,pop in (("all_clean",clean),("complete_twin_coordinates",clean & valid)):
            results=risk_standardized(d,query,pop,high,y,w,preds,reps,seed)
            rows["selection"].extend(dict(row,eligible_set=target) for row in results)
    if ("clean","twins") in preds:
        pd.DataFrame(dict(eid=d.eid.to_numpy()[query],group=d.group.to_numpy()[query],y=y[query],w=w[query],
                          clean=clean[query],high=high[query],twins=preds["clean","twins"])).to_csv(
                folder/"risk.tsv.gz",sep="\t",compression="gzip",index=False,float_format="%.17g")
    status("risk","evaluated" if rows["fit_test"] else "no_evaluable_test_set",horizon_years=HORIZON,
           bootstrap_draws=reps)
    return finish()


def risk_standardized(d,q,clean,high,y,w,preds,reps,seed):
    """Compare high vs low on the fixed clean-trained models within baseline risk deciles."""
    keep=clean[q]
    if not keep.any():return []
    risk=preds["clean","clinical_ridge"][keep]
    edges=np.unique(np.quantile(risk,np.arange(1,10)/10))
    bins=np.searchsorted(edges,risk,side="right")
    ix=q[keep]; nbin=len(edges)+1
    h=high[ix]; weight=w[ix]
    mass_h=np.bincount(bins[h],weights=weight[h],minlength=nbin)
    mass_l=np.bincount(bins[~h],weights=weight[~h],minlength=nbin)
    overlap=(mass_h>0)&(mass_l>0)
    if not overlap.any():return []
    # Target the pooled distribution on common support. Keep this target fixed in resamples.
    target=(mass_h+mass_l)[overlap]; target/=target.sum()
    level=bins+nbin*h.astype(int)
    _,family=np.unique(d.group.to_numpy()[ix],return_inverse=True)
    out=[]
    for label in ("twins","clinical_omics_ridge","omics_ridge_residual_twins"):
        err=(preds["clean",label][keep]-y[ix])**2
        def delta(weights):
            total=np.bincount(level,weights=weights,minlength=2*nbin).reshape(2,nbin)[:,overlap]
            if (total<=0).any():return np.nan
            sums=np.bincount(level,weights=weights*err,minlength=2*nbin).reshape(2,nbin)[:,overlap]
            return np.diff((sums/total)@target)[0]
        blocks=family.max()+1; rng=np.random.default_rng(seed); boot=[]
        for _ in range(reps):
            freq=np.bincount(rng.integers(blocks,size=blocks),minlength=blocks)
            boot.append(delta(weight*freq[family]))
        vals=np.asarray(boot); vals=vals[np.isfinite(vals)]
        lo,hi=np.quantile(vals,[.025,.975]) if len(vals)>=max(20,.8*reps) else (np.nan,np.nan)
        ok=overlap[bins]
        out.append(dict(model=label,contrast="high_minus_low_risk_standardized_Brier",difference=delta(weight),
               lower=lo,upper=hi,valid_bootstraps=len(vals),overlap_strata=int(overlap.sum()),
               high_known_N=int((h & ok).sum()),low_known_N=int((~h & ok).sum()),
               high_cases=int(y[ix][h & ok].sum()),low_cases=int(y[ix][~h & ok].sum()),
               clean_known_N=len(ix),standardization="pooled clinical-risk deciles on shared support"))
    return out


def load_roles(a):
    phe=Path(a.ygb_phe)
    group_file=a.group_file or (None if a.group_col else str(phe/"rap/raw/ygb_kinship_groups.tsv"))
    ensure_roster(ygb_phe=phe,output=a.roster,seed=a.seed,group_file=group_file or "",
                  group_col=a.group_col or "",r_bin=a.r_bin)
    rec=roster_record(a.roster)
    roles=read_table(a.roster)[["eid","role"]]
    if rec.get("group_file"):
        families=_read_group_file(rec["group_file"],a.r_bin)[["eid","group"]]
    else:
        allrds=phe/"Rdata/all.rds"
        families=_cohort_projection(allrds,sha(allrds),a.r_bin,rec["group_col"])
    roles=roles.merge(families,on="eid",validate="one_to_one",how="left")
    if (roles.group.isna().any() or not roles.role.isin(["training","test"]).all()
            or roles.groupby("group").role.nunique().max()>1):
        raise ValueError("Invalid family assignments for the frozen C1 split")
    return roles,rec


def load_assay(phe,layer,folder,r_bin):
    folder.mkdir()
    subprocess.run([r_bin,str(HERE/"timing_matrix.R"),str(phe/"Rdata"/(layer+".rds")),str(folder)],check=True)
    ids=pd.read_csv(folder/"ids.txt",header=None,dtype=str).iloc[:,0]
    names=(folder/"features.txt").read_text().splitlines()
    raw=np.memmap(folder/"baseline.f32",dtype="<f4",mode="r",shape=(len(ids),len(names)),order="F")
    observed=np.zeros(len(ids),bool)
    for j in range(0,len(names),32):observed|=np.isfinite(raw[:,j:j+32]).any(axis=1)
    index=pd.Series(np.arange(len(ids))[observed],index=ids[observed],name=layer)
    if not index.index.is_unique:raise ValueError("Duplicate assay IDs")
    return index,names,raw


def run(a):
    base=Path(a.trait_dir); dest=base/"main/c1_timing_twins"
    tmp=base/"tmp/c1_timing_twins"; qc=base/"qc/c1_timing_twins"
    for p in (dest,tmp,qc):p.mkdir(parents=True,exist_ok=True)
    meta=json.loads(Path(a.snapshot).with_name("manifest.json").read_text())
    hashes={r["dx"]:r["endpoint_sha256"] for r in meta["counts"]}
    layers=list(dict.fromkeys(a.layers.split(",")))
    from full_followup import LAYERS, run_full, scope
    if not layers or set(layers)-set(LAYERS):raise ValueError("Unknown molecular layer")
    views=[*layers]+[v for v in ("prot_met","met_bbc") if set(v.split("_")).issubset(layers)]
    needed={"eid","age","sex","center","drug.lipid","baseline_lipid_i0","icd_days","ref_days","icd_state",
            "ref_state","icd_t2e","any.source.b+1","excl.any.b+1_state","any_early_days","any_first_days","any_followup_days",
            "any_prior","any_undated","source_first_span_days","any_near_before_days",*ROUTINE,*BEHAVIORS}
    with file_lock(qc/"study.lock"),tempfile.TemporaryDirectory(dir=tmp) as td,threadpool_limits(limits=a.cores):
        work=Path(td); assays={}; roles,rec=load_roles(a)
        d=pd.read_csv(a.snapshot,sep="\t",usecols=lambda c:c in needed or c.startswith("src_") or c=="any_early_sources",dtype={"eid":str})
        required_sources={"src_icd10_days","src_icd10_undated","src_gp_days","src_srd_days"}
        if required_sources.difference(d.columns):
            raise ValueError("The AOD snapshot predates the four-group study. Run yy.sh run to regenerate it.")
        all_dates=d.merge(roles,on="eid",how="left",validate="one_to_one")
        d=all_dates[all_dates.role.notna()].reset_index(drop=True)
        code={f:sha(HERE/f) for f in ("c1_timing_twins.py","timing_study.py","timing_matrix.R",
                                        "paper_history.py","abm.py","c1_protocol.py",
                                        "paper_history.py","c1_timing_twins.py","timing_study.py","c1_twin_policy.py","paper_history.py","paper_lasso.R","c1_twin_policy.py")}
        sources={}
        for layer in layers:
            source=Path(a.ygb_phe)/"Rdata"/(layer+".rds"); stat=source.stat()
            sources[layer]=[str(source.resolve()),stat.st_size,stat.st_mtime_ns]
            assays[layer]=load_assay(Path(a.ygb_phe),layer,work/layer,a.r_bin)
        inventory=pd.read_csv(work/"bbc/bbc_fields.tsv",sep="\t") if "bbc" in layers else pd.DataFrame(columns=["field","block","use"])
        extra={n:sha(HERE/n) for n in ("full_followup.py","cad_history_duration.py","bbc_fields.R","read_biomarkers.R")}
        full_spec=[base.name,meta["endpoint_sha256"],rec["roster_sha256"],scope(layers),a.time_bins,a.bootstrap,a.seed,code,extra,sources]
        signature=hashlib.sha256(json.dumps(full_spec,sort_keys=True).encode()).hexdigest()
        full_signature=signature
        run_full(all_dates,assays,inventory,base,a.time_bins,a.bootstrap,a.seed,full_signature,
                 dict(trait=base.name,snapshot_sha256=meta["endpoint_sha256"],roster_sha256=rec["roster_sha256"]),a.replace!="FALSE")
        if "bbc" in assays:
            ids,names,raw=assays["bbc"]
            picked=inventory.loc[inventory.use.eq("primary blood"),"field"]
            ix=np.flatnonzero(np.isin(names,picked))
            if not len(ix):raise ValueError("bbc.rds contains no numeric baseline blood assays")
            blood=np.asarray(raw[:,ix],dtype=np.float32)
            observed=np.isfinite(blood).any(axis=1)
            assays["bbc"]=(ids[observed[ids.to_numpy()]],np.asarray(names)[ix].tolist(),blood)
        for view in views:
            parts=view.split("_"); folder=work/("study_"+view);folder.mkdir()
            assay_files={k:sources[k] for k in parts}
            spec=[base.name,view,meta["endpoint_sha256"],rec["roster_sha256"],a.seed,a.bootstrap,code,assay_files,
                  os.getenv("LE8_TREATMENT_BASELINE_CONFIRMED","")]
            if "bbc" in parts:spec.append(extra["bbc_fields.R"])
            signature=hashlib.sha256(json.dumps(spec,sort_keys=True).encode()).hexdigest()
            if a.replace=="FALSE" and (dest/(view+".xlsx")).is_file():
                last=pd.read_excel(dest/(view+".xlsx"),sheet_name="provenance").iloc[0]
                if last.get("fit_signature")==signature:
                    private=json.loads(last["private_hashes"])
                    if all((tmp/name).is_file() and sha(tmp/name)==value for name,value in private.items()):
                        print(f"[C1] reuse {base.name} {view}",flush=True);continue
            frame=d
            for k in parts:frame=frame.merge(assays[k][0],left_on="eid",right_index=True,validate="one_to_one")
            frame=frame.reset_index(drop=True)
            print(f"[C1] {base.name} {view} assay/phenotype/family overlap N={len(frame)}",flush=True)
            if len(frame) and not frame.icd_state.eq("unavailable").all():
                mats={k:assays[k][2][frame[k].to_numpy()] for k in parts}
                screen_path=tmp/"met_screen_LOCAL_ONLY.tsv.gz"
                screen=pd.read_csv(screen_path,sep="\t",dtype={"eid":str},float_precision="round_trip") if view=="prot_met" and screen_path.is_file() else None
                tables=study(frame,mats,{k:assays[k][1] for k in parts},folder,a.seed,a.cores,a.bootstrap,trait=base.name,r_bin=a.r_bin,met_screen=screen)
                del mats
            else:tables={"study_status":pd.DataFrame([dict(analysis="study",status="no_overlap_or_ICD_unavailable")])}
            tables.setdefault("history_twins", pd.DataFrame([{"status": "no_overlap_or_ICD_unavailable"}]))
            local=[("history_twins.tsv.gz",view+"_history_twins_LOCAL_ONLY.tsv.gz"),("policy.tsv.gz",view+"_policy_LOCAL_ONLY.tsv.gz"),("scores.tsv.gz",view+"_profile_scores_LOCAL_ONLY.tsv.gz"),
                   ("four_scores.tsv.gz",view+"_four_group_scores_LOCAL_ONLY.tsv.gz"),
                   ("predictivity.tsv.gz",view+"_predictivity_LOCAL_ONLY.tsv.gz"),
                   ("twins.tsv.gz",view+"_twins_LOCAL_ONLY.tsv.gz"),("risk.tsv.gz",view+"_risk_LOCAL_ONLY.tsv.gz")]
            if view=="met":
                local.extend([("met_screen.tsv.gz","met_screen_LOCAL_ONLY.tsv.gz"),("original_scores.tsv.gz","met_original_profiles_LOCAL_ONLY.tsv.gz")])
            if view in ("prot","met","bbc"):
                local.append(("icd_first.tsv.gz",view+"_icd_first_LOCAL_ONLY.tsv.gz"))
            private={target:sha(folder/source) for source,target in local if (folder/source).is_file()}
            tables["provenance"]=pd.DataFrame([dict(trait=base.name,layer=view,dx="icd",seed=a.seed,bootstrap_draws=a.bootstrap,
                    snapshot_sha256=meta["endpoint_sha256"],roster_sha256=rec["roster_sha256"],icd_sha256=hashes["icd"],
                    **{"excl.any.b+1_sha256":hashes["excl.any.b+1"]},cohort_N=len(d),assay_overlap_N=len(frame),protocol="paper_history_twins_v4",
                    fit_signature=signature,private_hashes=json.dumps(private,sort_keys=True))])
            staged=folder/"study.xlsx"
            with pd.ExcelWriter(staged,engine="openpyxl") as book:
                for key,tbl in tables.items():tbl.to_excel(book,sheet_name=key,index=False,freeze_panes=(1,0))
            for source,target in local:
                if target in private:
                    (folder/source).chmod(0o600);os.replace(folder/source,tmp/target)
                else:(tmp/target).unlink(missing_ok=True)
            os.replace(staged,dest/(view+".xlsx"))
            print(f"[C1] published {dest/(view+'.xlsx')}",flush=True)
        if base.name=="cvd_cad" and {"met","bbc"}.issubset(layers):
            import sys
            fixed=base/"main/full_followup"/(scope(layers)+"_fixed")
            staged=work/"fixed_duration";staged.mkdir()
            archived=tmp/"met_four_group_scores_LOCAL_ONLY.tsv.gz"
            receipt=fixed/"fit.json"
            if a.replace=="FALSE" and receipt.is_file():
                cache=json.loads(receipt.read_text())
                if cache.get("signature")==full_signature and all((fixed/k).exists() and sha(fixed/k)==v for k,v in cache["files"].items()):
                    print("[YY] reuse CAD fixed-duration sensitivity report",flush=True);return
            if not archived.exists():
                (staged/"fixed_status.txt").write_text("Earlier ICD-anchor fit unavailable in this cohort.\n")
            else:
                subprocess.run([sys.executable,str(HERE/"cad_history_duration.py"),"--analysis-root",str(base.parent),
                    "--out",str(staged/"CAD_history_duration.xlsx"),"--figure",str(staged/"CAD_history_duration.pdf"),
                    "--ygb-phe",str(Path(a.ygb_phe).resolve()),"--yy-dir",str(HERE.parent),"--snapshot",str(a.snapshot),
                    "--projection-families",str(base/"tmp/full_followup"/(scope(layers)+"_scores_LOCAL_ONLY.tsv.gz")),
                    "--r-bin",a.r_bin,"--cores",str(a.cores),"--temp-dir",str(work)],check=True)
            files={item.name:sha(item) for item in staged.iterdir()}
            (staged/"fit.json").write_text(json.dumps(dict(signature=full_signature,files=files)))
            backup=work/"old_fixed"
            if fixed.exists():os.replace(fixed,backup)
            try:os.replace(staged,fixed)
            except BaseException:
                if backup.exists():os.replace(backup,fixed)
                raise


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("trait-dir","snapshot","ygb-phe","roster","layers","r-bin"):p.add_argument("--"+key,required=True)
    p.add_argument("--group-file");p.add_argument("--group-col")
    p.add_argument("--replace",choices=["TRUE","FALSE"],default="TRUE")
    p.add_argument("--cores",type=int,default=1);p.add_argument("--seed",type=int,default=2026)
    p.add_argument("--bootstrap",type=int,default=1000)
    p.add_argument("--time-bins",type=int,choices=range(2,11),default=4)
    args=p.parse_args()
    if args.bootstrap<20 or args.cores<1:p.error("Need >=20 family draws and >=1 CPU")
    run(args)
