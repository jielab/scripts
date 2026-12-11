"""Aggregate plotting data for the YY manuscript. No identifiers are exported."""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from paper_dates import INTERVALS, SOURCES

# Clinically recognizable measurements spanning different parts of the assay.
MARKERS = {
    "ApoB":"Apolipoprotein B","Remnant_C":"Remnant cholesterol","Clinical_LDL_C":"LDL cholesterol",
    "ApoA1":"Apolipoprotein A1","IDL_PL":"IDL phospholipids","Total_TG":"Total triglycerides",
    "XS_VLDL_TG":"XS-VLDL triglycerides","XS_VLDL_TG.pct":"XS-VLDL triglyceride %",
    "Omega_3.pct":"Omega-3 fatty acid %","GlycA":"Glycoprotein acetyls","Glu":"Glucose",
    "Lactate":"Lactate","Pyruvate":"Pyruvate","BHB":"3-Hydroxybutyrate",
    "Phe":"Phenylalanine","Tyr":"Tyrosine","Gly":"Glycine","Creatinine":"Creatinine"}
PATHWAYS = [
    ("Lipoprotein remodeling","S_VLDL_C","Small VLDL-C","hsa04979"),
    ("Lipoprotein remodeling","IDL_C","IDL-C","hsa04979"),("Lipoprotein remodeling","L_LDL_C","Large LDL-C","hsa04979"),
    ("Glycolysis","Glu","Glucose","hsa00010"),("Glycolysis","Pyruvate","Pyruvate","hsa00010"),
    ("Glycolysis","Lactate","Lactate","hsa00010"),("Ketone bodies","BHB","3-Hydroxybutyrate","M00088"),
    ("Ketone bodies","Acetoacetate","Acetoacetate","M00088"),("Ketone bodies","Acetone","Acetone","M00088"),
    ("Aromatic amino acids","Phe","Phenylalanine","hsa00360"),("Aromatic amino acids","Tyr","Tyrosine","hsa00360")]


def record_panels(d, patterns):
    early=d.loc[d.icd_state.eq("incident") & d.any_followup_days.ge(0) & d.icd_days.between(1,365)]
    prior_rx=early.src_lipid_rx_days.le(0)
    prior_ref=early.ref_state.eq("prevalent")
    flow=pd.DataFrame(dict(rx=np.where(prior_rx,"Prior lipid Rx","No prior Rx recorded"),
                           history=np.where(prior_ref,"Baseline REF","Other REF status"),
                           hospital=np.where(early.icd_days.le(90),"Days 1–90","Days 91–365")))
    flow=flow.value_counts().rename("N").reset_index()
    # Select recurrent binned histories within REF strata; never select individuals by model score.
    rows=[]
    for label,group in patterns.groupby("REF_history",sort=True):
        group=group[group.N.ge(5)].sort_values(["N",*SOURCES],ascending=[False]+[True]*len(SOURCES))
        chosen=set()
        for candidates in [group,group[group.GP.ne("Undated")],group[group["Lipid Rx"].isin(INTERVALS[:4])],group]:
            extra=candidates[~candidates.index.isin(chosen)].head(1)
            if len(extra):chosen.add(extra.index[0])
        for i,r in group.loc[group.index.isin(chosen)].iterrows():
            row=len(rows)//len(SOURCES)+1
            for source in SOURCES:
                bin_name=r[source]
                rows.append(dict(row=row,REF_history=label,N=r.N,source=source,interval=bin_name,
                                 time_bin=INTERVALS.index(bin_name)-3 if bin_name in INTERVALS else np.nan))
    cols=["row","REF_history","N","source","interval","time_bin"]
    times={s:early[col].where(early[col].le(early.any_followup_days)) for s,col in SOURCES.items()}
    pairs=[]
    for left,x in times.items():
        for right,y in times.items():
            gap=(x-y).dropna()/365.25
            pairs.append(dict(row=left,column=right,both_dated=len(gap),eligible=len(early),
                              median_years=gap.median() if len(gap) else np.nan,
                              q25_years=gap.quantile(.25) if len(gap) else np.nan,
                              q75_years=gap.quantile(.75) if len(gap) else np.nan,
                              same_day=int(gap.eq(0).sum()),
                              cross_baseline=int(((x.le(0) & y.gt(0)) | (y.le(0) & x.gt(0))).sum())))
    return dict(example_histories=pd.DataFrame(rows,columns=cols),record_flow=flow,date_pairs=pd.DataFrame(pairs))


def molecular_panels(features):
    z=features.loc[features.group.eq("REF_prior")].copy()
    z["q"]=z.get("FDR",np.nan);z["minus_log10_q"]=-np.log10(z.q.clip(lower=np.finfo(float).tiny))
    z["direction"]=np.select([z.q.lt(.05)&z.mean_z_vs_no_prior.lt(0),z.q.lt(.05)&z.mean_z_vs_no_prior.gt(0),
                              z.q.isna()],["Lower","Higher","Untested"],default="Other")
    z["display"]=z.feature.map(MARKERS)
    mat=(features[features.feature.isin(MARKERS)]
         .pivot(index="feature",columns="group",values="mean_z_vs_no_prior")
         .reindex(columns=["REF_prior","GP_prior","SRD_prior"]).reindex(MARKERS))
    # Cluster on definition-level effect sizes. Discard entirely unavailable source columns for distances.
    coords=mat.dropna(axis=1,how="all").dropna()
    order=list(coords.index)
    if len(order)>1 and coords.shape[1]:
        order=list(coords.index[leaves_list(linkage(coords,method="average",metric="euclidean",optimal_ordering=True))])
    order += [k for k in mat.index if k not in order]
    mat=mat.loc[order].rename_axis("feature").reset_index()
    mat["display"]=mat.feature.map(MARKERS)
    panel=pd.DataFrame(PATHWAYS,columns=["pathway","feature","display","KEGG"])
    panel=panel.merge(z[["feature","mean_z_vs_no_prior","q","N"]],on="feature",how="left",validate="1:1")
    return dict(volcano=z,cluster_effects=mat,pathway_nodes=panel)


def score_bands(q,reps,seed):
    edges=np.linspace(0,1,6)
    band=np.clip(np.searchsorted(edges,q.score,side="right")-1,0,4)
    fam=pd.factorize(q.family)[0];nf=len(np.unique(fam))
    bins=np.bincount(5*fam+band,minlength=5*nf).reshape(nf,5)
    pos=np.bincount(5*fam+band,weights=q.positive,minlength=5*nf).reshape(nf,5)
    rng=np.random.default_rng(seed);values=[]
    for _ in range(reps):
        m=np.bincount(rng.integers(nf,size=nf),minlength=nf)
        denom=m@bins
        values.append(np.divide(m@pos,denom,out=np.full(5,np.nan),where=denom>0))
    n=bins.sum(axis=0);p=pos.sum(axis=0)
    ci=[]
    for j,col in enumerate(np.array(values).T):
        good=col[np.isfinite(col)]
        # Degenerate all-positive or all-negative resamples give no informative interval.
        ci.append(np.quantile(good,[.025,.975]) if 0<p[j]<n[j] and len(good)>=max(20,.8*reps) else [np.nan,np.nan])
    return pd.DataFrame(dict(left=edges[:-1],right=edges[1:],N=n,positive=p.astype(int),
                      fraction=np.divide(p,n,out=np.full(5,np.nan),where=n>0),lower=np.array(ci)[:,0],upper=np.array(ci)[:,1]))


def twin_panels(z,known,reps,seed):
    out=[]; w=known.w.to_numpy(); y=known.y.to_numpy()
    # These absolute cutoffs are descriptive sensitivity analyses; no threshold is optimized on test loss.
    for threshold in [0,1,4,16,64,256,1024,4096]:
        included=z.post_complete & z.post_count.ge(threshold)
        use=known.post_complete & known.post_count.ge(threshold)
        if not included.any():continue
        row=dict(min_twins=threshold,eligible=len(z),retained=int(included.sum()),coverage=included.mean(),
                 known=int(use.sum()),cases=int(y[use].sum()),all_cases=int(y.sum()),case_coverage=y[use].sum()/y.sum() if y.sum() else np.nan)
        for name,p in [("molecular","molecular_risk"),("twin","neighbor_risk"),("blend","blended_risk")]:
            row[name+"_Brier"]=np.average((known[p][use]-y[use])**2,weights=w[use]) if use.any() else np.nan
        row["observed_risk"]=np.average(y[use],weights=w[use]) if use.any() else np.nan
        out.append(row)
    cells=[]
    for (level,rb),v in known.groupby(["level","post_bin"]):
        cells.append(dict(level=level,risk_bin=rb,N=len(v),cases=int(v.y.sum()),weight=v.w.sum(),
            observed_loss=np.average(v.loss,weights=v.w),risk_only_forecast=np.average(v.risk_only_loss,weights=v.w),
            twin_support_forecast=np.average(v.support_expected_loss,weights=v.w)))
    # How well can a baseline score forecast the *individual realized squared error*?
    # All predictors here were frozen in the original development sample.
    ids=pd.factorize(known.group)[0];nf=ids.max()+1
    base=(known.risk_only_loss-known.loss)**2
    alt=(known.support_expected_loss-known.loss)**2
    block=np.vstack([np.bincount(ids,weights=w*v,minlength=nf) for v in (np.ones(len(w)),base,alt)])
    total=block.sum(axis=1);rng=np.random.default_rng(seed)
    diff=[]
    for _ in range(reps):
        m=np.bincount(rng.integers(nf,size=nf),minlength=nf)
        s=block@m; diff.append((s[2]-s[1])/s[0])
    lo,hi=np.quantile(diff,[.025,.975])
    forecast=pd.DataFrame([dict(known=len(w),families=nf,events=int(y.sum()),risk_only_MSE=total[1]/total[0],
         twin_support_MSE=total[2]/total[0],difference=(total[2]-total[1])/total[0],lower=lo,upper=hi,draws=reps)])
    return dict(twin_coverage=pd.DataFrame(out),loss_forecast_cells=pd.DataFrame(cells),loss_forecast_test=forecast)
