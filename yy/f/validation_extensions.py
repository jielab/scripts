"""Held-out sensitivity analyses for recorded disease history and neighbor coverage."""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score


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
