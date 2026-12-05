"""Link six frozen endpoint analyses by participant. Only aggregate results leave this module."""
import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from ehj_tables import file_sha, private

TRAITS = ("cvd_cad","mi","cvd_afib","cvd_hfail","cvd_pad","cvd_stroke_i")
CAD=TRAITS[0]
NAMES=dict(zip(TRAITS,["CAD","MI","AF","HF","PAD","Ischemic stroke"]))


def rank_statistics(score, y, w):
    """Tied-score IPCW AUC and step-function average precision, following LE8 c1_evaluation."""
    order=np.argsort(-score,kind="stable")
    starts=np.r_[0,np.flatnonzero(np.diff(score[order]))+1]
    pos=np.add.reduceat((w*y)[order],starts)
    neg=np.add.reduceat((w*(1-y))[order],starts)
    p,n=pos.sum(),neg.sum()
    if min(p,n)<=0:return np.nan,np.nan,np.full(len(y),np.nan)
    cum_pos,cum_neg=np.cumsum(pos),np.cumsum(neg)
    v_case=(n-cum_neg+.5*neg)/n
    v_control=(cum_pos-.5*pos)/p
    auc=pos@v_case/p
    ap=pos@(cum_pos/(cum_pos+cum_neg))/p
    # Influence of an observation on the weighted empirical two-sample U statistic.
    size=np.diff(np.r_[starts,len(order)])
    placement=np.where(y[order]==1,np.repeat(v_case,size),np.repeat(v_control,size))
    influence=np.empty(len(y))
    influence[order]=w[order]*(placement-auc)/np.where(y[order]==1,p,n)
    return auc,ap,influence


def history_auc(z, reps, seed):
    case=z.REF_prior.to_numpy(bool)
    pos,neg=int(case.sum()),int((~case).sum())
    info=dict(positive=pos,negative=neg,auc=np.nan,lower=np.nan,upper=np.nan,valid_draws=0)
    if min(z.loc[case,"family"].nunique(),z.loc[~case,"family"].nunique())<5:return info
    score=z.similarity_score.to_numpy()
    _,f=np.unique(z.family,return_inverse=True)
    nf=int(f.max()+1);rng=np.random.default_rng(seed)
    rank=np.argsort(-score,kind="stable")
    starts=np.r_[0,np.flatnonzero(np.diff(score[rank]))+1]
    def estimate(m):
        w=m[f][rank]
        p=np.add.reduceat(w*case[rank],starts);n=np.add.reduceat(w*(~case[rank]),starts)
        return p@(n.sum()-np.cumsum(n)+.5*n)/(p.sum()*n.sum()) if p.sum() and n.sum() else np.nan
    point=estimate(np.ones(nf))
    draws=np.array([estimate(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)])
    valid=draws[np.isfinite(draws)]
    ci=np.quantile(valid,[.025,.975]) if len(valid)>=max(20,.8*reps) else [np.nan]*2
    return dict(info,auc=point,lower=ci[0],upper=ci[1],valid_draws=len(valid))


def read_disease(root,trait):
    base=root/trait
    with pd.ExcelFile(base/"main/c1_timing_twins/met.xlsx") as book:
        prov=book.parse("provenance").iloc[0]
        if prov.trait!=trait or prov.layer!="met":raise ValueError(f"Incorrect provenance in {trait}")
        sums={s:book.parse(s) for s in ["four_groups","density_gradient","density_contrast","history_increment"]}
    with pd.ExcelFile(base/"main/c1_timing_twins/prot_met.xlsx") as book:
        paired=book.parse("provenance").iloc[0]
        if (paired.trait,paired.layer,paired.roster_sha256,paired.snapshot_sha256)!=(trait,"prot_met",prov.roster_sha256,prov.snapshot_sha256):
            raise ValueError(f"Incompatible paired assay file in {trait}")
        sums["paired_screens"]=book.parse("lasso_differences")
        sums["screen_counts"]=book.parse("lasso_status")
    meta=json.loads((base/"aod/qc/dx_manifest.json").read_text())
    if meta["endpoint_sha256"]!=prov.snapshot_sha256:raise ValueError(f"Incompatible dates in {trait}")
    path=base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz"
    hsh=json.loads(prov.private_hashes)
    get=lambda tag,cols:private(base,"met_"+tag,hsh,["eid",*cols]).set_index("eid",verify_integrity=True)
    d=pd.read_csv(path,sep="\t",dtype={"eid":str},usecols=["eid","any_followup_days","icd_days","icd_state","ref_state","ref_days","baseline_lipid_i0"]).set_index("eid",verify_integrity=True)
    early=d.icd_state.eq("incident") & d.icd_days.between(1,365) & d.any_followup_days.ge(0)
    dates=pd.DataFrame(dict(early=early,day=d.icd_days,prior=d.ref_state.eq("prevalent"),
                           known=d.ref_state.isin(["prevalent","incident","control"]),lipid=d.baseline_lipid_i0))
    hist=get("four_group_scores",["family","REF_prior","no_prior_any_source","anchor_or_query","similarity_score"])
    hist=hist[hist.anchor_or_query.eq("first_year")]
    if not dates.loc[hist.index,"early"].all() or (hist.REF_prior & hist.no_prior_any_source).any():raise ValueError(f"History roster mismatch in {trait}")
    risk=get("risk",["group","y","w"])
    policy=get("policy",["post_complete","post_count","post_bin","molecular_risk"])
    if len(risk.index.difference(policy.index)) or (risk.w<=0).any() or not risk.y.isin([0,1]).all():raise ValueError(f"Incompatible risk projection in {trait}")
    q=policy.join(risk)
    if q.molecular_risk.isna().any() or not q.molecular_risk.between(0,1).all():raise ValueError(f"Invalid risk in {trait}")
    record=dict(trait=trait,met_signature=prov.fit_signature,paired_signature=paired.fit_signature,
        roster_sha256=prov.roster_sha256,endpoint_sha256=prov.snapshot_sha256,phenotype_file_sha256=file_sha(path),
        **{tag+"_sha256":hsh["met_"+tag+"_LOCAL_ONLY.tsv.gz"] for tag in ("risk","policy","four_group_scores")})
    return dates,hist,q,sums,record


def history_pairs(z, prior, known, trait, reps):
    """Partition all target-history case/control comparisons by the two CAD REF states."""
    z=z.loc[known].copy()
    if not len(z):return []
    prior=prior.reindex(z.index)
    result=[];case=z.REF_prior
    total=int(case.sum()*(~case).sum())
    for i in (0,1):
        for j in (0,1):
            mask=(case & prior.eq(bool(i))) | (~case & prior.eq(bool(j)))
            cells=z[mask]
            r=history_auc(cells,reps,2026)
            pairs=r["positive"]*r["negative"]
            point=np.nan
            if pairs:
                point=rank_statistics(cells.similarity_score.to_numpy(),cells.REF_prior.to_numpy(int),np.ones(len(cells)))[0]
            result.append(dict(trait=trait,case_CAD=i,control_CAD=j,positive=r["positive"],negative=r["negative"],
                 pairs=pairs,total_pairs=total,share=pairs/total if total else np.nan,
                 empirical_AUC=point,lower=r["lower"],upper=r["upper"],valid_draws=r["valid_draws"]))
    if total:
        overall=rank_statistics(z.similarity_score.to_numpy(),case.to_numpy(int),np.ones(len(z)))[0]
        reconstructed=sum(a["empirical_AUC"]*a["share"] for a in result if a["pairs"])
        if not np.isclose(overall,reconstructed):raise ValueError(f"Pair decomposition differs for {trait}")
    return result


def records_and_scores(dates,history,native,reps):
    audit=[];pairs=[];overlap=[];markers=[];groups=[];sub=[];decomposed=[]
    cad=dates[CAD]
    for t in TRAITS:
        a=dates[t];f=a.early
        audit.append(dict(trait=t,first_year=int(f.sum()),target_prior=int((f&a.prior).sum()),
             CAD_prior=int((f&cad.prior).sum()),both_prior=int((f&a.prior&cad.prior).sum()),
             CAD_only_prior=int((f&~a.prior&cad.prior&a.known).sum()),
             target_only_prior=int((f&a.prior&~cad.prior&cad.known).sum()),
             neither_prior=int((f&a.known&cad.known&~a.prior&~cad.prior).sum()),
             either_REF_unresolved=int((f&~(a.known&cad.known)).sum()),
             first_year_CAD=int((f&cad.early).sum()),same_ICD_day_CAD=int((f&cad.early&cad.day.eq(a.day)).sum())))
        h=history[t];h=h[h.REF_prior | h.no_prior_any_source].copy()
        c=cad.loc[h.index];other=dates["mi" if t==CAD else CAD].loc[h.index]
        if t!=CAD:decomposed.extend(history_pairs(h,c.prior,c.known,t,reps))
        for lab,mask in [("All",np.ones(len(h),bool)),("Without first-year counterpart",~other.early),
                         ("Baseline CAD REF negative",c.known & ~c.prior),("Baseline CAD REF positive",c.prior)]:
            s=h[mask];r=history_auc(s,reps,2026)
            sub.append(dict(trait=t,stratum=lab,counterpart="mi" if t==CAD else CAD,**r))
        for label,mask in [("Prior target REF",h.REF_prior),("No prior target record, CAD REF positive",h.no_prior_any_source & c.prior),
               ("No prior target record, CAD REF negative",h.no_prior_any_source & c.known & ~c.prior),
               ("No prior target record, CAD REF unresolved",h.no_prior_any_source & ~c.known)]:
            y=h.loc[mask,"similarity_score"];rx=a.loc[y.index,"lipid"]
            groups.append(dict(trait=t,history=label,N=len(y),median=y.median(),q25=y.quantile(.25),q75=y.quantile(.75),treated=int(rx.eq(1).sum()),treatment_known=int(rx.isin([0,1]).sum())))
        g=native[t]["four_groups"].set_index("group");v=g.loc["REF_prior"]
        if (int(v.N_outer_test),int(g.loc["no_prior_any_source","N_outer_test"]))!=(int(h.REF_prior.sum()),int(h.no_prior_any_source.sum())):raise ValueError(f"{t} held-out history totals differ")
        r=native[t]["density_contrast"].iloc[0]
        markers.append(dict(trait=t,positive=int(v.N_outer_test),negative=int(g.loc["no_prior_any_source","N_outer_test"]),
               auc=v.get("AUC_vs_no_prior",np.nan),auc_lo=v.get("AUC_lower",np.nan),auc_hi=v.get("AUC_upper",np.nan),
               native_delta=r.difference,native_lo=r.lower,native_hi=r.upper))
    for t,u in combinations(TRAITS,2):
        a,b=dates[t],dates[u];p=a.early&b.early
        pairs.append(dict(left=t,right=u,N_left=int(a.early.sum()),N_right=int(b.early.sum()),both=int(p.sum()),
                          left_first=int((p&(a.day<b.day)).sum()),same_day=int((p&(a.day==b.day)).sum()),right_first=int((p&(a.day>b.day)).sum())))
    flags=pd.DataFrame({t:d.early for t,d in dates.items()})
    for k,n in flags.sum(axis=1).value_counts().sort_index().items():overlap.append(dict(n_endpoints=int(k),participants=int(n)))
    return dict(dates=pd.DataFrame(audit),date_overlap=pd.DataFrame(pairs),multiplicity=pd.DataFrame(overlap),
                history_pairs=pd.DataFrame(decomposed),endpoint_estimates=pd.DataFrame(markers),history_subgroups=pd.DataFrame(sub),history_profiles=pd.DataFrame(groups))


def risk_transfer(q,ix,scope):
    rows=[];contrasts=[]
    for t in TRAITS:
        v=q[t].loc[ix];y=v.y.to_numpy(int);w=v.w.to_numpy(float);fam=pd.factorize(v.group)[0];nf=fam.max()+1
        results={}
        for s in TRAITS:
            auc,ap,inf=rank_statistics(q[s].loc[ix,"molecular_risk"].to_numpy(),y,w)
            results[s]=(auc,np.bincount(fam,weights=inf,minlength=nf))
            rows.append(dict(population=scope,outcome=t,score=s,N=len(ix),events=int(y.sum()),families=nf,
                       weighted_event_rate=np.average(y,weights=w),AUC=auc,average_precision=ap))
        if t!=CAD:
            diff=results[t][0]-results[CAD][0]
            se=np.sqrt(np.sum((results[t][1]-results[CAD][1])**2)*nf/(nf-1))
            z=norm.ppf(1-.05/10)
            contrasts.append(dict(population=scope,outcome=t,N=len(ix),events=int(y.sum()),own_minus_CAD=diff,SE=se,
                lower=diff-1.96*se,upper=diff+1.96*se,sim_lower=diff-z*se,sim_upper=diff+z*se))
    return rows,contrasts


def common_errors(q,ids,low,high,reps):
    count=q[CAD].loc[ids,"post_count"].to_numpy()
    groups=np.where(count<=low,0,np.where(count>high,1,-1))
    row=[];ranks=[];data=[]
    fam=pd.factorize(q[CAD].loc[ids,"group"])[0];nf=fam.max()+1
    for t in TRAITS:
        v=q[t].loc[ids];p=v.molecular_risk.to_numpy();bins=v.post_bin.to_numpy(int)
        y=v.y.to_numpy(int);w=v.w.to_numpy();err=(p-y)**2
        ranks.append(dict(trait=t,N=len(v),spearman_CAD_count=v.post_count.corr(pd.Series(count,index=ids),method="spearman")))
        for j,label in [(0,"Low"),(1,"High")]:
            m=groups==j
            def avg(x,mask):return np.average(x[mask],weights=w[mask]) if mask.any() else np.nan
            row.append(dict(trait=t,group=label,N=int(m.sum()),cases=int(y[m].sum()),observed=avg(y,m),Brier=avg(err,m),
                case_Brier=avg(err,m&(y==1)),noncase_Brier=avg(err,m&(y==0)),low_at_most=low,high_above=high))
        levels=[b for b in np.unique(bins) if all(np.sum((groups==j)&(bins==b))>=5 for j in (0,1))]
        use=(groups>=0)&np.isin(bins,levels)
        if not use.any():raise ValueError(f"No common risk strata for {t}")
        k=len(levels);b=np.searchsorted(levels,bins[use]);cell=b+k*groups[use]
        mass=np.bincount(b,weights=w[use],minlength=k);mass/=mass.sum()
        data.append((k,cell,mass,w[use],err[use],fam[use],int(use.sum())))
    def evaluate(m):
        values=[]
        for k,cell,mass,w,err,f,_ in data:
            wt=w*m[f];den=np.bincount(cell,weights=wt,minlength=2*k)
            if min(den)<=0:values.append(np.nan);continue
            means=(np.bincount(cell,weights=wt*err,minlength=2*k)/den).reshape(2,k)
            values.append((means[1]-means[0])@mass)
        return np.array(values)
    pt=evaluate(np.ones(nf));rng=np.random.default_rng(2026)
    draws=np.array([evaluate(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)])
    complete=draws[np.isfinite(draws).all(axis=1)]
    if len(complete)<max(20,.8*reps):raise ValueError("Insufficient shared bootstrap draws for error contrasts")
    se=complete.std(axis=0,ddof=1)
    ok=se>0
    critical=np.quantile(np.abs((complete[:,ok]-pt[ok])/se[ok]).max(axis=1),.95) if ok.any() else 0.
    contrast=[]
    for j,t in enumerate(TRAITS):
        lo,hi=np.quantile(complete[:,j],[.025,.975])
        contrast.append(dict(trait=t,N=len(ids),N_standardized=data[j][-1],risk_strata=data[j][0],families=nf,
            difference=pt[j],lower=lo,upper=hi,sim_lower=pt[j]-critical*se[j],sim_upper=pt[j]+critical*se[j],valid_draws=len(complete)))
    return dict(common_gradient=pd.DataFrame(row),count_concordance=pd.DataFrame(ranks),common_contrast=pd.DataFrame(contrast))


def collect_cross(root,reps):
    dates={};history={};q={};native={};prov=[]
    for t in TRAITS:
        dates[t],history[t],q[t],native[t],r=read_disease(root,t);prov.append(r)
        if t!=CAD and not dates[t].index.equals(dates[CAD].index):
            if len(dates[t].index.symmetric_difference(dates[CAD].index)):raise ValueError("Date audit populations differ")
            dates[t]=dates[t].reindex(dates[CAD].index)
    if len({r["roster_sha256"] for r in prov})!=1:raise ValueError("Family splits differ between endpoints")
    tabs=records_and_scores(dates,history,native,reps)
    common=q[CAD].index
    for t in TRAITS[1:]:common=common.intersection(q[t].index,sort=False)
    complete=np.ones(len(common),bool);known=complete.copy()
    for t in TRAITS:
        v=q[t].loc[common];complete &= v.post_complete.to_numpy(bool);known &= v.w.notna().to_numpy()
    for t in TRAITS[1:]:
        if not q[t].loc[common[known],"group"].equals(q[CAD].loc[common[known],"group"]):raise ValueError("Cross-outcome family mismatch")
    tabs["common_population"]=pd.DataFrame([dict(eligible_all=len(common),complete_all=int(complete.sum()),known_all=int(known.sum()),
          complete_known_all=int((complete&known).sum()),family_draws=reps)])
    bands=native[CAD]["density_gradient"].query("level>=0").sort_values("level")
    low=int(re.fullmatch(r"≤\s*(\d+)",bands.count_range.iloc[0])[1]);high=int(re.fullmatch(r">\s*(\d+)",bands.count_range.iloc[-1])[1])
    tabs.update(common_errors(q,common[complete&known],low,high,reps))
    transfer=[];contrasts=[]
    for scope,ids in [("Common known",common[known]),("Complete and known",common[known&complete])]:
        values,intervals=risk_transfer(q,ids,scope);transfer.extend(values);contrasts.extend(intervals)
    tabs.update(risk_matrix=pd.DataFrame(transfer),paired_rank=pd.DataFrame(contrasts),source_runs=pd.DataFrame(prov),
             screen_counts=pd.concat([native[t]["screen_counts"].assign(trait=t) for t in TRAITS],ignore_index=True),
             paired_screens=pd.concat([native[t]["paired_screens"].assign(trait=t) for t in TRAITS],ignore_index=True),
             history_increment=pd.concat([native[t]["history_increment"].assign(trait=t) for t in TRAITS],ignore_index=True))
    return tabs
