"""Fill editable manuscript and abstract files from the current study tables."""

# Link six frozen endpoint analyses by participant. Only aggregate results leave this module.
import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from ehj_tables import file_sha, private

TRAITS = ("cvd_cad","mi","cvd_afib","cvd_hfail","cvd_pad","stroke_i")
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


# Ehj article
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZIP_DEFLATED


EXTRA={
 "GraphicalAbstract":dict(title="Baseline metabolic history and prediction error among matched twins",
    legend="a, CAD history classification in held-out first-year cases, with and without first-year MI, using the full-anchor score. Whiskers are family-bootstrap 95% intervals. b, CAD Brier error at low and high matched twin count in the common six-outcome cohort. Results are shown for the entire count group and for participants who subsequently developed CAD.",tables=["history_subgroups","common_gradient","common_population"]),
 "Fig6":dict(title="Coronary overlap, history specificity and matched twin support across outcomes",
    legend="a, The denominator is all first-year hospital cases of each related outcome. The bars separate identical CAD and outcome record dates from two different first-year dates. b, Full-anchor MI scores in held-out first-year MI cases, by strictly prior MI REF or no prior MI record with and without baseline CAD REF. Points and lines give medians and interquartile ranges. c, Full-anchor discrimination of prior CAD or AF in all classifiable cases and after the indicated exclusion. Counts give prior-history and comparison cases. Whiskers are family-bootstrap 95% intervals. d, One low and one high CAD-derived matched twin count group are evaluated in the same complete participants with known ten-year status for all six outcomes. Each contrast uses endpoint-specific risk deciles and censoring weights. Inner and outer intervals are pointwise and simultaneous family-bootstrap 95% intervals.",tables=["dates","date_overlap","history_profiles","history_subgroups","common_contrast","common_population","common_gradient","count_concordance"]),
 "Figs16":dict(title="Which case–comparison pairs contribute to history discrimination?",
    legend="The first-year MI (a) and AF (b) analyses are partitioned by baseline CAD REF status in the history-positive case and in the history-negative comparator. Each point gives the fraction of these pairs ranked concordantly, with half credit for ties. The numbers on the left give the two group sizes and the fraction of all pairs. The weighted mean of the cell AUCs equals the overall empirical AUC. Repeated pairs share individuals. Whiskers resample whole families and are shown only for cells with at least five families on each side. The workbook reports all five secondary endpoints.",tables=["history_pairs","history_profiles","endpoint_estimates"]),
 "Figs13":dict(title="Case frequency and prediction error in the same twin-count groups",
    legend="The same two groups of participants are compared for each target outcome. Counts were fixed using CAD development data. Each endpoint uses its own model and censoring weights. Panels show ten-year event frequency (a), overall Brier score (b), mean squared error among future cases (c), and mean squared error among noncases (d). The latter two panels have different horizontal scales.",tables=["common_gradient","common_population","common_contrast","count_concordance"]),
 "Figs14":dict(title="Cross-outcome ranking by six frozen ten-year risk models",
    legend="a, Rows give the outcome and columns give the model used to rank participants. All cells use the same participants eligible with known ten-year status for all six analyses. b, The paired AUC difference compares the endpoint-specific ranking with the CAD model ranking for that endpoint. Whiskers are family-clustered Bonferroni 95% simultaneous intervals across five contrasts. Workbook sheets also give IPCW average precision, the weighted event rate and a complete-profile sensitivity analysis. These values evaluate rankings. A CAD probability cannot be read as an absolute risk of another disease.",tables=["risk_matrix","paired_rank","common_population"]),
 "Figs15":dict(title="History classification and protein-model screening across outcomes",
    legend="a, Paired change in AUC after adding the frozen metabolic score to age, sex and lipid treatment for classifying the recorded history of first-year cases. NE indicates that the estimate was unavailable. b, Paired change in ten-year clinical plus protein AUC on the common REF-eligible test sample after metabolic screening beyond REF. Each label gives the additional number of training exclusions. Whiskers are pointwise family-bootstrap 95% intervals conditional on the training sample. The workbook includes matched random removals and the all-ICD test set.",tables=["history_increment","paired_screens","screen_counts"])
}
TITLE="Baseline metabolomic profiles distinguish prevalent from incident coronary artery disease"


def save_word(template,target,fields):
    """The template uses one XML text run per token. Preserve native formatting and references."""
    with ZipFile(template) as src,ZipFile(target,"w",ZIP_DEFLATED) as out:
        for key in src.namelist():
            data=src.read(key)
            if key=="word/document.xml":
                text=data.decode()
                text=re.sub(r"\{\{(\w+)\}\}",lambda m:escape(str(fields[m[1]])),text)
                data=text.encode()
            out.writestr(key,data)


def make_article(stage,tabs,cad,legends,full_cad=None):
    def one(table,**conditions):
        v=table
        for name,value in conditions.items():v=v[v[name]==value]
        if len(v)!=1:raise ValueError(f"Expected one row for {conditions}, found {len(v)}")
        return v.iloc[0]
    def ci(x):return f"{x.auc:.3f} (95% CI {x.lower:.3f}–{x.upper:.3f})"
    def native(x):return f"{x.auc:.3f} (95% CI {x.auc_lo:.3f}–{x.auc_hi:.3f})"
    dates=tabs["dates"].set_index("trait");c=dates.loc[CAD];m=dates.loc["mi"];hf=dates.loc["cvd_hfail"]
    ep=tabs["endpoint_estimates"].set_index("trait");cs=ep.loc[CAD]
    sub=tabs["history_subgroups"];no_mi=one(sub,trait=CAD,stratum="Without first-year counterpart")
    no_cad=one(sub,trait="cvd_afib",stratum="Baseline CAD REF negative")
    mi=tabs["history_profiles"].query('trait=="mi"').set_index("history")
    mp,mc,mn=[mi.loc[s] for s in ["Prior target REF","No prior target record, CAD REF positive","No prior target record, CAD REF negative"]]
    hf_native=ep.loc["cvd_hfail"];hf_common=one(tabs["common_contrast"],trait="cvd_hfail")
    cp=tabs["common_population"].iloc[0];cc=tabs["common_contrast"]
    grid=tabs["common_gradient"];wide=grid.pivot(index="trait",columns="group",values=["Brier","case_Brier","observed"])
    lower=int((wide.Brier.High<wide.Brier.Low).sum());worse=int((wide.case_Brier.High>wide.case_Brier.Low).sum())
    crosszero=int(((cc.sim_lower<=0)&(cc.sim_upper>=0)).sum())
    counts=grid[grid.trait==CAD].set_index("group");cor=tabs["count_concordance"].query('trait!="cvd_cad"').spearman_CAD_count
    hinc=tabs["history_increment"];inc=one(hinc,trait=CAD,metric="AUC");afinc=one(hinc,trait="cvd_afib",metric="AUC")
    treatment=one(cad["conditional_auc"],contrast="Within treatment")
    flags=one(cad["threshold_cells"],treatment="All",flag=1)
    feat=cad["volcano"].set_index("feature");sc=tabs["screen_counts"]
    base=one(sc,trait=CAD,arm="ICD only");scr=one(sc,trait=CAD,arm="REF + metabolic screen")
    perf=cad["lasso_performance"]
    def val(k,test,arm):return one(perf,metric=k,test_set=test,arm=arm).estimate
    full="All ICD eligible";ref="REF baseline eligible";old="ICD only";new="REF + metabolic screen"
    stroke=one(tabs["paired_screens"],trait="stroke_i",test_set=ref,arm=new,reference="REF screen",metric="AUC")
    scstroke=one(sc,trait="stroke_i",arm=new)
    g=cad["density_gradient"].query('layer=="met" and level>=0').sort_values("level");lo,hi=g.iloc[0],g.iloc[-1]
    count=one(cad["density_contrast"],layer="met"); err=cad["loss_forecast_test"].iloc[0]
    pair=tabs["paired_rank"].query('population=="Common known"').set_index("outcome")
    pa,pmi=pair.loc["cvd_afib"],pair.loc["mi"]
    mult=tabs["multiplicity"];unique=int(mult.loc[mult.n_endpoints>0,"participants"].sum())
    repeated=int(mult.loc[mult.n_endpoints>1,"participants"].sum())
    cells=tabs["history_pairs"]
    shared=one(cells,trait="mi",case_CAD=1,control_CAD=1); different=one(cells,trait="mi",case_CAD=1,control_CAD=0)
    dates_text=f"Among {c.first_year:,} first-year CAD cases, {c.target_prior:,} ({100*c.target_prior/c.first_year:.1f}%) had a UK Biobank first-occurrence record for CAD on or before enrollment."
    extent=lambda n:"all six" if n==6 else f"{n} of six"
    f={}
    f["abstract_background"]="A first hospital diagnosis can follow earlier recognition of coronary artery disease (CAD). We examined whether baseline metabolites identify this history and whether the number of similar reference participants predicts the accuracy of ten-year risk estimates."
    f["abstract_methods"]="We linked six cardiovascular outcomes by participant in UK Biobank. Disease-specific metabolic scores were developed in temporally separated cases and evaluated in first-year cases from held-out families. A common CAD-derived matched twin count defined subgroups for six risk models."
    f["abstract_results"]=(f"{dates_text} The history score distinguished {cs.positive:.0f} cases with prior records from {cs.negative:.0f} comparison cases (AUC {cs.auc:.3f}, 95% CI {cs.auc_lo:.3f}–{cs.auc_hi:.3f}). After excluding first-year myocardial infarction (MI), AUC was {ci(no_mi)}. "
        f"Adding metabolites to age, sex and lipid treatment increased AUC from {inc.reference_value:.3f} to {inc.model_value:.3f}. Of {different.total_pairs:,.0f} pairs used to distinguish prior MI, {100*different.share:.1f}% also differed in prior CAD status. "
        f"Among {cp.complete_known_all:,} common test participants with complete matching profiles, high twin count corresponded to lower average error for {extent(lower)} outcomes and higher error among eventual cases for {extent(worse)}.")
    f["abstract_conclusions"]="Baseline metabolites identified prior recorded CAD even after first-year MI was excluded. Broader coronary history contributed to the apparent discrimination of prior MI. Matched twin counts characterized groups with lower average error, although future cases remained difficult to predict."
    f["dates"]=dates_text+f" Across the six conditions, {int(dates.first_year.sum()):,} first-year endpoint records belonged to {unique:,} people, of whom {repeated:,} contributed two or more conditions. Table 1 and Figure 1 show the denominators for the date comparisons."
    f["overlap"]=(f"Of {m.first_year} first-year MI cases, {m.first_year_CAD} also had first-year CAD and {m.same_ICD_day_CAD} shared the exact date. All {m.target_prior} with prior MI REF had prior CAD REF. A further {m.CAD_only_prior} had prior CAD without prior MI REF. In HF, {hf.CAD_prior}/{hf.first_year} had prior CAD, whereas only {hf.target_prior}/{hf.first_year} had prior HF (Figure 6a).")
    f["history"]=(f"The full-anchor CAD score distinguished {cs.positive:.0f} strictly prior-REF cases from {cs.negative:.0f} cases without prior records. AUC was {native(cs)}. After excluding everyone with first-year MI, {no_mi.positive:.0f} prior-history and {no_mi.negative:.0f} comparison cases remained. AUC was {ci(no_mi)}. At the development-fixed cutoff of the separate screening score, {flags.positive:.0f} of {flags.N:.0f} flagged cases had prior REF. Adding the score to age, sex and lipid treatment changed AUC from {inc.reference_value:.3f} to {inc.model_value:.3f} (paired change {inc.difference:+.3f}, 95% CI {inc.lower:.3f} to {inc.upper:.3f}). Comparing only people with the same lipid-treatment status gave a metabolic score AUC of {treatment.estimate:.3f} (95% CI {treatment.lower:.3f}–{treatment.upper:.3f}) (Figure 2).")
    f["metabolites"]=(f"Of {feat.q.notna().sum()} testable metabolic measures, {(feat.q<.05).sum()} differed by prior REF history at FDR < 0.05. In very small VLDL, the standardized difference was {feat.loc['XS_VLDL_TG','mean_z_vs_no_prior']:+.2f} for triglyceride concentration and {feat.loc['XS_VLDL_TG.pct','mean_z_vs_no_prior']:+.2f} for triglyceride percentage. Each used its own standard deviation in the comparison group. The particle-size profiles and source-specific contrasts are shown in Figure 3.")
    f["mi"]=(f"For MI, the marginal history AUC was {native(ep.loc['mi'])}. The median score was {mp['median']:.3f} among {mp.N:.0f} people with prior MI. Among those without a prior MI record, it was {mc['median']:.3f} for the {mc.N:.0f} with prior CAD and {mn['median']:.3f} for the {mn.N:.0f} without prior CAD by REF (Figure 6b). Lipid treatment was reported by {mp.treated:.0f}/{mp.treatment_known:.0f}, {mc.treated:.0f}/{mc.treatment_known:.0f} and {mn.treated:.0f}/{mn.treatment_known:.0f} participants with known treatment in those groups. The CAD-only stratum was small.")
    f["mi"]+=f" Of {different.total_pairs:,.0f} prior-MI/comparison pairs, {100*different.share:.1f}% also contrasted a person with prior CAD against one without. Within that stratum concordance was {different.empirical_AUC:.3f}. Among the {shared.pairs:.0f} pairs sharing a prior CAD record it was {shared.empirical_AUC:.3f} (Figure S16)."
    f["af"]=(f"AF had {ep.loc['cvd_afib','positive']:.0f} history-positive and {ep.loc['cvd_afib','negative']:.0f} comparison cases. Among people without prior CAD by REF, the AF history AUC was {ci(no_cad)} ({no_cad.positive:.0f} prior AF and {no_cad.negative:.0f} comparison cases). In {afinc.test_known_N:.0f} participants with complete clinical covariates, the separate frozen score increased AUC from {afinc.reference_value:.3f} to {afinc.model_value:.3f} (paired change {afinc.difference:+.3f}, pointwise 95% CI {afinc.lower:.3f} to {afinc.upper:.3f}, Figures 6c and S15).")
    f["sparse"]=f"PAD, HF and ischemic stroke had {ep.loc['cvd_pad','positive']:.0f}, {hf_native.positive:.0f} and {ep.loc['stroke_i','positive']:.0f} history-positive metabolic test cases, respectively. Precision was insufficient to use those outcomes as corroborating history-classification evidence (Figure S7)."
    f["glm"]=(f"The conventional training cohort included {base.train_N:,} people and {base.train_events:,} events. REF screening removed {scr.removed_REF_prevalent:.0f} people with established CAD. Metabolic screening removed {scr.metabolic_or_random_exclusions:.0f} additional first-year training cases. In the baseline REF-eligible test set, AUC changed from {val('AUC',ref,old):.5f} to {val('AUC',ref,new):.5f} and mean predicted minus observed risk from {100*val('Calibration bias',ref,old):+.3f} to {100*val('Calibration bias',ref,new):+.3f} percentage points. In the broader ICD-eligible test set, AUC changed from {val('AUC',full,old):.5f} to {val('AUC',full,new):.5f} (Figure 4).")
    coefficients=cad["lasso_coefficients"].pivot(index="feature",columns="arm",values="coefficient")
    if {"GDF15","PCSK9"}.issubset(coefficients.index):
        gdf,pcsk=coefficients.loc["GDF15"],coefficients.loc["PCSK9"]
        if pd.notna([gdf[old],gdf[new],pcsk[old],pcsk[new]]).all():
            f["glm"]+=f" The standardized LASSO coefficient changed from {gdf[old]:.3f} to {gdf[new]:.3f} for GDF15 and from {pcsk[old]:.3f} to {pcsk[new]:.3f} for PCSK9. Each fit selected its penalty in validation."
    f["screen"]=(f"The stroke model showed an apparent AUC increase of {stroke.difference:.4f} beyond REF screening (95% CI {stroke.lower:.4f}–{stroke.upper:.4f}) in a test set with {stroke.cases:.0f} events. Only {scstroke.metabolic_or_random_exclusions:.0f} additional training case met the screening rule. The interval quantifies test-set uncertainty around two fitted models. Repeated training splits or refits would be required to establish that the screen reproducibly improves stroke prediction (Figure S15).")
    f["twins"]=(f"In the CAD-specific test cohort, average Brier error was {lo.Brier:.4f} in the lowest count band and {hi.Brier:.4f} in the highest. The high-minus-low difference after risk standardization was {count.difference:+.5f} (95% CI {count.lower:+.5f} to {count.upper:+.5f}). Adding twin support to a forecast of each participant’s future squared error changed its mean squared forecast error from {err.risk_only_MSE:.8f} to {err.twin_support_MSE:.8f} (Figures 5 and S11).")
    f["common"]=(f"Across six metabolic risk models, {cp.eligible_all:,} participants were eligible for all six and {cp.complete_known_all:,} had complete profiles and known outcomes for all six. Counts ranked almost the same people highly across diseases (Spearman correlation with CAD {cor.min():.4f}–{cor.max():.4f}). With CAD thresholds fixed at ≤{counts.loc['Low','low_at_most']:.0f} and >{counts.loc['High','high_above']:.0f}, the same {counts.loc['Low','N']:,.0f} low-count and {counts.loc['High','N']:,.0f} high-count participants contributed to each comparison (Figure 6d).")
    f["cases"]=(f"The high-count group had lower crude Brier error in {extent(lower)} models and higher error among future cases in {extent(worse)} (Figure S13). HF had a high-minus-low risk-standardized difference of {hf_common.difference:+.5f} (pointwise 95% CI {hf_common.lower:+.5f} to {hf_common.upper:+.5f}). Simultaneous intervals included zero for {extent(crosszero)} outcomes. The CAD-specific and common-cohort estimates use different eligibility criteria.")
    f["transfer"]=(f"In the {cp.known_all:,} common participants with known outcomes, the endpoint-specific model ranked MI and AF better than the CAD model, with paired AUC differences of {pmi.own_minus_CAD:+.3f} and {pa.own_minus_CAD:+.3f}, respectively (Figure S14). This comparison evaluates ten-year disease ranking separately from first-year history classification.")
    for j,t in enumerate(TRAITS):
        d=dates.loc[t]
        for k,v in dict(label=NAMES[t],N=f"{d.first_year:,}",target=f"{d.target_prior} ({100*d.target_prior/d.first_year:.1f}%)",cad=f"{d.CAD_prior} ({100*d.CAD_prior/d.first_year:.1f}%)",same=f"{d.same_ICD_day_CAD} ({100*d.same_ICD_day_CAD/d.first_year:.1f}%)").items():f[f"t{j}_{k}"]=v
    for i in range(1,7):
        a=legends[f"Fig{i}"];f["title"+str(i)]=f"Figure {i}. "+a["title"];f["legend"+str(i)]=a["legend"]
    if full_cad is not None:
        z=full_cad["counts"].query("hospital_band == 0").iloc[0]
        comp=full_cad["history_auc"]
        panel="met_bbc" if "met_bbc" in comp.panel.values else "met"
        selected=comp[(comp.panel==panel)&(comp.hospital_band==0)&(comp.history_band==0)]
        mol="metabolomic and routine blood" if panel=="met_bbc" else "metabolomic"
        census=f"Of {int(z.N):,} people with a first hospital CAD record after baseline, {int(z.prior):,} had an earlier REF, including {int(z.prior_after_first_year):,} first hospitalized after day 365."
        result=""
        for matched,phrase in [(False,"Overall AUC"),(True,"Within-treatment AUC")]:
            row=selected[selected.within_treatment==matched]
            if len(row) and np.isfinite(row.auc.iloc[0]):
                result+=f" {phrase} was {row.auc.iloc[0]:.3f}"
                if np.isfinite(row.lower.iloc[0]):result+=f" (95% CI {row.lower.iloc[0]:.3f}–{row.upper.iloc[0]:.3f})"
                result+="."
        f["abstract_methods"]=f"We studied all first post-baseline hospital CAD records and compared {mol} profiles in held-out families. Time bands for both prior REF and later hospitalization were determined separately in development families. We assessed protein risk prediction and family-matched prediction error across six cardiovascular outcomes."
        f["abstract_results"]=census+result+f" In first-year cases, the separate metabolic score increased AUC beyond age, sex and lipid treatment from {inc.reference_value:.3f} to {inc.model_value:.3f}. High twin counts corresponded to higher error among eventual cases in {extent(worse)} models."
        f["abstract_conclusions"]="Recorded coronary history extended across the distribution of time to first hospitalization. Baseline molecular associations must be interpreted in light of treatment and prior care."
        f["dates"]=census+" "+f["dates"]
        f["history"]=f"Across full follow-up we evaluated {mol} profiles on the frozen family split."+result+" Supplementary Figures 17 and 21 show training-derived time bands, the joint date distribution and history discrimination in each time cell. "+f["history"]
    folder=Path(__file__).parent
    save_word(folder/"ehj_manuscript_template.docx",stage/"Manuscript.docx",f)
    abstract=[("Background and Aims",f["abstract_background"]),("Methods",f["abstract_methods"]),("Results",f["abstract_results"]),("Conclusions",f["abstract_conclusions"])]
    if sum(len(v.split()) for k,v in abstract)>250:raise ValueError("Abstract exceeds 250 words")
    ga=[("Key Question","Do baseline metabolites reveal prior coronary history in first-year hospital cases, and does having more matched twins identify people whose future cardiovascular outcomes are easier to predict?"),
        ("Key Finding",f"CAD history discrimination persisted after excluding first-year MI. Across six outcomes, many matched twins identified lower mean error in {extent(lower)} models and higher error among future cases in {extent(worse)}."),
        ("Take-home Message","Interpret a molecular history flag in light of prior diagnoses and treatment. Report case-specific error and event coverage alongside the number of comparable reference participants.")]
    for fn,title,paragraphs in [("Abstract","Abstract",abstract),("Graphical_abstract_text","Structured graphical abstract",ga)]:
        fields={"title":title,**{f"p{i}":k+". "+v for i,(k,v) in enumerate(paragraphs)}}
        fields.setdefault("p3","")
        save_word(folder/"ehj_abstract_template.docx",stage/(fn+".docx"),fields)
