"""Evaluate recorded history throughout follow-up using development-defined time bands."""
from pathlib import Path
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.exceptions import ConvergenceWarning

from cad_history_duration import family_auc
from c1_protocol import sha
from timing_study import fitted, frozen_scale

LAYERS = ("prot", "met", "bbc")
SOURCES = ["src_icd9_days","src_srd_days","src_gp_days","src_raw_gp_days","src_procedure_days","src_death_days"]


def scope(layers):
    return "_".join(layer for layer in LAYERS if layer in layers)


def band_limits(days, count):
    values=days.dropna().to_numpy()
    if not len(values):return np.array([],dtype=int)
    cuts=np.quantile(values,np.arange(1,count)/count,method="inverted_cdf").astype(int)
    return np.unique(cuts[cuts<np.max(values)])


def time_frame(d,bins):
    hospital=d.icd_state.eq("incident") & d.icd_days.gt(0) & d.icd_days.le(d.any_followup_days)
    before=d.icd_state.eq("prevalent") & d.icd_days.lt(0) & ~d.src_icd10_undated
    earlier=d.ref_state.eq("prevalent") & d.ref_days.lt(0)
    resolved=(d.any_first_days.gt(0) & ~d.any_undated & ~d.ref_days.le(0) &
              ~d.ref_state.isin(["uncertain","unavailable"]) & ~d[SOURCES].le(0).any(axis=1) &
              ~d.src_icd10_days.le(0) & ~d.src_icd10_undated)
    if (hospital & earlier & resolved).any():raise ValueError("Overlapping history groups")
    f=d.loc[hospital|before,["eid","group","role","icd_days","ref_days","baseline_lipid_i0","age","sex","center"]].copy()
    for col,s in (("post",hospital),("pre_icd",before),("prior",hospital&earlier),("no_prior",hospital&resolved)):
        f[col]=s.loc[f.index]
    f=f.reset_index(drop=True)
    dev=f.role.eq("training");bounds=[];dist=[]
    for key,mask,days in [("hospital_after",f.post,f.icd_days),("REF_before",f.prior,-f.ref_days),
                          ("hospital_before",f.pre_icd,-f.icd_days),("hospital_after_with_prior",f.prior,f.icd_days)]:
        sel=days[mask]
        if len(sel):
            for q in [0,.05,.10,.25,.50,.75,.90,.95,1]:
                dist.append(dict(clock=key,N=len(sel),quantile=q,days=sel.quantile(q),years=sel.quantile(q)/365.25))
        if key not in ("hospital_after","REF_before"):continue
        cuts=band_limits(days[dev & mask],bins)
        band=np.searchsorted(cuts,days,side="left")+1
        f[key]=np.where(mask,band,0)
        for i in range(len(cuts)+1):
            lo=int(cuts[i-1])+1 if i else 1
            hi=int(cuts[i]) if i<len(cuts) else None
            bounds.append(dict(clock=key,band=i+1,min_day=lo,max_day=hi,
                     training_N=int((dev & mask & (band==i+1)).sum()),all_N=int((mask & (band==i+1)).sum())))
    for label,days in [("REF_before_all", -d.loc[earlier,"ref_days"]),
                       ("REF_after_all",d.loc[d.ref_state.eq("incident") & d.ref_days.gt(0) & d.ref_days.le(d.any_followup_days),"ref_days"])]:
        if len(days):
            for q in [0,.05,.10,.25,.50,.75,.90,.95,1]:
                dist.append(dict(clock=label,N=len(days),quantile=q,days=days.quantile(q),years=days.quantile(q)/365.25))
    return f,pd.DataFrame(bounds),pd.DataFrame(dist,columns=["clock","N","quantile","days","years"])


def date_tables(f):
    after=f[f.post];summary=[];grid=[]
    for band,z in [(0,after),*after.groupby("hospital_after")]:
        n=len(z);p=int(z.prior.sum())
        summary.append(dict(hospital_band=band,N=n,prior=p,no_prior=int(z.no_prior.sum()),without_family_role=int(z.role.isna().sum()),unclassified=int((~(z.prior|z.no_prior)).sum()),
                            prior_pct=100*p/n if n else np.nan,
                            first_year=int(z.icd_days.le(365).sum()),prior_first_year=int((z.prior & z.icd_days.le(365)).sum()),
                            prior_after_first_year=int((z.prior & z.icd_days.gt(365)).sum())))
        if band:
            for pre,g in z[z.prior].groupby("REF_before"):
                grid.append(dict(hospital_band=band,history_band=pre,N=len(g)))
    return pd.DataFrame(summary),pd.DataFrame(grid,columns=["hospital_band","history_band","N"])


def prepare_blocks(f,assays,inventory):
    blocks={};fields=[]
    for layer,(index,names,matrix) in assays.items():
        pos=index.reindex(f.eid);exists=pos.notna().to_numpy()
        values=np.full((len(f),len(names)),np.nan,np.float32)
        values[exists]=matrix[pos[exists].to_numpy(int)]
        grouped=inventory.set_index("field").block.reindex(names) if layer=="bbc" else pd.Series(layer,index=names)
        for label in grouped.dropna().unique():
            ix=np.flatnonzero(grouped.eq(label));x=values if len(ix)==len(names) else values[:,ix]
            names_part=np.asarray(names)[ix]
            anchors=(f.role.eq("training") & (f.pre_icd|f.no_prior)).to_numpy()
            eligible_fit=anchors & np.isfinite(x).any(axis=1)
            if eligible_fit.any():
                observed=np.isfinite(x[eligible_fit]).mean(axis=0)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore",RuntimeWarning)
                    spread=np.nanstd(x[eligible_fit],axis=0,dtype=np.float64)
            else:
                observed=np.zeros(len(ix));spread=np.zeros(len(ix))
            keep=(observed>=.70)&np.isfinite(spread)&(spread>1e-8)
            fields.extend(dict(layer=layer,block=label,field=k,training_observed=fr,eligible=bool(sel)) for k,fr,sel in zip(names_part,observed,keep))
            if keep.any():
                x=x[:,keep]; valid=np.isfinite(x).mean(axis=1)>=.70
                blocks[label]=(x,names_part[keep],valid)
    return blocks,pd.DataFrame(fields,columns=["layer","block","field","training_observed","eligible"])


def model(f,blocks,parts,valid):
    x=np.column_stack([blocks[k][0] for k in parts])
    dev=f.role.eq("training").to_numpy();hold=f.role.eq("test").to_numpy()
    fit=valid & dev & (f.pre_icd|f.no_prior).to_numpy()
    target=valid & hold & f.post.to_numpy()
    positive=f.pre_icd.to_numpy();nt=int((fit&positive).sum());nn=int((fit&~positive).sum())
    stats=dict(train_pre_ICD=nt,train_post_no_prior=nn,test_post=int(target.sum()),features=0)
    if min(nt,nn)<10 or not target.any():return None,dict(stats,status="insufficient training anchors or test cases")
    use=fit|target;xf,ret=frozen_scale(x[use],fit[use]);stats["features"]=len(ret)
    if not len(ret):return None,dict(stats,status="no variable training features")
    w=np.where(positive[use],fit.sum()/(2*nt),fit.sum()/(2*nn))
    try:s=fitted(xf,fit[use],positive[use].astype(int),w,target[use])
    except ConvergenceWarning:return None,dict(stats,status="ridge convergence failure")
    out=pd.Series(np.nan,index=f.index);out.loc[target]=s
    return out,dict(stats,status="estimated")


def auc_tables(f,scores,reps,seed):
    rows=[]
    for name in scores:
        z=f.loc[scores[name].notna()].copy().rename(columns={"group":"family"})
        z["score"]=scores[name].dropna()
        for hb,h in [(0,z),*z.groupby("hospital_after")]:
            for pb in [0,*sorted(h.loc[h.prior,"REF_before"].unique())]:
                if hb and pb and name not in ("met","bbc","met_bbc"):continue
                part=h if pb==0 else h[h.no_prior|h.REF_before.eq(pb)]
                for adjusted in (False,True):
                    r=family_auc(part,adjusted,reps,seed)
                    rows.append(dict(panel=name,hospital_band=hb,history_band=pb,within_treatment=adjusted,**r))
    return pd.DataFrame(rows,columns=["panel","hospital_band","history_band","within_treatment","positive","comparison","families","auc","lower","upper"])


def paired_increment(f,scores,reps,seed):
    labels=("met_common","bbc_common","met_bbc")
    if any(k not in scores for k in labels):return pd.DataFrame()
    from timing_study import auc_layout
    sub=scores[list(labels)].dropna()
    j=f.loc[sub.index];keep=j.prior|j.no_prior;j=j[keep];sub=sub.loc[j.index]
    if min(int(j.prior.sum()),int(j.no_prior.sum()))<2:return pd.DataFrame()
    g=pd.factorize(j.group)[0];nf=g.max()+1;ys=j.prior.to_numpy()
    layouts=[]
    for label in labels:
        order,start=auc_layout(sub[label].to_numpy())
        layouts.append((g[order],ys[order],start))
    def estimate(w):
        out=[]
        for group,pos,start in layouts:
            a=np.add.reduceat(w[group]*pos,start);b=np.add.reduceat(w[group]*(~pos),start)
            n=a.sum()*b.sum();out.append(a@(np.cumsum(b)-b/2)/n if n else np.nan)
        return np.asarray(out)
    actual=estimate(np.ones(nf));rng=np.random.default_rng(seed)
    boot=np.asarray([estimate(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)])
    out=[]
    for i,reference in enumerate(labels[:2]):
        diff=boot[:,2]-boot[:,i];diff=diff[np.isfinite(diff)]
        lo,hi=np.quantile(diff,[.025,.975]) if len(diff)>=.8*reps and min(j[j.prior].group.nunique(),j[j.no_prior].group.nunique())>=5 else [np.nan]*2
        out.append(dict(panel="met_bbc",reference=reference,positive=int(ys.sum()),comparison=int((~ys).sum()),families=nf,
                        auc=actual[2],reference_auc=actual[i],difference=actual[2]-actual[i],lower=lo,upper=hi))
    return pd.DataFrame(out)


def marker_contrasts(f,blocks):
    # Compare remote, intermediate and recent history to contemporaneous no-prior cases.
    # Direct standardization weights age, sex, treatment and hospital-time cells to their prior-case frequencies.
    from cad_history_duration import adjust_p
    rows=[]
    for block,(raw,names,valid) in blocks.items():
        if block=="prot":continue
        use=valid & f.post & f.role.eq("test") & (f.prior|f.no_prior) & f.baseline_lipid_i0.isin([0,1]) & f.sex.notna() & np.isfinite(f.age)
        j=f[use];x=raw[use];group=pd.factorize(j.group)[0]
        if not len(j):continue
        strata=pd.factorize(pd.MultiIndex.from_frame(j[["hospital_after","sex","baseline_lipid_i0"]].assign(age_band=np.floor(j.age/5))))[0]
        for pb in [0,*sorted(j.loc[j.prior,"REF_before"].unique())]:
            pos=(j.prior if pb==0 else j.REF_before.eq(pb)).to_numpy();neg=j.no_prior.to_numpy()
            pids=[np.flatnonzero(pos&(strata==g)) for g in range(strata.max()+1)]
            nids=[np.flatnonzero(neg&(strata==g)) for g in range(strata.max()+1)]
            for col,nm in enumerate(names):
                y=x[:,col].astype(float);obs=np.isfinite(y)
                ref=y[obs&neg]
                if len(ref)<3 or ref.std(ddof=1)<1e-8:continue
                y=y/ref.std(ddof=1);inf=np.zeros(len(j));total=0;delta=0.;controls=0
                for ii,jj in zip(pids,nids):
                    ii=ii[obs[ii]];jj=jj[obs[jj]]
                    if min(len(ii),len(jj))<2:continue
                    a=y[ii].mean();b=y[jj].mean()
                    total+=len(ii);controls+=len(jj);delta+=len(ii)*(a-b)
                    inf[ii]=y[ii]-a;inf[jj]=-(y[jj]-b)*len(ii)/len(jj)
                if min(total,controls)<5:continue
                G=len(np.unique(group[inf!=0]))
                if G<5:continue
                beta=delta/total
                se=np.linalg.norm(np.bincount(group,weights=inf))/total*np.sqrt(G/(G-1))
                p=2*norm.sf(abs(beta/se)) if se>0 else np.nan
                rows.append(dict(block=block,field=nm,history_band=pb,prior_N=total,no_prior_N=controls,observed_prior=int((obs&pos).sum()),observed_no_prior=int((obs&neg).sum()),beta_SD=beta,
                                 lower=beta-1.96*se,upper=beta+1.96*se,p=p))
    result=pd.DataFrame(rows,columns=["block","field","history_band","prior_N","no_prior_N","observed_prior","observed_no_prior","beta_SD","lower","upper","p"])
    if len(result):result["q_BH"]=result.groupby("block").p.transform(adjust_p)
    return result


def run_full(d,assays,inventory,base,bins,reps,seed,signature,meta,replace):
    key=scope(assays);dest=base/"main/full_followup";dest.mkdir(exist_ok=True,parents=True)
    private=base/"tmp/full_followup";private.mkdir(exist_ok=True,parents=True)
    book=dest/(key+".xlsx");projection=private/(key+"_scores_LOCAL_ONLY.tsv.gz")
    if not replace and book.is_file() and projection.is_file():
        old=pd.read_excel(book,sheet_name="provenance").iloc[0]
        if old.fit_signature==signature and old.private_sha256==sha(projection):return
    f,bound,dist=time_frame(d,bins);counts,grid=date_tables(f)
    blocks,fields=prepare_blocks(f,assays,inventory)
    blood=["bb","bc"];panels=[]
    for k in ("prot","met","bb","bc","urine"):
        if k in blocks:panels.append((k,[k],[k]))
    if "bbc" in assays:
        panels.append(("bbc",blood,blood))
        if "met" in assays:
            common=["met",*blood]
            panels.extend([("met_common",["met"],common),("bbc_common",blood,common),("met_bbc",common,common)])
    stats=[];scores=pd.DataFrame(index=f.index)
    for label,parts,cohort in panels:
        if set(cohort)-blocks.keys():
            stats.append(dict(panel=label,status="missing usable assay block"));continue
        valid=np.logical_and.reduce([blocks[k][2] for k in cohort])
        sc,r=model(f,blocks,parts,valid);stats.append(dict(panel=label,**r))
        if sc is not None:scores[label]=sc
    annual=[]
    for label,days in [("Hospital before baseline",f.loc[f.pre_icd,"icd_days"]),
                       ("Hospital after baseline",f.loc[f.post,"icd_days"]),
                       ("Prior REF in post-baseline cases",f.loc[f.prior,"ref_days"]),
                       ("Hospital after baseline with prior REF",f.loc[f.prior,"icd_days"])]:
        year=np.sign(days)*np.ceil(days.abs()/365.25)
        annual.extend(dict(series=label,signed_year=int(k),N=int(n),percent=100*n/len(days))
                      for k,n in year.value_counts().sort_index().items())
    coverage=[]
    for hb,h in [(0,f[f.post]),*f[f.post].groupby("hospital_after")]:
        hold=h[h.role.eq("test")]
        for row in stats:
            label=row["panel"]
            scored=hold[scores.loc[hold.index,label].notna()] if label in scores else hold.iloc[:0]
            coverage.append(dict(panel=label,hospital_band=hb,hospital_N=len(h),test_N=len(hold),
                    scored=len(scored),test_prior=int(hold.prior.sum()),scored_prior=int(scored.prior.sum()),
                    test_no_prior=int(hold.no_prior.sum()),scored_no_prior=int(scored.no_prior.sum()),
                    unclassified_scored=int((~(scored.prior|scored.no_prior)).sum())))
    tables=dict(coverage=pd.DataFrame(coverage),annual_dates=pd.DataFrame(annual,columns=["series","signed_year","N","percent"]),counts=counts,time_quantiles=dist,cutpoints=bound,date_grid=grid,
                models=pd.DataFrame(stats),history_auc=auc_tables(f,scores,reps,seed),
                paired_auc=paired_increment(f,scores,reps,seed),markers=marker_contrasts(f,blocks),
                features=fields,bbc_fields=inventory)
    # Caller's study lock protects this pair against simultaneous writers and paper readers.
    with tempfile.TemporaryDirectory(dir=private) as tmp:
        path=Path(tmp);test=f.post & f.role.eq("test")
        tab=f.loc[test,["eid","group","prior","no_prior","icd_days","ref_days","hospital_after","REF_before"]].join(scores)
        stage=path/"scores.tsv.gz";tab.to_csv(stage,sep="\t",index=False,compression="gzip");stage.chmod(0o600)
        tables["provenance"]=pd.DataFrame([dict(**meta,scope=key,requested_bins=bins,bootstrap=reps,seed=seed,
                                                  fit_signature=signature,private_sha256=sha(stage))])
        with pd.ExcelWriter(path/"study.xlsx",engine="openpyxl") as writer:
            for name,table in tables.items():table.to_excel(writer,sheet_name=name,index=False,freeze_panes=(1,1))
        saved=path/"previous.tsv.gz"
        if projection.is_file():os.link(projection,saved)
        os.replace(stage,projection)
        try:os.replace(path/"study.xlsx",book)
        except BaseException:
            if saved.exists():os.replace(saved,projection)
            else:projection.unlink(missing_ok=True)
            raise
    print(f"[YY] full follow-up {base.name}: {book}",flush=True)
