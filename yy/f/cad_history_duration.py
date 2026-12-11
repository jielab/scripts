"""Two CAD dates around one baseline blood draw. Requires cad_all_followup.py in this directory."""
import argparse
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import pandas as pd
from scipy.stats import norm
from threadpoolctl import threadpool_limits
from cad_all_followup import family_auc, read_part, save, extend_score, PHE_COLUMNS

PRE = ["<2 y", "2–<5 y", "5–<10 y", "≥10 y"]
POST = ["≤1 y", ">1–<5 y", "5–<10 y", "≥10 y"]
ROUTINE = ["bb_TC", "bb_HDL", "bb_HBA1C"]
EXTRA = ["src_icd9_days","src_death_days","age","sex","center",*ROUTINE]
HERE = Path(__file__).resolve().parent


def data(args):
    base=args.analysis_root/"cvd_cad"
    tmp=base/"tmp/c1_timing_twins"
    ph=read_part(getattr(args,"snapshot",None) or base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz",list(dict.fromkeys(PHE_COLUMNS+EXTRA)))
    d=ph[ph.icd_state.eq("incident") & ph.icd_days.gt(0) & ph.icd_days.le(ph.any_followup_days)].copy()
    d["prior"]=d.ref_state.eq("prevalent") & d.ref_days.lt(0)
    src=["src_srd_days","src_gp_days","src_raw_gp_days","src_icd9_days","src_procedure_days","src_death_days"]
    d["no_prior"]=d.any_first_days.gt(0) & ~d.any_undated & ~d.ref_days.le(0) & ~d[src].le(0).any(axis=1) & ~d.ref_state.isin(["uncertain","unavailable"])
    if (d.prior & d.no_prior).any():raise ValueError("Date-defined groups overlap.")
    d["post"]=pd.cut(d.icd_days,[0,365,1826,3652,np.inf],labels=POST)
    d["pre"]=pd.cut(-d.ref_days,[0,730,1826,3652,np.inf],labels=PRE).where(d.prior)
    roles=read_part(tmp/"met_predictivity_LOCAL_ONLY.tsv.gz",["eid","role"])
    old=read_part(tmp/"met_four_group_scores_LOCAL_ONLY.tsv.gz",["eid","family","anchor_or_query","similarity_score"])
    old=old[old.anchor_or_query.isin(["first_year","later_anchor"])].rename(columns={"similarity_score":"score"})
    sc=extend_score(args,"met",ph,roles,old,tmp) if args.ygb_phe else old
    risk=read_part(getattr(args,"projection_families",None) or tmp/"met_risk_LOCAL_ONLY.tsv.gz",["eid","group"]).rename(columns={"group":"family"})
    fam=pd.concat([sc[["eid","family"]],risk]).drop_duplicates()
    held=d.merge(roles[roles.role.eq("test")],on="eid",validate="1:1").merge(fam,on="eid",how="left",validate="1:1")
    if held.family.isna().any():raise ValueError("Missing family in held-out CAD cases")
    held=held.merge(sc[["eid","score"]],on="eid",how="left",validate="1:1")
    return d,held


def counts(d):
    rows=[]
    for period,z in [(name,d[d.post==name]) for name in POST]+[("All",d)]:
        row=dict(post=period,hospital_cases=len(z),REF_prior=int(z.prior.sum()),no_prior=int(z.no_prior.sum()),
                 unresolved=int((~(z.prior|z.no_prior)).sum()))
        row.update({s:int(z.pre.eq(s).sum()) for s in PRE})
        if sum(row[s] for s in PRE)!=row["REF_prior"]:raise ValueError("Prior clock counts disagree")
        rows.append(row)
    return pd.DataFrame(rows)


def contrasts(d):
    for period in POST:
        yield period+" | prior ≥5 y",d.post.eq(period),d.ref_days.le(-1827)
    yield "Both ≥5 y",d.icd_days.ge(1827),d.ref_days.le(-1827)
    yield "Both ≥10 y",d.icd_days.ge(3653),d.ref_days.le(-3653)
    yield "Both 4–<6 y",d.icd_days.between(1461,2191),(-d.ref_days).between(1461,2191)


def score_summary(d):
    results=[]
    for name,h,p in contrasts(d):
        z=d[h & ((d.prior & p)|d.no_prior)].copy()
        ok=z.score.notna()
        for treatment in [False,True]:
            # Omit incompletely scored periods. The 5–<10-year comparison remains available.
            r=family_auc(z,treatment) if len(z) and ok.all() else {}
            results.append(dict(contrast=name,lipid_treatment_stratified=treatment,eligible_ref_prior=int(z.prior.sum()),
                               eligible_no_prior=int(z.no_prior.sum()),with_score=int(ok.sum()),**r))
    return pd.DataFrame(results)



def source_check(d,held):
    rows=[]
    for name,h,p in contrasts(d):
        hh={label:(w,u) for label,w,u in contrasts(held)}[name]
        for text,cols in [("SRD",["src_srd_days"]),("GP or procedure",["src_raw_gp_days","src_gp_days","src_procedure_days"])]:
            # In the local 4-to-6-year illustration require corroboration within that same interval.
            corroborated=(-d[cols]).apply(lambda col:col.between(1461,2191) if name=="Both 4–<6 y" else col.ge(3653 if name=="Both ≥10 y" else 1827)).any(axis=1)
            corroborated_test=held.eid.isin(d.loc[corroborated,"eid"])
            z=held[hh[0] & (held.no_prior | (held.prior & hh[1] & corroborated_test))]
            r=family_auc(z) if len(z) and z.score.notna().all() else {}
            rt=family_auc(z,True) if len(z) and z.score.notna().all() else {}
            rows.append(dict(within_treatment_AUC=rt.get("auc"), within_lower=rt.get("lower"),within_upper=rt.get("upper"),contrast=name,record_source=text,total_REF_prior=int((h & d.prior & p).sum()),
                             with_source=int((h & d.prior & p & corroborated).sum()),eligible_test_prior=int(z.prior.sum()),
                             comparison_N=int(z.no_prior.sum()),with_score=int(z.score.notna().sum()),**r))
    return pd.DataFrame(rows)


def by_treatment(d):
    rows=[]
    for name,h,p in contrasts(d):
        for treatment in [0,1]:
            z=d[h & (d.prior & p | d.no_prior) & d.baseline_lipid_i0.eq(treatment)].copy()
            r=family_auc(z) if len(z) and z.score.notna().all() else {}
            rows.append(dict(contrast=name,baseline_lipid_treatment=treatment,eligible_ref_prior=int(z.prior.sum()),
                             eligible_no_prior=int(z.no_prior.sum()),with_score=int(z.score.notna().sum()),**r))
    return pd.DataFrame(rows)

def read_markers(args,held):
    if not args.ygb_phe:
        return {f:held[f].copy() for f in ROUTINE}
    markers={}
    with tempfile.TemporaryDirectory(dir=args.temp_dir) as folder:
        work=Path(folder); (work/"ids").write_text("\n".join(held.eid)+"\n")
        for layer in ["met","bbc"]:
            out=work/(layer+".tsv")
            subprocess.run([args.r_bin,str(HERE/"read_biomarkers.R"), str(args.ygb_phe/"Rdata"/(layer+".rds")),
                            str(work/"ids"),str(out),layer],check=True)
            table=pd.read_csv(out,sep="\t",dtype={"eid":str}).set_index("eid",verify_integrity=True).reindex(held.eid)
            table.index=held.index
            for col in table:
                name=("met/"+col) if layer=="met" else col
                if name in markers:raise ValueError("Duplicate analyte name: "+name)
                markers[name]=table[col]
    return markers


def adjust_p(p):
    p=np.asarray(p,float); out=np.full(len(p),np.nan)
    valid=np.flatnonzero(np.isfinite(p)); order=valid[np.argsort(p[valid])]
    if len(order):
        out[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1])
    return out


def marker_summary(d,markers):
    """Compare baseline concentrations within the same future admission window, using robust family covariance."""
    results=[]
    # Primary coefficient pools long histories; duration-bin model directly tests remote vs recent.
    for post_name,window in [("≥5 y",d.icd_days.ge(1827)),("5–<10 y",d.post.eq(POST[2])),("<5 y",d.icd_days.lt(1827))]:
        window=window & (d.prior|d.no_prior)
        for adjusted in [False,True]:
            for bins in [False,True]:
                covars=["age","sex","center","icd_days","family","baseline_lipid_i0"]
                use=window & d[covars].notna().all(axis=1)
                if not bins:use &= (d.no_prior | d.ref_days.le(-1827))
                f=d[use]
                a=(f.age-60)/10;t=f.icd_days/365.25
                X=pd.DataFrame(dict(intercept=1.,age=a,age2=a*a,sex=f.sex,time=t-t.mean(),time2=(t-t.mean())**2),index=f.index)
                if adjusted:X["treated"]=f.baseline_lipid_i0
                centers=pd.get_dummies(f.center,dtype=float)
                X=pd.concat([X,centers],axis=1)
                levels=PRE if bins else ["≥5 y"]
                for label in levels:X["h "+label]=(f.pre.eq(label) if bins else f.prior).astype(float)
                for field,series in markers.items():
                    val=pd.to_numeric(series.reindex(f.index),errors="coerce").to_numpy(dtype=float)
                    keep=np.isfinite(val)
                    ctrl=f.no_prior.to_numpy()[keep]
                    if ctrl.sum()<20:continue
                    y=val[keep];sd=y[ctrl].std(ddof=1)
                    if not np.isfinite(sd) or sd<=0:continue
                    y=(y-y[ctrl].mean())/sd
                    x=X.to_numpy(dtype=float)[keep];g,ids=pd.factorize(f.family[keep]);n=len(y);G=len(ids)
                    gflags=x[:,-len(levels):]
                    min_n=gflags.sum(axis=0)
                    if G<10 or (min_n<5).any():continue
                    # Omit empty centre dummies after analyte-specific complete-casing.
                    use_col=(np.ptp(x,axis=0)>0);use_col[0]=True
                    reference_center=f.center[keep].value_counts().index[0]
                    use_col[X.columns.get_loc(reference_center)]=False
                    x=x[:,use_col];k=x.shape[1]
                    if n<=k or np.linalg.matrix_rank(x)<k:continue
                    inv=np.linalg.inv(x.T@x);b=inv@(x.T@y)
                    resid=y-x@b
                    agg=np.zeros((G,k));np.add.at(agg,g,x*resid[:,None])
                    cov=inv@(agg.T@agg)@inv*(G/(G-1))*((n-1)/(n-k))
                    for j,label in enumerate(levels+(["≥10 y minus <2 y"] if bins else [])):
                        v=np.zeros(k)
                        if j<len(levels):v[k-len(levels)+j]=1
                        else:v[-1]=1;v[-len(levels)]=-1
                        est=float(v@b);se=np.sqrt(max(float(v@cov@v),0))
                        if se==0:continue
                        results.append(dict(marker=field,post=post_name,history=label,lipid_treatment_adjusted=adjusted,
                                          prior_N=int(min_n[j]) if j<len(levels) else int(min_n[0]+min_n[-1]),
                                          no_prior_N=int(ctrl.sum()),N_model=n,beta_SD=est,lower=est-1.96*se,upper=est+1.96*se,p=2*norm.sf(abs(est/se))))
    out=pd.DataFrame(results)
    if len(out):
        # Adjust across all markers and duration contrasts within each prespecified admission window and model.
        out["q_BH"]=out.groupby(["post","lipid_treatment_adjusted"]).p.transform(adjust_p)
    return out


def paired_summary(d,path):
    """Paired baseline and first pre-hospital repeat, restricted to long-history/late-hospital comparisons."""
    v=pd.read_csv(path,sep="\t",dtype={"eid":str})
    required=["eid","marker","visit_days","value"]
    if set(required)-set(v):raise ValueError("Repeat input requires "+", ".join(required))
    if v[required[:3]].isna().any().any() or v.duplicated(required[:3]).any():raise ValueError("Duplicate or missing repeat visit keys")
    for col in ["visit_days","value"]:v[col]=pd.to_numeric(v[col],errors="raise")
    f=d[d.icd_days.ge(1827)&(d.no_prior|(d.prior&d.ref_days.le(-1827)))].set_index("eid")
    v=v[v.eid.isin(f.index)&np.isfinite(v.value)].copy()
    rows=[]
    for marker,z in v.groupby("marker"):
        first=z[z.visit_days.eq(0)].set_index("eid")[["value"]].rename(columns={"value":"base"})
        after=z[z.visit_days.gt(0)].sort_values("visit_days").drop_duplicates("eid").set_index("eid")[["visit_days","value"]].rename(columns={"value":"repeat"})
        k=f.join(first,how="inner").join(after,how="inner")
        k=k[k.visit_days.lt(k.icd_days)].dropna(subset=["age","sex","center","baseline_lipid_i0","family"])
        n1=int(k.prior.sum());n0=len(k)-n1
        if min(n0,n1)<10 or k.family.nunique()<10:
            rows.append(dict(marker=marker,contrast="Insufficient pairs",prior_N=n1,no_prior_N=n0,p=np.nan))
            continue
        sd=k.loc[k.no_prior,"base"].std();mu=k.loc[k.no_prior,"base"].mean()
        if not np.isfinite(sd) or sd<=0:continue
        a=(k.age-60)/10;t=k.icd_days/365.25;r=k.visit_days/365.25
        X=pd.DataFrame(dict(const=1,age=a,age2=a*a,sex=k.sex,time=t-t.mean(),time2=(t-t.mean())**2,repeat_time=r-r.mean(),treated=k.baseline_lipid_i0),index=k.index)
        X=pd.concat([X,pd.get_dummies(k.center,drop_first=True,dtype=float), k.prior.astype(float)],axis=1)
        x=X.to_numpy(float);keep=np.ptp(x,axis=0)>0;keep[0]=True;x=x[:,keep]
        if np.linalg.matrix_rank(x)<x.shape[1]:continue
        inv=np.linalg.inv(x.T@x);g,ids=pd.factorize(k.family);G=len(ids)
        if len(k)<=x.shape[1]:continue
        # Identical participants, covariates and baseline control SD in each fit.
        for label,y in [("Baseline",(k.base-mu)/sd),("Repeat",(k.repeat-mu)/sd),("Within-person change",(k.repeat-k.base)/sd)]:
            y=y.to_numpy();b=inv@(x.T@y);e=y-x@b
            influence=(x@inv[:,-1])*e;cluster=np.bincount(g,weights=influence)
            se=np.sqrt(np.sum(cluster**2)*G/(G-1)*(len(k)-1)/(len(k)-x.shape[1]))
            if se==0:continue
            rows.append(dict(marker=marker,contrast=label,prior_N=n1,no_prior_N=n0,median_repeat_years=r.median(),
                             estimate_SD=b[-1],lower=b[-1]-1.96*se,upper=b[-1]+1.96*se,p=2*norm.sf(abs(b[-1]/se))))
    result=pd.DataFrame(rows)
    if len(result):result["q_BH"]=result.groupby("contrast").p.transform(adjust_p)
    return result


def figure(tables,out,panels="ab"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    fig,axes=plt.subplots(1,2,figsize=(12,5.2),gridspec_kw={"width_ratios":[1.15,1]},layout=None)
    fig.subplots_adjust(left=.11,right=.97,bottom=.27,top=.76,wspace=.46)
    fig.text(.02,.95,"Baseline blood profiles and the timing of CAD records",fontsize=19,color="#172e3e",weight="bold")
    fig.text(.02,.885,"Two dates locate each blood sample: first prior REF record and first subsequent hospital record.",fontsize=11,color="#3e5261")
    matrix=tables["All cases"].set_index("post").loc[POST,PRE].to_numpy().T
    ax=axes[0];ax.imshow(matrix,cmap=LinearSegmentedColormap.from_list("ink",["#e8f4f1","#92c7ba","#17675e"]),aspect="auto",vmin=0)
    ax.set_xticks(range(4),POST);ax.set_yticks(range(4),PRE)
    for i in range(4):
        for j in range(4):ax.text(j,i,f"{matrix[i,j]:,}",ha="center",va="center",color="white" if matrix[i,j]>.63*matrix.max() else "#163c43",weight="bold",fontsize=13)
    ax.set_xlabel("Time from blood draw to hospital CAD",labelpad=10)
    ax.set_ylabel("Time from prior REF to blood draw",labelpad=8)
    ax.set_title(panels[0]+"   Participants with prior CAD records",loc="left",pad=14,fontsize=12,weight="bold")
    ax=axes[1];au=tables["Remote history AUC"]
    for j,(adj,clr,mark) in enumerate([(False,"#28766f","o"),(True,"#aa512b","D")]):
        for i,post in enumerate(POST):
            row=au[(au.contrast==post+" | prior ≥5 y")&(au.lipid_treatment_stratified==adj)].iloc[0]
            if pd.isna(row.get("auc",np.nan)):
                if j==0:ax.text(.52,i,"Awaiting full-horizon scores",va="center",fontsize=8,color="#65737b")
                continue
            y=i+(j-.5)*.21
            ax.plot([row.lower,row.upper],[y,y],color=clr,lw=1.7)
            ax.scatter(row.auc,y,c=clr,marker=mark,s=40,zorder=3)
        ax.scatter([],[],c=clr,marker=mark,s=35,label=["Overall","Within lipid-treatment strata"][j])
    ax.axvline(.5,color="#9caaae",ls="--",lw=1,zorder=0)
    ax.set_ylim(3.5,-.5);ax.set_xlim(.42,1.01);ax.set_yticks(range(4),POST);ax.set_xlabel("AUC with 95% family-bootstrap interval",labelpad=10)
    ax.set_title(panels[1]+"   Baseline metabolomics and remote history",loc="left",pad=14,fontsize=12,weight="bold")
    ax.legend(loc="upper center",bbox_to_anchor=(.53,-.23),ncol=2,frameon=False,fontsize=8)
    for ax in axes:
        ax.tick_params(axis="both",length=0,pad=6)
        for sp in ax.spines.values():sp.set_visible(False)
    fig.text(.02,.045,"Panel "+panels[1]+" compares a REF record ≥5 years before baseline with no documented pre-baseline evidence, within each hospital-time band.",fontsize=9,color="#374c55")
    out.parent.mkdir(parents=True,exist_ok=True);fig.savefig(out,dpi=300,bbox_inches="tight",pad_inches=.18);plt.close(fig)



def combined_models(cohort,markers):
    """Train on older history versus no-prior among late hospital cases; identical test rows for all layers."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    fields={"met":[k for k in markers if k.startswith("met/")],"bb":[k for k in markers if k.startswith("bb_")],
            "bc":[k for k in markers if k.startswith("bc_")]}
    use=cohort.icd_days.ge(1827)&(cohort.no_prior|(cohort.prior&cohort.ref_days.le(-1827)))
    df=cohort[use].copy();train=df.role.eq("training").to_numpy()
    arrays={};observed=np.ones(len(df),bool)
    for layer,keys in fields.items():
        if not keys:return pd.DataFrame([dict(status="No eligible "+layer+" markers")])
        x=pd.DataFrame({k:markers[k] for k in keys}).reindex(df.index).to_numpy(dtype=float)
        x[~np.isfinite(x)]=np.nan
        keep=(np.isfinite(x[train]).mean(axis=0)>=.70)&(np.nanstd(x[train],axis=0)>1e-8)
        if not keep.any():return pd.DataFrame([dict(status="No analytes pass development QC in "+layer)])
        x=x[:,keep];observed &= np.isfinite(x).mean(axis=1)>=.70
        arrays[layer]=x
    t=train&observed;q=~train&observed
    y=df.prior.astype(int).to_numpy();scores={};cols={}
    if min(np.bincount(y[t],minlength=2))<10 or min(np.bincount(y[q],minlength=2))<5:return pd.DataFrame([dict(status="Insufficient common-sample cases or comparisons",training_N=int(t.sum()),test_N=int(q.sum()))])
    for layer,x in arrays.items():
        keep=np.nanstd(x[t],axis=0)>1e-8;x=x[:,keep]
        if not x.shape[1]:return pd.DataFrame([dict(status="All analytes constant in "+layer)])
        mu=np.nanmean(x[t],axis=0);sd=np.nanstd(x[t],axis=0)
        arrays[layer]=np.nan_to_num(np.clip((x-mu)/sd,-8,8),nan=0.)
    for label,layers in [("met",["met"]),("bb",["bb"]),("bc",["bc"]),("bb+bc",["bb","bc"]),("met+bb+bc",["met","bb","bc"])]:
        x=np.column_stack([arrays[k] for k in layers]);cols[label]=x.shape[1]
        model=LogisticRegression(C=100/t.sum(),class_weight="balanced",solver="lbfgs",tol=1e-6,max_iter=1000)
        model.fit(x[t],y[t]);scores[label]=model.predict_proba(x[q])[:,1]
    test=df[q].copy();fam=pd.factorize(test.family)[0];nf=int(fam.max()+1)
    if (fam<0).any():raise ValueError("Missing test family")
    rng=np.random.default_rng(2026);samples={k:[] for k in scores}
    # Shared resamples make differences paired in the identical test population.
    for _ in range(1000):
        w=np.bincount(rng.integers(nf,size=nf),minlength=nf)[fam]
        if min(np.bincount(y[q],weights=w,minlength=2))==0:continue
        for label,s in scores.items():samples[label].append(roc_auc_score(y[q],s,sample_weight=w))
    out=[]
    for label,s in scores.items():
        test["score"]=s
        r=family_auc(test);tr=family_auc(test,True)
        delta=roc_auc_score(y[q],s)-roc_auc_score(y[q],scores["met"])
        lo,hi=np.quantile(np.asarray(samples[label])-np.asarray(samples["met"]),[.025,.975])
        out.append(dict(model=label,features=cols[label],training_N=int(t.sum()),test_N=int(q.sum()),**r,
                        delta_AUC_vs_met=delta,delta_lower=lo,delta_upper=hi,within_treatment_AUC=tr["auc"],
                        within_treatment_lower=tr["lower"],within_treatment_upper=tr["upper"]))
    return pd.DataFrame(out)



def marker_figure(results,out):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import TwoSlopeNorm
    df=results[(results.post=="≥5 y") & results.lipid_treatment_adjusted]
    blocks=[("NMR metabolites and ratios","met/"),("Blood biochemistry","bb_"),("Blood counts","bc_")]
    with PdfPages(out) as pdf:
        for name,prefix in blocks:
            part=df[df.marker.str.startswith(prefix)]
            rank=part[part.history.eq("≥5 y")].set_index("marker").beta_SD.abs().sort_values(ascending=False)
            labels=rank.head(18).index
            if not len(labels):continue
            est=part.pivot(index="marker",columns="history",values="beta_SD").reindex(index=labels,columns=PRE)
            sig=part.pivot(index="marker",columns="history",values="q_BH").reindex(index=labels,columns=PRE)
            fig,ax=plt.subplots(figsize=(8,max(3.3,.32*len(est)+2.1)))
            limit=max(.2,np.nanmax(np.abs(est.to_numpy())))
            im=ax.imshow(est,cmap="RdBu_r",norm=TwoSlopeNorm(vcenter=0,vmin=-limit,vmax=limit),aspect="auto")
            ax.set_xticks(range(len(PRE)),PRE);ax.set_yticks(range(len(est)),[x.removeprefix("met/") for x in est.index])
            ax.tick_params(length=0)
            for i,j in zip(*np.where(sig.to_numpy()<.05)):
                ax.plot(j,i,".",color="white" if abs(est.iloc[i,j])>limit*.6 else "#162c42",ms=6)
            cb=fig.colorbar(im,ax=ax,shrink=.73);cb.set_label("Adjusted difference, SD")
            ax.set_title(name+" across durations of recorded CAD",loc="left",pad=14,fontsize=13,weight="bold")
            ax.set_xlabel("Time from prior CAD record to baseline blood draw")
            for sp in ax.spines.values():sp.set_visible(False)
            fig.text(.02,.02,"First hospital CAD ≥5 years after baseline. Dots indicate BH q <0.05. Up to 18 markers per panel,\nordered by the absolute adjusted difference for prior CAD ≥5 years. Each column compares different people.",fontsize=8)
            fig.tight_layout(rect=[0,.14,1,1]);pdf.savefig(fig,bbox_inches="tight");plt.close(fig)


def run(args):
    d,held=data(args)
    held=held.reset_index(drop=True)
    cohort=held
    if args.ygb_phe:
        roles=read_part(args.analysis_root/"cvd_cad/tmp/c1_timing_twins/met_predictivity_LOCAL_ONLY.tsv.gz",["eid","role"])
        train=d[d.icd_days.ge(1827) & (d.no_prior|(d.prior&d.ref_days.le(-1827)))].merge(roles[roles.role.eq("training")],on="eid",validate="1:1")
        cohort=pd.concat([held,train],ignore_index=True)
    markers=read_markers(args,cohort)
    conditions=[]
    for label,h,p in contrasts(d):
        pos=d[h & d.prior & p]
        conditions.append(dict(contrast=label,all_hospital_in_interval=int(h.sum()),ref_prior_qualifying=len(pos),
                               no_prior_same_interval=int((h&d.no_prior).sum()),approx_age_at_REF_under_18=int((pos.age+pos.ref_days/365.25).lt(18).sum()),median_years_REF_before=(-pos.ref_days/365.25).median(),
                               median_years_hospital_after=(pos.icd_days/365.25).median()))
    notes=[
      ("Sampling","The baseline date is the blood draw reference. Event times are first recorded CAD dates. All qualifying first hospital events within observed follow-up enter the counts."),
      ("Reference","REF earlier than baseline defines positive records. Comparators have no dated pre-baseline source including procedures, death, self-report, GP and ICD-9, no undated mapped source, a positive mapped first date and a resolved REF state. Others are unclassified."),
      ("Source checks","An SRD or GP/procedure date in the same prior-history range can overlap the inputs to REF. Source columns overlap. Source-restricted analyses are sensitivity checks. Age at REF is approximate because age at baseline is recorded in whole years."),
      ("Panels","Before and after breakpoints are measured from baseline on independent axes. A person in the ≥5/≥5 contrast has a record gap of at least 10 years and a single baseline blood draw."),
      ("Estimand","The score AUC compares the specified prior-history group with comparators from the same later admission window in held-out metabolomics families. Nonoverlapping bootstrap units are families (1,000 resamples). Stratified AUC uses pairs within the same known baseline lipid-treatment category. Full-period values require complete score coverage."),
      ("Markers","Routine tests and NMR analytes are modeled in held-out metabolomics families with observed analyte values. Differences are in SD units of the comparison group. Models adjust for age and age squared, sex, center and hospital time and its square, with and without baseline lipid treatment. Cluster-robust intervals use families. Marker and duration contrasts use BH correction jointly within each hospital window and adjustment specification. Report all estimates including uncertain ones."),
      ("Combined models","In raw-assay mode, ridge logistic models compare remote history to no documented history among participants hospitalized at least five years later. Each model uses the same training/test samples with ≥70% jointly observed fields per block. Filters, scaling, imputation and fitting use training participants. Held-out AUC differences use paired family resampling."),
      ("Paired","Optional paired estimates use the same participants at both visits, first available repeat before hospital CAD, in the ≥5/≥5 contrast. Differences and changes use the same baseline comparison SD. Models adjust for baseline treatment and repeat interval. Dose, adherence and intervening treatment changes are not available in this model."),
      ("Interpretation","Participants measured different lengths of time after REF provide a cross-sectional comparison. Baseline differences may predate first diagnosis and can reflect treatment, indication, or survivor selection. Within-person persistence and normalization require repeated samples, measurement precision and evidence on treatments."),
      ("Inputs","Complete archived dates; original molecular scores through year 10; three recorded clinical chemistry fields." if not args.ygb_phe else "Full-horizon re-projection of original scores; original baseline met and bbc assays; all markers tested in the family-held-out metabolomics cohort."),
    ]
    tables={"Readme":pd.DataFrame(notes,columns=["Item","Description"]),"All cases":counts(d),"Target comparisons":pd.DataFrame(conditions),"Held out cases":counts(held),
            "Remote history AUC":score_summary(held),"Treatment strata":by_treatment(held),"Source checks":source_check(d,held),"Individual markers":marker_summary(held,markers)}
    if args.ygb_phe:tables["Combined panels"]=combined_models(cohort,markers)
    if args.repeat_long:
        paired=held
        kin=args.family_file
        if kin is None and args.ygb_phe:
            guess=args.ygb_phe/"rap/raw/ygb_kinship_groups.tsv"
            if guess.is_file():kin=guess
        if kin:
            k=read_part(kin,["eid","group"]).rename(columns={"group":"family"})
            paired=d.merge(k,on="eid",how="left",validate="1:1")
            if paired.family.isna().any():raise ValueError("Family file does not cover all hospital CAD cases")
        tables["Paired follow-up"]=paired_summary(paired,args.repeat_long)
        tables["Readme"].loc[len(tables["Readme"])]=["Repeat population","All post-baseline hospital CAD cases with a family assignment and paired measures." if kin else "Family-held-out metabolomics cohort with paired measures. Supply --family-file to include all hospital cases."]
    save(tables,args.out)
    if args.figure:figure(tables,args.figure)
    if args.manuscript_panels:figure(tables,args.manuscript_panels,"fg")
    if args.ygb_phe and len(tables["Individual markers"]):marker_figure(tables["Individual markers"],args.out.with_name("CAD_marker_history.pdf"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--analysis-root",required=True,type=Path,help="analysis/yy")
    p.add_argument("--out",type=Path)
    p.add_argument("--figure",type=Path)
    p.add_argument("--manuscript-panels",type=Path,help="Also export this figure with manuscript panel letters f/g, e.g. Fig2fg.pdf")
    p.add_argument("--ygb-phe",type=Path,help="HPC directory containing Rdata/met.rds and Rdata/bbc.rds")
    p.add_argument("--yy-dir",type=Path,default=Path.cwd(),help="Existing scripts/yy directory for the original score implementation")
    p.add_argument("--r-bin",default="Rscript")
    p.add_argument("--temp-dir",type=Path)
    p.add_argument("--cores",type=int,default=4)
    p.add_argument("--snapshot",type=Path,help=argparse.SUPPRESS)
    p.add_argument("--projection-families",type=Path,help=argparse.SUPPRESS)
    p.add_argument("--family-file",type=Path,help="Optional tab-delimited eid/group family roster for paired analyses across all hospital CAD cases")
    p.add_argument("--repeat-long",type=Path,help="Tab-delimited baseline and repeat values with eid, marker, visit_days (0 at baseline), value")
    args=p.parse_args()
    default_dir=args.analysis_root/"paper/ehj/submission"
    args.out=args.out or default_dir/"CAD_history_duration.xlsx"
    args.figure=args.figure or args.out.with_suffix(".pdf")
    if args.out.parent.resolve()==default_dir.resolve() and args.out.is_file():
        from keep_paper import preserve
        preserve(args.analysis_root,["ehj"])
    with threadpool_limits(limits=args.cores):run(args)
    print(args.out.resolve(),args.figure.resolve(),sep="\n")
