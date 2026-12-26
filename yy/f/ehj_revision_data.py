"""Build aggregate-only source data for the CAD submission from existing YY outputs."""

# Reconcile the record-review workload with the frozen participant projections.
import numpy as np
import pandas as pd
from scipy.stats import hypergeom


def review_benchmark(cells):
    """Exact finite-population distribution at the observed workload in each treatment stratum."""
    rows = []
    probability = np.array([1.0])
    for label, part in cells[cells.treatment != "All"].groupby("treatment"):
        n, prior = map(int, part[["N", "positive"]].sum())
        flagged = part.loc[part.flag.eq(1)].iloc[0]
        k = int(flagged.N)
        pmf = hypergeom.pmf(np.arange(k + 1), n, prior, k) if k else np.array([1.0])
        probability = np.convolve(probability, pmf)
        rows.append(dict(stratum=label, eligible=n, prior=prior, reviewed=k,
                         recovered=int(flagged.positive), random_expected=k*prior/n if n else 0))
    if not np.isclose(probability.sum(), 1):
        raise ValueError("Review probabilities do not sum to one")
    return pd.DataFrame(rows), pd.DataFrame({"recovered":np.arange(len(probability)), "probability":probability})


def audit_participants(root, tables):
    """Check saved aggregates against case-level dates, family-held-out scores and the frozen cutoff."""
    from sklearn.metrics import roc_auc_score
    base = root / "cvd_cad"
    cols = ["eid","icd_state","icd_days","ref_days","ref_state","any_followup_days","baseline_lipid_i0"]
    ph = pd.read_csv(base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz", sep="\t", usecols=cols, dtype={"eid":str})
    early = ph.query("icd_state == 'incident' and any_followup_days >= 0 and 1 <= icd_days <= 365")
    prior = early.query("ref_state == 'prevalent' and ref_days <= 0")
    bins = tables["date_bins"].iloc[:2]
    if (len(early), len(prior)) != (bins.N.sum(), bins.prior.sum()):
        raise ValueError("Date audit differs from plotted source counts")
    data_dir = base / "tmp/c1_timing_twins"
    def private(name):
        return pd.read_csv(data_dir/f"met_{name}_LOCAL_ONLY.tsv.gz",sep="\t",dtype={"eid":str})
    q = private("four_group_scores").query("anchor_or_query == 'first_year'")
    q = q[q.REF_prior | q.no_prior_any_source].merge(early,on="eid",validate="1:1").merge(private("screen"),on="eid",validate="1:1")
    target = tables["four_groups"].query("layer=='met' and group=='REF_prior'").iloc[0]
    if not np.isclose(roc_auc_score(q.REF_prior,q.similarity_score),target.AUC_vs_no_prior):
        raise ValueError("Participant-level AUC disagrees with the source table")
    q["treatment"]=q.baseline_lipid_i0.map({0:"Untreated",1:"Treated"}).fillna("Unknown")
    q["flag"]=q.score.ge(q.cut).astype(int)
    cells=tables["threshold_cells"].query("treatment!='All'").set_index(["treatment","flag"])
    obs=q.groupby(["treatment","flag"]).REF_prior.agg(N="size",positive="sum").reindex(cells.index,fill_value=0)
    if not np.array_equal(obs.values,cells[["N","positive"]].values):
        raise ValueError("Participant-level workload differs from the screening table")
    duration=duration_contrasts(q, int(tables["source_runs"].new_bootstrap_draws.iloc[0]))
    print(f"Verified {len(early)} first-year dates and {len(q)} held-out molecular classifications.")
    return duration


def lead_time(root, dates):
    """Time from the first-occurrence record to baseline, using the date-audit population for each endpoint."""
    cols=["icd_state","icd_days","ref_days","ref_state","any_followup_days"]
    rows=[]
    for r in dates.itertuples():
        d=pd.read_csv(root/r.trait/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz",sep="\t",usecols=cols)
        first=d.query("icd_state=='incident' and any_followup_days>=0 and 1<=icd_days<=365")
        prior=first.loc[first.ref_state.eq("prevalent"),"ref_days"]
        if len(first)!=r.first_year or len(prior)!=r.target_prior or prior.isna().any() or (prior>0).any():
            raise ValueError(f"First-occurrence date reconciliation failed for {r.trait}")
        labels=["Day 0","1–30 d","31–365 d","366–1826 d",">1826 d"]
        count=pd.cut(-prior,[-1,0,30,365,1826,np.inf],labels=labels).value_counts(sort=False)
        for band,k in count.items():
            rows.append(dict(trait=r.trait,band=band,N=int(k),first_year=len(first),prior=len(prior),
                             pct_first_year=100*k/len(first),pct_prior=100*k/len(prior) if len(prior) else np.nan))
    return pd.DataFrame(rows)

def duration_contrasts(q, draws):
    """A common no-history comparator, stratified strictly prior REF cases, whole-family resampling."""
    labels=["1–365 d","366–1826 d",">1826 d"]
    cuts=pd.cut(-q.ref_days,[0,365,1826,np.inf],labels=labels)
    family=pd.factorize(q.family)[0]
    n=family.max()+1
    rng=np.random.default_rng(2026)
    weights=rng.multinomial(n,np.full(n,1/n),size=draws)
    rows=[]
    for label in labels:
        case=q.REF_prior & cuts.eq(label)
        sub=q[case | q.no_prior_any_source]
        if sub.empty:continue
        y=sub.REF_prior.to_numpy()
        if not y.any() or y.all():continue
        ix=np.argsort(sub.similarity_score,kind="stable")
        coords=family[q.index.get_indexer(sub.index)][ix]
        score=sub.similarity_score.to_numpy()[ix]
        start=np.r_[0,np.flatnonzero(np.diff(score))+1]
        def auc(w):
            pos=np.add.reduceat(w*y[ix],start);neg=np.add.reduceat(w*(~y[ix]),start)
            mass=pos.sum()*neg.sum()
            return pos@(np.cumsum(neg)-neg/2)/mass if mass>0 else np.nan
        est=auc(np.ones(len(ix)))
        boot=np.array([auc(w[coords]) for w in weights])
        finite=boot[np.isfinite(boot)]
        ci=np.quantile(finite,[.025,.975]) if len(finite)>=.8*draws and sub.family[y].nunique()>=5 else [np.nan,np.nan]
        rows.append(dict(band=label,prior=sum(y),comparison=sum(~y),auc=est,lower=ci[0],upper=ci[1],
                         flagged=int(q.loc[case,"flag"].sum()),draws=draws,valid=len(finite)))
    return pd.DataFrame(rows)


# Ehj revision data
import argparse
import json
from pathlib import Path
from sklearn.metrics import roc_curve
from scipy.stats import gaussian_kde

SOURCES = {'SRD':'src_srd_days','GP':'src_gp_days','Lipid Rx':'src_lipid_rx_days','ICD-10':'icd_days','REF':'ref_days','FOD':'any_first_days'}
WINDOWS = {'First year':(1,365),'First ten years':(1,3652),'Years 2–10':(366,3652),'After ten years':(3653,np.inf),'Full follow-up':(1,np.inf)}
PANELS = {'NMR':'met_common','Routine blood':'bbc_common','Combined':'met_bbc'}
from scipy.special import expit


# Aggregate the original first-year NMR projections and the paths through two CAD records.
def score_effects(scores, phenotype):
    first = scores.loc[scores.anchor_or_query.eq('first_year') &
                       (scores.REF_prior | scores.no_prior_any_source)].copy()
    if (first.REF_prior & first.no_prior_any_source).any():
        raise ValueError('Overlapping first-year history groups')
    dat = first.merge(phenotype, on='eid', how='left', validate='one_to_one', indicator=True)
    if not dat['_merge'].eq('both').all():
        raise ValueError('Missing phenotype rows for first-year NMR scores')
    dat['score_0p10'] = dat.similarity_score / .10
    rows = []
    for label, terms in [('Unadjusted', ['score_0p10']),
                         ('Age, sex and lipid treatment', ['score_0p10','age','sex','baseline_lipid_i0'])]:
        z = dat.dropna(subset=['family',*terms])
        X = np.column_stack([np.ones(len(z)), z[terms] - z[terms].mean()])
        y = z.REF_prior.to_numpy(dtype=float)
        clusters, families = pd.factorize(z.family, sort=True)
        def slope(weights):
            coef = np.zeros(X.shape[1])
            for step in range(50):
                p = expit(X @ coef)
                score = X.T @ (weights * (y-p))
                info = X.T @ (X * (weights*p*(1-p))[:,None])
                delta = np.linalg.solve(info,score)
                coef += delta
                if max(abs(delta)) < 1e-9:
                    return coef[1]
            raise ArithmeticError('First-year logistic model did not converge')
        beta = slope(np.ones(len(z)))
        rng = np.random.default_rng(2026)
        boots = [slope(np.bincount(rng.integers(len(families),size=len(families)),
                                    minlength=len(families))[clusters]) for _ in range(1000)]
        low, high = np.quantile(np.exp(boots), [.025,.975])
        rows.append([label,len(z),int(y.sum()),len(families),beta,np.exp(beta),low,high])
    return pd.DataFrame(rows,columns=['model','N','prior','groups','log_odds_per_0p10','OR','lower','upper'])


def history_paths(cases):
    z = cases.loc[cases.prior].copy()
    z['evidence'] = np.select([z.srd & z.gp_proc, z.srd, z.gp_proc],
                              ['Both','Self-report only','GP/procedure only'], default='Neither')
    z['before'] = np.select([-z.ref_days < 1827, -z.ref_days < 3653],
                            ['<5 y','5–<10 y'], default='≥10 y')
    z['after'] = np.select([z.icd_days <= 365, z.icd_days <= 3652],
                           ['Year 1','Years 2–10'], default='After 10 y')
    return z.groupby(['evidence','before','after'],as_index=False).size().rename(columns={'size':'N'})


def window_scores(scores):
    aucs, curves = [], []
    complete = scores.loc[scores.prior | scores.no_prior].dropna(subset=list(PANELS.values())).copy()
    for window,(lo,hi) in WINDOWS.items():
        group = complete[complete.icd_days.between(lo,hi)]
        ids,names = pd.factorize(group.group)
        y = group.prior.to_numpy()
        rng = np.random.default_rng(2026)
        ordered = []
        for panel,column in PANELS.items():
            score = group[column].to_numpy()
            order = np.argsort(score,kind='stable')
            start = np.r_[0,np.flatnonzero(np.diff(score[order]))+1]
            ordered.append((ids[order],y[order],start))
            fp,tp,_ = roc_curve(y,score)
            for x,t in zip(fp,tp):
                curves.append((window,panel,x,t))
        def estimate(weights):
            values=[]
            for index,positive,start in ordered:
                a=np.add.reduceat(weights[index]*positive,start)
                b=np.add.reduceat(weights[index]*~positive,start)
                values.append(np.dot(a,np.cumsum(b)-b/2)/(a.sum()*b.sum()))
            return values
        point = estimate(np.ones(len(names)))
        draws = np.array([estimate(np.bincount(rng.integers(len(names),size=len(names)),minlength=len(names))) for _ in range(1000)])
        for j,label in enumerate(PANELS):
            low,high=np.quantile(draws[:,j],[.025,.975])
            aucs.append((window,label,y.sum(),(~y).sum(),len(names),point[j],low,high))
    return pd.DataFrame(aucs,columns=['window','panel','prior','comparison','clusters','auc','lower','upper']),pd.DataFrame(curves,columns=['window','panel','fpr','tpr'])

def build(root,out,final=False,cad_bwas_book=None,expected_runs=None):
    paper=root/'paper'/'cvd_cad'; cad=root/'cvd_cad'; full=paper/'full_followup'/'prot_met_bbc'
    tables={p.stem:pd.read_csv(p,sep='\t') for p in sorted((paper/'source').glob('*.tsv')) if p.stem not in ('example_histories','source_runs')}
    for sheet in ['All cases','Individual markers','Remote history AUC','Source checks','Combined panels','Target comparisons']:
        tables[sheet]=pd.read_excel(full/'CAD_history_duration.xlsx',sheet)
    for sheet in ['markers','history_auc','paired_auc','cutpoints','date_grid','models']:
        tables[sheet]=pd.read_excel(full/'Followup.xlsx',sheet)
    cols=list(dict.fromkeys([*SOURCES.values(),'icd_state','ref_state','any_followup_days','src_procedure_days','eid','age','sex','baseline_lipid_i0']))
    if final:
        cols.extend(["bmi","sbp","dbp","bb_TC","bb_HDL","bb_HBA1C"])
    phe=pd.read_csv(cad/'aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz',sep='\t',usecols=cols)
    cases=phe[phe.icd_state.eq('incident') & phe.icd_days.gt(0) & phe.icd_days.le(phe.any_followup_days)].copy()
    cases['prior']=cases.ref_state.eq('prevalent') & cases.ref_days.lt(0)
    cases['srd']=cases.src_srd_days.lt(0)
    cases['gp_proc']=cases.src_gp_days.lt(0) | cases.src_procedure_days.lt(0)
    counts=[];categories=[]
    for window,(lo,hi) in WINDOWS.items():
        w=cases[cases.icd_days.between(lo,hi)];g=w[w.prior]
        counts.append((window,len(w),len(g),len(g)/len(w)))
        for s,p in [(True,True),(True,False),(False,True),(False,False)]:
            categories.append((window,s,p,int((g.srd.eq(s)&g.gp_proc.eq(p)).sum())))
    tables['windows']=pd.DataFrame(counts,columns=['window','N','prior','fraction'])
    tables['corroboration']=pd.DataFrame(categories,columns=['window','self_report','gp_procedure','N'])
    if (len(cases),cases.prior.sum())!=tuple(tables['All cases'].iloc[-1][['hospital_cases','REF_prior']]):
        raise ValueError('Individual and aggregate date counts differ')
    early=cases[cases.icd_days.le(365)]; dates=pd.DataFrame({k:early[c].where(early[c].le(early.any_followup_days)) for k,c in SOURCES.items()})
    pairs=[];lags=[]
    for a in SOURCES:
        for b in SOURCES:
            z=dates[[a,b]].dropna() if a!=b else None
            n=dates[a].count() if a==b else len(z)
            rho=1 if a==b else z[a].corr(z[b],method='spearman')
            crossed=0 if a==b else (z[a].le(0)!=z[b].le(0)).sum()
            pairs.append((a,b,n,rho,100*crossed/n))
        gap=((dates[a]-dates['ICD-10']).dropna()/365.25)
        for q in np.linspace(0,1,201):lags.append((a,q,gap.quantile(q),len(gap)))
    tables['source_pairs']=pd.DataFrame(pairs,columns=['row','col','n','rho','discord_pct'])
    tables['lag_quantiles']=pd.DataFrame(lags,columns=['source','q','gap','N'])
    scores=pd.read_csv(cad/'tmp/full_followup/prot_met_bbc_scores_LOCAL_ONLY.tsv.gz',sep='\t')
    tables['window_auc'],tables['window_roc']=window_scores(scores)
    archive=tables['history_auc'].query("hospital_band==0 and history_band==0 and not within_treatment").set_index('panel')
    for row in tables['window_auc'].query("window=='Full follow-up'").itertuples():
        if not np.isclose(row.auc,archive.loc[PANELS[row.panel],'auc']):raise ValueError('Frozen all-follow-up score does not reproduce archived AUC')
    private=cad/'tmp/c1_timing_twins'
    cases1=pd.read_csv(private/'met_four_group_scores_LOCAL_ONLY.tsv.gz',sep='\t')
    tables["first_year_effects"]=score_effects(cases1,phe[["eid","age","sex","baseline_lipid_i0"]])
    tables["history_paths"]=history_paths(cases)
    xgrid=np.linspace(0,1,201); dens=[]
    for label,mask in [('Prior CAD',cases1.REF_prior),('No prior evidence',cases1.no_prior_any_source)]:
        x=cases1.loc[mask & cases1.anchor_or_query.eq('first_year'),'similarity_score'].dropna()
        kde=gaussian_kde(x); y=kde(xgrid)+kde(-xgrid)+kde(2-xgrid)
        for v,h in zip(xgrid,y):dens.append((label,len(x),v,h,x.quantile(.25),x.median(),x.quantile(.75)))
    tables['score_density']=pd.DataFrame(dens,columns=['history','N','score','density','q25','median','q75'])
    # Descriptive display at fixed matching-count intervals. No test-set tuning or model refitting.
    pol=pd.read_csv(private/'met_policy_LOCAL_ONLY.tsv.gz',sep='\t',usecols=['eid','molecular_risk','post_complete','post_count'])
    risk=pd.read_csv(private/'met_risk_LOCAL_ONLY.tsv.gz',sep='\t',usecols=['eid','group','y','w'])
    known=pol[pol.post_complete].merge(risk,on='eid',validate='1:1')
    splits=[-1,0,4,15,31,63,127,255,511,1023,2047,np.inf]
    known['bin']=pd.cut(known.post_count,splits)
    rows=[]
    for interval,z in known.groupby('bin',observed=True):
        y=z.y.to_numpy(); w=z.w.to_numpy();p=z.molecular_risk.to_numpy()
        rows.append((str(interval),len(z),y.sum(),z.post_count.median(),np.average((y-p)**2,weights=w),np.average(y,weights=w)))
    tables['count_curve']=pd.DataFrame(rows,columns=['interval','known','cases','median_count','brier','risk'])
    grad=tables['density_gradient'].query("layer=='met' and level>=0")
    if len(known)!=grad.known.sum() or known.y.sum()!=grad.cases.sum():
        raise ValueError('Individual match-count totals differ from the fitted study')
    traits={'cvd_cad':'CAD','mi':'MI','cvd_afib':'AF','cvd_hfail':'HF','cvd_pad':'PAD','stroke_i':'Ischemic stroke'}
    allpanels=[]
    for name,label in traits.items():
        d=pd.read_excel(root/'paper'/name/'full_followup/prot_met_bbc/Followup.xlsx','history_auc')
        d=d.query('hospital_band==0 and history_band==0 and not within_treatment').copy()
        allpanels.append(d[d.panel.isin(PANELS.values())].assign(endpoint=label))
    tables['six_panels']=pd.concat(allpanels,ignore_index=True)
    if final:
        from cad_bwas import sha256
        from ehj_figure5 import baseline_characteristics, bwas_tables, TABLE_INDEX
        tables.update(bwas_tables(root,cad_bwas_book,expected_runs))
        tables['review_strata'], tables['review_random_pmf'] = review_benchmark(tables['threshold_cells'])
        definitions=[]
        for trait,label in traits.items():
            records=pd.read_csv(root/trait/'aod/main/ref_any_inputs.tsv', sep='\t').set_index('field')
            for kind in ['reference_fields_expected','reference_fields_missing']:
                values=json.loads(records.at[kind,'value'])
                for field in (values if isinstance(values,list) else [values]):
                    definitions.append((trait,label,kind,str(field).removeprefix('p')))
        tables['reference_fields']=pd.DataFrame(definitions,columns=['trait','endpoint','definition','UKB_field'])
        snapshot=cad/'aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz'
        endpoint=tables['bwas_runs'].set_index('trait').at['cvd_cad','Endpoint SHA-256']
        if sha256(snapshot)!=endpoint:
            raise ValueError('CAD phenotype snapshot differs from the one used for the BWAS')
        tables['baseline_characteristics']=baseline_characteristics(cases1,phe)
        tables['bbc_policy_value']=pd.read_excel(full/'BBC_twins.xlsx','policy_value')
        if set(tables['bbc_policy_value'].panel)!={'bbc','met_bbc'}:
            raise ValueError('Missing BBC or NMR + BBC policy estimates for Table S7')
        tables['manuscript_index']=pd.DataFrame(TABLE_INDEX.items(),columns=['table','source'])
    out.parent.mkdir(parents=True,exist_ok=True)
    with pd.ExcelWriter(out,engine='xlsxwriter',engine_kwargs={'options':{'strings_to_urls':False}}) as writer:
        for name,tab in tables.items():
            tab.to_excel(writer,sheet_name=name,index=False,freeze_panes=(1,1))
            ws=writer.sheets[name]; ws.autofilter(0,0,len(tab),len(tab.columns)-1)
            for j,k in enumerate(tab.columns):ws.set_column(j,j,min(55,max(12,len(k)+2,tab[k].astype(str).str.len().quantile(.9)+2)))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--analysis-root',type=Path,required=True);a.add_argument('--output',type=Path,required=True);args=a.parse_args()
    build(args.analysis_root,args.output)
