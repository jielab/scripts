"""Reconcile the record-review workload with the frozen participant projections."""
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
