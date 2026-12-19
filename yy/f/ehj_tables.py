"""Reanalyze saved outer-test projections and prepare aggregate inputs for base R."""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from file_lock import file_lock
from ehj_workbooks import SPEC, result_text, write_workbooks
from ehj_panel_data import molecular_panels, record_panels, score_bands, twin_panels
from paper_dates import SOURCES
from paper_history import evidence_groups

TRAITS = ("cvd_cad", "mi", "cvd_hfail", "cvd_afib", "cvd_pad", "stroke_i")
SOURCE_COLS = ["eid","icd_state","icd_days","ref_days","ref_state","any_followup_days",
               "any_first_days","any_undated","src_icd10_days","src_icd10_undated",
               "src_icd9_days","src_srd_days","src_raw_gp_days","src_gp_days",
               "src_death_days","src_procedure_days","src_lipid_rx_days","baseline_lipid_i0"]
SEED = 2026


def file_sha(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def private(base, tag, hashes, columns=None):
    path = base/"tmp/c1_timing_twins"/(tag+"_LOCAL_ONLY.tsv.gz")
    if file_sha(path) != hashes[path.name]:
        raise ValueError(f"Projection differs from the corresponding fitted workbook: {path.name}")
    d = pd.read_csv(path, sep="\t", usecols=columns, dtype={"eid": str, "family": str, "group": str})
    if d.eid.isna().any() or d.eid.duplicated().any():
        raise ValueError(f"Missing or duplicated eid in {path.name}")
    return d


def date_results(d):
    incident = d[d.icd_state.eq("incident") & d.any_followup_days.ge(0)].copy()
    early = incident[incident.icd_days.between(1,365)]
    day = np.unique(np.r_[np.arange(-14610, -365, 91),np.arange(-365, 0, 7),np.arange(0,366,2),365])
    curves = []
    for source, col in SOURCES.items():
        v = np.sort(early.loc[early[col].le(early.any_followup_days),col].dropna())
        curves.extend(dict(source=source, day=t, recorded=int(n), N=len(early))
                      for t,n in zip(day,np.searchsorted(v,day,side="right")))
    breaks = [0,90,365,730,1826,3652,np.inf]
    labels = ["1–90 d","91–365 d","Year 2","Years 3–5","Years 6–10",">10 y"]
    incident["interval"] = pd.cut(incident.icd_days,breaks,labels=labels)
    incident["prior"] = incident.ref_state.eq("prevalent")
    bins = incident.groupby("interval",observed=False).prior.agg(["size","sum"]).reset_index()
    bins.columns = ["interval","N","prior"]
    discord = incident[incident.prior].copy()
    discord["lag"] = (discord.icd_days - discord.ref_days)/365.25
    lags = []
    for name, part in discord.groupby(np.where(discord.icd_days.le(365),"Year 1","After year 1")):
        v=np.sort(part.lag.dropna())
        lags.extend(dict(period=name,years=t,recorded=np.searchsorted(v,t,side="right"),N=len(v),
                         median=np.median(v)) for t in np.arange(0,61,.5))
    return dict(date_curve=pd.DataFrame(curves),date_bins=bins,date_lag=pd.DataFrame(lags))


def hist_curves(scores):
    rows=[]
    for label, mask in [("Pre-baseline anchors",scores.anchor_or_query.eq("prevalent_anchor")),
                        ("First-year, prior REF",scores.REF_prior),
                        ("First-year, no prior record",scores.no_prior_any_source),
                        ("Later anchors",scores.anchor_or_query.eq("later_anchor"))]:
        x=scores.loc[mask,"similarity_score"]
        if len(x):
            counts, edges=np.histogram(x,bins=np.linspace(0,1,26))
            rows.extend(dict(label=label,mid=(l+r)/2,count=n,N=len(x),median=x.median())
                        for l,r,n in zip(edges,edges[1:],counts))
    return pd.DataFrame(rows)


def history_results(d, scores, screen, threshold, reps):
    target=scores[scores.anchor_or_query.eq("first_year")].merge(d,on="eid",how="left",validate="1:1")
    target=target.merge(screen,on="eid",how="left",validate="1:1")
    if target.icd_state.isna().any() or target.score.isna().any() or target.cut.nunique()!=1:
        raise ValueError("First-year target projection or phenotype is incomplete")
    early,no,records=evidence_groups(target)
    if not early.all() or (no & records["REF prior"]).any():
        raise ValueError("Invalid first-year history labels")
    q=target.loc[no | records["REF prior"]].copy()
    q["positive"]=records["REF prior"][no | records["REF prior"]]
    q["flag"]=q.score.ge(q.cut)
    tr=q.baseline_lipid_i0
    cells=[]
    for name,mask in [("All",np.ones(len(q),bool)),("Untreated",tr.eq(0)),("Treated",tr.eq(1)),("Unknown",~tr.isin([0,1]))]:
        for flag in (False,True):
            g=q[mask & q.flag.eq(flag)]
            cells.append(dict(treatment=name,flag=int(flag),N=len(g),positive=int(g.positive.sum())))
    cell=pd.DataFrame(cells)
    observed=cell[cell.treatment.eq("All")].sort_values("flag")
    orig=threshold.query("panel=='All analytes'").iloc[0]
    tn,fp=(observed.N-observed.positive).tolist()
    fn,tp=observed.positive.tolist()
    if [tp,fn,fp,tn]!=[orig.TP,orig.FN,orig.FP,orig.TN] or not np.isclose(target.cut.iloc[0],orig.cut):
        raise ValueError("Frozen threshold reconstruction disagrees with native counts")
    # Fixed threshold is independent. The rank/workload curve is a retrospective description.
    # A tied score block is either all included or all excluded.
    tab=q.groupby("score",sort=True).positive.agg(["sum","size"]).sort_index(ascending=False).cumsum()
    review=[]
    for v in np.linspace(0,1,21):
        t=tab[tab["size"] <= np.round(v*len(q),8)]
        n,c=(0,0) if t.empty else map(int,t.iloc[-1][["size","sum"]])
        review.append(dict(budget=v,N=n,positive=c,total_N=len(q),total_positive=int(q.positive.sum())))
    # Same-treatment concordance: only case/control pairs in the same treatment stratum count.
    # Pool concordant pairs and pair mass, including half credit for tied scores.
    g=q[q.baseline_lipid_i0.isin([0,1])].copy()
    fam=pd.factorize(g.family)[0]
    blocks=[]
    for block in [g, *[part for _,part in g.groupby("baseline_lipid_i0")]]:
        if block.empty:
            continue
        ix=np.argsort(block.score.to_numpy(),kind="stable")
        sc=block.score.to_numpy()[ix]
        blocks.append((block.positive.to_numpy()[ix],fam[g.index.get_indexer(block.index)][ix],
                       np.r_[0,np.flatnonzero(np.diff(sc))+1]))
    def concordance(m):
        numer=[]; denom=[]
        for y, f, start in blocks:
            wt=m[f]
            pos=np.add.reduceat(wt*y,start)
            neg=np.add.reduceat(wt*(~y),start)
            numer.append(pos@(np.cumsum(neg)-.5*neg))
            denom.append(pos.sum()*neg.sum())
        pooled=numer[0]/denom[0] if denom and denom[0]>0 else np.nan
        within=sum(numer[1:])/sum(denom[1:]) if sum(denom[1:]) else np.nan
        return [within,pooled,within-pooled]
    rng=np.random.default_rng(SEED)
    nf=len(np.unique(fam))
    pt=concordance(np.ones(nf))
    bs=np.array([concordance(np.bincount(rng.integers(nf,size=nf),minlength=nf)) for _ in range(reps)]) if nf else np.empty((0,3))
    conditional=[]
    for j,label in enumerate(["Within treatment","Marginal, verified treatment","Within minus marginal"]):
        valid=bs[:,j][np.isfinite(bs[:,j])]
        families=g.groupby("positive").family.nunique().reindex([False,True],fill_value=0)
        ci=np.quantile(valid,[.025,.975]) if len(valid)>=max(20,.8*reps) and min(families)>=2 else [np.nan]*2
        conditional.append(dict(contrast=label,estimate=pt[j] if min(families)>=2 else np.nan,lower=ci[0],upper=ci[1],
                                positive=int(g.positive.sum()),reference=int((~g.positive).sum()),
                                families=nf,draws=len(valid)))
    conditional=pd.DataFrame(conditional)
    traj=scores.merge(d[["eid","icd_days","baseline_lipid_i0"]],on="eid",how="left",validate="1:1")
    if traj.icd_days.isna().any() or traj.icd_days.eq(0).any():
        raise ValueError("Unmapped or same-day hospital date in history anchors")
    traj["period"]=pd.cut(traj.icd_days,[-np.inf,-3653,-1827,-366,-1,90,365,730,1826,3652],
                          labels=["Prior >10 y","Prior 5–10 y","Prior 1–5 y","Prior ≤1 y","1–90 d",
                                  "91–365 d","Year 2","Years 3–5","Years 6–10"])
    timeline=[]
    for lab,sub in [("All",traj),("Untreated",traj[traj.baseline_lipid_i0.eq(0)]),
                    ("Treated",traj[traj.baseline_lipid_i0.eq(1)])]:
        for band,part in sub.groupby("period",observed=True):
            vals=part.similarity_score
            timeline.append(dict(treatment=lab,period=band,N=len(vals),median=vals.median(),
                                 q25=vals.quantile(.25),q75=vals.quantile(.75)))
    return dict(score_bands=score_bands(q,reps,SEED),score_timing=pd.DataFrame(timeline),history_curves=hist_curves(scores),review_curve=pd.DataFrame(review),threshold_cells=cell,
                conditional_auc=conditional)


def decompose(q,reps):
    """Symmetric two-group composition decomposition, with paired family resampling."""
    bounds=q.level.agg(["min","max"]).to_numpy()
    if bounds[0]==bounds[1]:
        return pd.DataFrame(columns=["term","estimate","lower","upper","valid_draws"])
    pair=q[q.level.isin(bounds)].copy()
    group=pair.level.eq(bounds[1]).to_numpy(int)
    y=pair.y.to_numpy(int); w=pair.w.to_numpy(); err=pair.loss.to_numpy()
    family=pd.factorize(pair.group)[0]; n=family.max()+1
    code=2*group+y
    def estimate(m):
        weight=w*m[family]
        counts=np.bincount(code,weights=weight,minlength=4).reshape(2,2)
        total=np.bincount(code,weights=weight*err,minlength=4).reshape(2,2)
        if counts.min()<=0:return np.full(5,np.nan)
        p=counts[:,1]/counts.sum(axis=1)
        non,case=(total/counts).T
        mix=np.diff(p)[0]*(case.mean()-non.mean())
        cases=p.mean()*np.diff(case)[0]
        noncases=(1-p.mean())*np.diff(non)[0]
        delta=np.diff(total.sum(axis=1)/counts.sum(axis=1))[0]
        return [delta,mix,cases,noncases,cases+noncases]
    pt=np.array(estimate(np.ones(n)))
    rng=np.random.default_rng(SEED)
    bs=np.array([estimate(np.bincount(rng.integers(n,size=n),minlength=n)) for _ in range(reps)])
    good=np.isfinite(bs).all(axis=1); n_valid=int(good.sum())
    ci=np.quantile(bs[good],[.025,.975],axis=0) if n_valid>=max(20,.8*reps) else np.full((2,5),np.nan)
    if np.isfinite(pt[0]) and not np.isclose(pt[0],pt[1:4].sum()):
        raise ArithmeticError("Brier components do not sum")
    return pd.DataFrame(dict(term=["Total","Event frequency","Error in cases","Error in noncases","Fixed event mix"],
                      estimate=pt,lower=ci[0],upper=ci[1],valid_draws=n_valid))


def match_results(policy,risk,gradient,reps):
    z=policy.merge(risk,how="left",on="eid",validate="1:1")
    if z.w.notna().sum()!=len(risk) or z.w.notna().sum()!=gradient.known.sum() or len(z)!=gradient.eligible.sum():
        raise ValueError("Policy cohort and fixed-horizon outcome totals disagree")
    ordered=gradient.query("level>=0").sort_values("level")
    import re
    cuts=[int(re.findall(r"[0-9]+",str(s))[-1]) for s in ordered.count_range.iloc[:-1]]
    z["level"]=np.where(z.post_complete,np.searchsorted(cuts,z.post_count),-1)
    d=z[z.w.notna()].copy()
    if (d.w<=0).any() or d.group.isna().any():
        raise ValueError("Invalid known-outcome weights or families")
    d["loss"]=(d.y-d.molecular_risk)**2
    for row in gradient.itertuples():
        g=d[d.level.eq(row.level)]
        if len(g)!=row.known or len(z[z.level.eq(row.level)])!=row.eligible or g.y.sum()!=row.cases or not np.isclose(np.average(g.loss,weights=g.w),row.Brier):
            raise ValueError(f"Reconstructed count group differs from published inputs: {row.count_range}")
    # Donor-derived molecular risk bins; endpoints and risk model stay fixed in the outer test.
    riskbins=[]
    for (level,rb),v in d.groupby(["level","post_bin"]):
        if len(v)<5:continue
        riskbins.append(dict(level=level,risk_bin=rb,N=len(v),event_N=int(v.y.sum()),weight=v.w.sum(),
            brier=np.average(v.loss,weights=v.w),observed=np.average(v.y,weights=v.w),
            predicted=np.average(v.molecular_risk,weights=v.w)))
    # Same molecular-risk bins for both predictions to compare calibration in identical patients.
    cal=[]
    for rb,v in d.groupby("post_bin"):
        for kind in ["clinical_risk","molecular_risk"]:
            cal.append(dict(bin=rb,model=kind,N=len(v),cases=int(v.y.sum()),predicted=np.average(v[kind],weights=v.w),
                           observed=np.average(v.y,weights=v.w)))
    return dict(**twin_panels(z,d,reps,SEED),decomposition=decompose(d[d.level.ge(0)],reps),risk_by_count=pd.DataFrame(riskbins),
                policy_calibration=pd.DataFrame(cal))


def cross_endpoints(root):
    rows=[]
    for trait in TRAITS:
        for layer in ["met","prot","prot_met"]:
            path=root/trait/"main/c1_timing_twins"/(layer+".xlsx")
            if not path.exists():continue
            with pd.ExcelFile(path) as book:
                prov=book.parse("provenance").iloc[0]
                if prov.trait!=trait or prov.layer!=layer:raise ValueError(f"Mislabelled file: {path}")
                item=dict(trait=trait,layer=layer,fit_signature=prov.fit_signature)
                if "four_groups" in book.sheet_names:
                    g=book.parse("four_groups").set_index("group")
                    r=g.loc["REF_prior"]
                    item.update(pos=r.N_outer_test,neg=g.loc["no_prior_any_source","N_outer_test"],
                               auc=r.get("AUC_vs_no_prior"),auc_lo=r.get("AUC_lower"),auc_hi=r.get("AUC_upper"))
                if "density_contrast" in book.sheet_names:
                    c=book.parse("density_contrast")
                    if len(c):item.update(delta=c.iloc[0].difference,lo=c.iloc[0].lower,hi=c.iloc[0].upper)
                rows.append(item)
    return pd.DataFrame(rows)


def collect(base,reps):
    datefile=base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz"
    d=pd.read_csv(datefile,sep="\t",usecols=SOURCE_COLS,dtype={"eid":str},low_memory=False)
    if d.eid.duplicated().any() or d.eid.isna().any():raise ValueError("Invalid snapshot identifiers")
    tables=date_results(d)
    patterns=pd.read_excel(base/"aod/main/diagnosis_sources.xlsx",sheet_name="source_patterns")
    tables.update(record_panels(d,patterns))
    native_date=pd.read_excel(base/"aod/main/diagnosis_sources.xlsx",sheet_name="baseline_discordance")
    for p,part in [("Days 1–365",tables["date_bins"].iloc[:2]),("After day 365",tables["date_bins"].iloc[2:])]:
        v=native_date[native_date.ICD_period.eq(p)]
        if part.N.sum()!=v.ICD_incident.max() or part.prior.sum()!=v.loc[v.REF_state.eq("prevalent"),"N"].sum():
            raise ValueError("Phenotype dates disagree with the native date audit")
    tables["endpoints"]=cross_endpoints(base.parent)
    # Read the native workbooks, not a cached paper report. Reuse the source eligibility definitions.
    hashes={}
    meta=[]
    shared=["density_gradient","density_contrast","policy_value","policy_pruning","neighbor_models","four_groups"]
    read={"met":["four_features","history_increment","history_contrasts","history_threshold","history_centres",
                 "four_overlap","policy_thresholds","lasso_differences"],
          "prot_met":["lasso_status","lasso_coefficients","lasso_path","lasso_performance","lasso_differences"],"prot":[]}
    for layer in read:
        path=base/"main/c1_timing_twins"/(layer+".xlsx")
        with pd.ExcelFile(path) as book:
            record=book.parse("provenance").iloc[0].to_dict()
            if record["trait"]!=base.name or record["layer"]!=layer:raise ValueError(f"Wrong input {path}")
            hashes.update(json.loads(record.pop("private_hashes")))
            meta.append(record)
            for s in dict.fromkeys(shared+read[layer]):
                if s in book.sheet_names:
                    t=book.parse(s).assign(layer=layer)
                    tables[s]=pd.concat([tables[s],t],ignore_index=True) if s in tables else t
    tables.update(molecular_panels(tables["four_features"]))
    records=pd.DataFrame(meta)
    dx=json.loads((base/"aod/qc/dx_manifest.json").read_text())
    if not records.snapshot_sha256.eq(dx["endpoint_sha256"]).all() or records.roster_sha256.nunique()!=1:
        raise ValueError("Fit roster or endpoint mismatch")
    tables["source_runs"]=records.assign(new_bootstrap_draws=reps,phenotype_file_sha256=file_sha(datefile))
    read_local=lambda tag,cols=None: private(base,tag,hashes,cols)
    tables.update(history_results(d,read_local("met_four_group_scores"),read_local("met_screen"),tables["history_threshold"],reps))
    g=tables["density_gradient"].query("layer=='met'")
    policy=read_local("met_policy",["eid","molecular_risk","clinical_risk","post_complete","post_bin","post_count",
                          "neighbor_risk","blended_risk","risk_only_loss","support_expected_loss"])
    risk=read_local("met_risk",["eid","group","y","w"])
    tables.update(match_results(policy,risk,g,reps))
    return tables


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trait-dir",type=Path,required=True)
    ap.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    ap.add_argument("--bootstrap",type=int,default=1000)
    ap.add_argument("--output-dir",type=Path)
    a=ap.parse_args()
    if a.bootstrap<20:ap.error("At least 20 bootstrap draws required")
    b=a.trait_dir.resolve()
    dest=(a.output_dir or (b.parent/"paper"/b.name/"ehj")).resolve()
    dest.mkdir(parents=True,exist_ok=True)
    with file_lock(b/"qc/paper.lock"),file_lock(b/"qc/c1_timing_twins/study.lock"),tempfile.TemporaryDirectory(dir=dest.parent) as td:
        stage=Path(td); sources=stage/"source";sources.mkdir()
        tabs=collect(b,a.bootstrap)
        for name,table in tabs.items():
            table.to_csv(sources/(name+".tsv"),sep="\t",index=False)
        write_workbooks(stage,tabs)
        (stage/"paper_results.md").write_text(result_text(tabs),encoding="utf-8")
        (stage/"Figure_legends.md").write_text("\n\n".join(f"## {fig}. {spec['title']}\n\n{spec['legend']}" for fig,spec in SPEC.items())+"\n",encoding="utf-8")
        rcmd=["bash",a.r_bin] if a.r_bin.endswith(".sh") else [a.r_bin]
        subprocess.run([*rcmd,str(Path(__file__).with_name("ehj_figures.R")),str(sources),str(stage)],check=True)
        for key in SPEC:
            if not all((stage/(key+s)).is_file() for s in (".pdf",".png",".out.xlsx")):
                raise RuntimeError(f"Incomplete figure set for {key}")
        # Publish only after all files have rendered. Roll back on an interrupted rename sequence.
        backup=stage/"old"; backup.mkdir()
        written=[]
        try:
            for p in [x for x in stage.iterdir() if x!=backup]:
                target=dest/p.name; old=backup/p.name
                if target.exists():os.replace(target,old)
                written.append((target,old,p))
                os.replace(p,target)
        except BaseException:
            for target,old,p in reversed(written):
                if target.exists():os.replace(target,p)
                if old.exists():os.replace(old,target)
            raise
    print(f"{b.name}: {dest}",flush=True)


if __name__=="__main__":
    main()
