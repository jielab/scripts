"""Reanalyze saved outer-test projections and prepare aggregate inputs for base R."""

# Source-specific timing, treatment context and joint baseline discordance.
from pathlib import Path
import hashlib
import os
import tempfile

import numpy as np
import pandas as pd

from file_lock import file_lock

SOURCES = {"SRD":"src_srd_days","GP":"src_gp_days","Lipid Rx":"src_lipid_rx_days",
           "ICD-10":"icd_days","UKB REF":"ref_days","Mapped FOD":"any_first_days"}
INTERVALS = ("< -5 y","-5 to -1 y","-365 to -1 d","Day 0","1 to 90 d","91 to 365 d","1 to 5 y","> 5 y")


def rx_offsets(cohort, phe, cache):
    """Read UKB raw prescribing once across traits. BNF 2.12 is treatment context."""
    paths = [Path(phe)/"rap/raw"/(s+ext) for s in ("gp_scripts","gp_script") for ext in (".tsv.gz",".tsv")]
    src = next((p for p in paths if p.is_file()), None)
    missing = pd.DataFrame(index=cohort.index, columns=["src_lipid_rx_days","src_any_rx_days"], dtype=float)
    if src is None:
        return missing, "raw GP prescribing unavailable"
    from dx_dates import SPECIAL
    ident = cohort.eid.astype(str)
    birth = pd.Series(pd.to_datetime(cohort.birth_date,errors="coerce").values,index=ident)
    sig = hashlib.sha256((str(src.resolve())+str((src.stat().st_size,src.stat().st_mtime_ns))+"bnf-v2").encode()
                         +pd.util.hash_pandas_object(birth,index=True).values.tobytes()).hexdigest()[:24]
    cache=Path(cache); cache.mkdir(parents=True,exist_ok=True)
    path=cache/(sig+".tsv.gz")
    with file_lock(cache/(sig+".lock")):
        if not path.is_file():
            cols=pd.read_csv(src,sep="\t",nrows=0).columns
            if not {"eid","bnf_code","issue_date"}<=set(cols):
                raise ValueError(f"Expected eid, bnf_code and issue_date in {src}")
            earliest=None
            for chunk in pd.read_csv(src,sep="\t",dtype=str,usecols=["eid","bnf_code","issue_date"],chunksize=600000):
                chunk=chunk[chunk.eid.isin(birth.index)].copy()
                dates=chunk.issue_date.str.strip()
                iso=pd.to_datetime(dates,format="%Y-%m-%d",errors="coerce")
                dates=iso.fillna(pd.to_datetime(dates,format="%d/%m/%Y",errors="coerce"))
                dates=dates.mask(dates.isin(pd.to_datetime(SPECIAL)) | dates.lt(chunk.eid.map(birth)))
                bnf=chunk.bnf_code.fillna("").str.strip()
                lipid=bnf.str.match(r"^(0212|0?2\.12(?:\.|$))")
                part=pd.DataFrame(dict(eid=chunk.eid,any_rx=dates,lipid_rx=dates.where(lipid))).groupby("eid").min()
                earliest=part if earliest is None else pd.concat([earliest,part]).groupby(level=0).min()
            if earliest is None:
                earliest=pd.DataFrame(columns=["any_rx","lipid_rx"],index=pd.Index([],name="eid"))
            with tempfile.NamedTemporaryFile(dir=cache,suffix=".gz",delete=False) as f:
                tmp=Path(f.name)
            try:
                earliest.to_csv(tmp,sep="\t",compression="gzip"); os.replace(tmp,path)
            finally:
                tmp.unlink(missing_ok=True)
    rx=pd.read_csv(path,sep="\t",dtype={"eid":str}).set_index("eid")
    baseline=pd.to_datetime(cohort.date_attend,errors="coerce")
    for k in ("lipid_rx","any_rx"):
        missing["src_"+k+"_days"]=(pd.to_datetime(ident.map(rx[k]),errors="coerce")-baseline).dt.days
    return missing,"raw GP scripts; BNF 2.12 lipid-regulating drugs"


def date_tables(d):
    valid=d.any_followup_days.ge(0) & ~d.icd_state.eq("invalid_followup")
    d=d[valid].copy()
    times={k:d[v].where(d[v].le(d.any_followup_days)) for k,v in SOURCES.items()}
    rows=[]; pairs=[]; history=[]; treatment=[]
    incident=d.icd_state.eq("incident")
    early=incident & d.icd_days.between(1,365); prior=d.ref_state.eq("prevalent")
    populations={"All":pd.Series(True,index=d.index),"First-year ICD":early,
                 "ICD incident / REF prevalent":incident & prior}
    for pop,mask in populations.items():
        for k,s in times.items():
            a=s[mask]
            bins=pd.cut(a,[-np.inf,-1827,-366,-1,0,90,365,1826,np.inf],labels=INTERVALS)
            for level,n in bins.value_counts(sort=False).items():
                rows.append(dict(population=pop,source=k,interval=str(level),N=int(n),dated=int(a.count()),eligible=len(a)))
            for l,t in times.items():
                if k==l:continue
                v=a-t[mask]; both=v.notna(); n=int(both.sum())
                pairs.append(dict(population=pop,source=k,other=l,eligible=len(a),both=n,
                    only_source=int((a.notna() & t[mask].isna()).sum()),median_days=v.median() if n else np.nan,
                    q25=v.quantile(.25) if n else np.nan,q75=v.quantile(.75) if n else np.nan,
                    same_day=int(v.eq(0).sum()),pre_vs_post=int((a.le(0) & t[mask].gt(0)).sum())))
        for field in ("baseline_lipid_i0","baseline_bp_i0","baseline_dm_i0"):
            for val,lab in ((0,"nonuser"),(1,"user"),(-1,"unknown")):
                status=d[field].fillna(-1)
                treatment.append(dict(population=pop,field=field,response=lab,N=int((mask & status.eq(val)).sum()),eligible=int(mask.sum())))
    for key,mask in (("Days 1–365",early),("After day 365",incident & d.icd_days.gt(365))):
        for state,n in d.loc[mask,"ref_state"].value_counts().items():
            history.append(dict(ICD_period=key,REF_state=state,N=int(n),ICD_incident=int(mask.sum())))
    # Recurrent, observed joint patterns in the first ICD year, each shared by at least five people.
    # Keep eligibility counts for rare combinations without exporting individual calendars.
    dt=pd.DataFrame({k:pd.cut(t[early],[-np.inf,-1827,-366,-1,0,90,365,1826,np.inf],
                              labels=INTERVALS).astype("string").fillna("Undated") for k,t in times.items()})
    patterns=dt.value_counts().rename("N").reset_index()
    patterns=patterns[patterns.N>=5].copy()
    patterns["REF_history"]=np.where(patterns["UKB REF"].isin(INTERVALS[:4]),"On/before baseline","Other or undated")
    return {"source_patterns":patterns,"source_intervals":pd.DataFrame(rows),"pairwise_dates":pd.DataFrame(pairs),
            "baseline_discordance":pd.DataFrame(history),"baseline_treatment":pd.DataFrame(treatment)}


# Ehj tables
# Write one illustrated result's numerical inputs and definitions to each workbook.
import json

from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

SPEC = json.loads(Path(__file__).with_name("ehj_figure_sources.json").read_text(encoding="utf-8"))


def write_workbooks(dest, tables, specs=SPEC, outcome=None):
    for fig,info in specs.items():
        with pd.ExcelWriter(dest/(fig+".out.xlsx"),engine="openpyxl") as writer:
            definition = {"Figure":fig,"Outcome":outcome or tables["source_runs"].trait.iloc[0],
                          "Title":info["title"],"Legend":info["legend"],
                          "Tables":", ".join(info["tables"])}
            if fig=="Fig3":
                definition["Pathway annotations"]="KEGG hsa04979, hsa00010, M00088 and hsa00360. https://www.kegg.jp/pathway/hsa04979 | https://www.kegg.jp/pathway/hsa00010 | https://www.kegg.jp/module/M00088 | https://www.kegg.jp/pathway/hsa00360"
            pd.DataFrame(definition.items(),columns=["Field","Description"]).to_excel(writer,sheet_name="figure",index=False)
            sheet=writer.sheets["figure"]
            sheet.column_dimensions["A"].width=20
            sheet.column_dimensions["B"].width=110
            for cell in sheet["B"]:
                cell.alignment=Alignment(vertical="center",wrap_text=True)
                sheet.row_dimensions[cell.row].height=max(18,16*((len(str(cell.value))+98)//99))
            for name in [*info["tables"],"source_runs"]:
                frame=tables[name]
                frame.to_excel(writer,sheet_name=name,index=False,freeze_panes=(1,1))
                sheet=writer.sheets[name]
                sheet.auto_filter.ref=sheet.dimensions
                for col,field in enumerate(frame.columns,1):
                    sample=frame[field].iloc[:100].astype(str).str.len()
                    width=max(len(field),int(sample.max()) if len(sample) else 0)
                    sheet.column_dimensions[get_column_letter(col)].width=min(66,max(12,width+2))
            for sheet in writer.sheets.values():
                for cell in sheet[1]:
                    cell.font=Font(name="Calibri",size=11,bold=True,color="FFFFFF")
                    cell.fill=PatternFill("solid",fgColor="216057")


def result_text(tables):
    def pick(table, **filters):
        frame=tables[table]
        for col,value in filters.items():
            if col not in frame:return pd.DataFrame()
            frame=frame[frame[col].eq(value)]
        return frame

    def interval(row):
        if pd.isna(row["lower"]) or pd.isna(row["upper"]):return " (interval unavailable)"
        return f" (95% CI {row['lower']:+.5f} to {row['upper']:+.5f})"

    trait=tables["source_runs"].trait.iloc[0]
    bins=tables["date_bins"].iloc[:2]
    lines=[f"# {trait}", "## Timing and the first-year metabolic phenotype",
           f"Among {bins.N.sum():,} first-year ICD cases, {bins.prior.sum():,} had REF on or before baseline."]
    g=pick("four_groups",layer="met",group="REF_prior").iloc[0]
    ref=pick("four_groups",layer="met",group="no_prior_any_source").iloc[0]
    if pd.notna(g.get("AUC_vs_no_prior")):
        lines.append(f"In the held-out sample, {int(g.N_outer_test):,} cases had strictly pre-baseline REF and {int(ref.N_outer_test):,} had no prior record. The full-anchor AUC was {g.AUC_vs_no_prior:.3f} (95% CI {g.AUC_lower:.3f} to {g.AUC_upper:.3f}).")
    for row in pick("history_increment",metric="AUC").to_dict("records"):
        lines.append(f"Adding the frozen score to age, sex and lipid treatment changed first-year history-classification AUC by {row['difference']:+.4f}"+interval(row)+".")
    v=tables["volcano"]
    if v.q.notna().any():
        lines.append(f"In the full assayed first-year sample, {sum(v.q<.05)} of {v.q.notna().sum()} estimable metabolic features differed by REF history at FDR < 0.05. Source-specific definitions may share underlying records.")
    lines.append("## Clinical plus protein prediction over ten years")
    for cohort in ["All ICD eligible","REF baseline eligible"]:
        rows=pick("lasso_differences",layer="prot_met",arm="REF + metabolic screen",reference="ICD only",test_set=cohort)
        if not rows.empty:
            lines.append(f"**{cohort}.** The common test cohort comprised {int(rows.test_N.iloc[0]):,} participants with {int(rows.cases.iloc[0]):,} observed events.")
            for row in rows.to_dict("records"):
                lines.append(f"- Paired change in {row['metric']}, screened minus conventional, {row['difference']:+.5f}"+interval(row)+".")
    coef=tables["lasso_coefficients"].pivot(index="feature",columns="arm",values="coefficient")
    for feature in ["GDF15","NTPROBNP","PCSK9"]:
        if feature in coef.index and {"ICD only","REF + metabolic screen"}<=set(coef.columns):
            lines.append(f"{feature} coefficient changed from {coef.loc[feature,'ICD only']:.4f} to {coef.loc[feature,'REF + metabolic screen']:.4f}. Each arm selected its penalty by validation.")
    lines.append("## Matched twin count and prediction error")
    band=pick("density_gradient",layer="met")
    band=band[band.level>=0].sort_values("level")
    if len(band)>1:
        lo,hi=band.iloc[0],band.iloc[-1]
        lines.append(f"Average Brier scores were {lo.Brier:.5f} at {lo.count_range} twins and {hi.Brier:.5f} at {hi.count_range} twins. Case-specific error was {lo.case_Brier:.4f} and {hi.case_Brier:.4f}, respectively.")
    for row in pick("density_contrast",layer="met").to_dict("records"):
        lines.append(f"The risk-standardized high-minus-low Brier difference was {row['difference']:+.5f}"+interval(row)+".")
    z=tables["loss_forecast_test"].iloc[0]
    lines.append(f"Adding twin support to the baseline error forecast changed mean squared forecast error from {z.risk_only_MSE:.8f} to {z.twin_support_MSE:.8f} (paired difference {z.difference:+.8f}, 95% CI {z.lower:+.8f} to {z.upper:+.8f}). These forecasts target the realized squared error for each individual.")
    return "\n\n".join(lines)+"\n"


# Ehj tables
import argparse
import subprocess

from paper_history import evidence_groups

TRAITS = ("cvd_cad", "mi", "cvd_hfail", "cvd_afib", "cvd_pad", "stroke_i")
SOURCE_COLS = ["eid","icd_state","icd_days","ref_days","ref_state","any_followup_days",
               "any_first_days","any_undated","src_icd10_days","src_icd10_undated",
               "src_icd9_days","src_srd_days","src_raw_gp_days","src_gp_days",
               "src_death_days","src_procedure_days","src_lipid_rx_days","baseline_lipid_i0"]
SEED = 2026
from scipy.cluster.hierarchy import leaves_list, linkage


# Aggregate plotting data for the YY manuscript. No identifiers are exported.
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


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["ehj-workbooks"]:
        del sys.argv[1]
        # A portable replay needs only the released aggregate tables and the drawing scripts.
        import argparse
        import os
        import subprocess
        import tempfile
        p=argparse.ArgumentParser(description="Redraw figures and workbooks from exported aggregate TSVs.")
        p.add_argument("source",type=Path)
        p.add_argument("output",type=Path)
        p.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
        a=p.parse_args()
        a.output.mkdir(parents=True,exist_ok=True)
        inputs={k for v in SPEC.values() for k in v["tables"]}|{"source_runs"}
        tables={k:pd.read_csv(a.source/(k+".tsv"),sep="\t") for k in inputs}
        with tempfile.TemporaryDirectory(dir=a.output) as tmp:
            dest=Path(tmp)
            rcmd=["bash",a.r_bin] if a.r_bin.endswith(".sh") else [a.r_bin]
            subprocess.run([*rcmd,str(Path(__file__).with_name("ehj_figures.R")),str(a.source),str(dest)],check=True)
            write_workbooks(dest,tables)
            for k in SPEC:
                for suffix in [".pdf",".png",".out.xlsx"]:
                    os.replace(dest/(k+suffix),a.output/(k+suffix))
    else:
        main()
