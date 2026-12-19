"""Hospital CAD during all follow-up: date audit and family-held-out history discrimination."""
import argparse
from pathlib import Path
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd


BANDS = ["Days 1–90", "Days 91–365", "Year 2", "Years 3–5", "Years 6–10", "After year 10"]
EDGES = [0, 90, 365, 730, 1826, 3652, np.inf]
PHE_COLUMNS = ["eid","icd_state","icd_days","ref_state","ref_days","any_followup_days","any_first_days",
               "any_undated","src_procedure_days","src_icd10_days","src_icd10_undated","src_srd_days",
               "src_gp_days","src_raw_gp_days","src_lipid_rx_days","baseline_lipid_i0"]


def read_part(path,cols):
    data = pd.read_csv(path,sep="\t",usecols=cols,dtype={"eid":str,"group":str,"family":str},low_memory=False)
    if data.eid.isna().any() or data.eid.duplicated().any():
        raise ValueError(f"Nonunique or missing participant identifier in {path.name}")
    return data


def intervals(frame):
    for label, start, end in [("All follow-up",0,np.inf),("Year 1",0,365),("Years 2–10",365,3652),
                              ("Years 1–10",0,3652),("After year 1",365,np.inf),*zip(BANDS,EDGES[:-1],EDGES[1:])]:
        yield label, frame[frame.icd_days.gt(start) & frame.icd_days.le(end)]


def family_auc(d, matched_treatment=False, reps=1000, seed=2026):
    """Within-treatment AUC pools only same-treatment pairs, weighted by their pair counts."""
    if matched_treatment:
        d=d[d.baseline_lipid_i0.isin([0,1])]
    d=d[d.prior | d.no_prior].sort_values("score",kind="stable")
    pos=d.prior.to_numpy()
    npos=int(pos.sum())
    result=dict(positive=npos,comparison=len(d)-npos,families=d.family.nunique(),auc=np.nan,lower=np.nan,upper=np.nan)
    if min(npos,len(d)-npos)<2:return result
    f=pd.factorize(d.family)[0]
    if (f<0).any():raise ValueError("Missing family in evaluation")
    sc=d.score.to_numpy(); n=f.max()+1
    strata=d.baseline_lipid_i0.to_numpy() if matched_treatment else np.zeros(len(d))
    parts=[]
    for value in np.unique(strata):
        idx=np.flatnonzero(strata==value)
        start=np.r_[0,np.flatnonzero(np.diff(sc[idx]))+1]
        parts.append((f[idx],pos[idx],start))
    def concordance(w):
        top=bottom=0.
        for ids,y,start in parts:
            a=np.add.reduceat(w[ids]*y,start); b=np.add.reduceat(w[ids]*(~y),start)
            top+=a@(np.cumsum(b)-b/2);bottom+=a.sum()*b.sum()
        return top/bottom if bottom else np.nan
    rng=np.random.default_rng(seed)
    result["auc"]=concordance(np.ones(n))
    if min(d.loc[d.prior,"family"].nunique(),d.loc[d.no_prior,"family"].nunique())>=5:
        draws=[concordance(np.bincount(rng.integers(n,size=n),minlength=n)) for _ in range(reps)]
        v=np.asarray(draws);v=v[np.isfinite(v)]
        if len(v)>=max(10, .8*reps):result["lower"],result["upper"]=np.quantile(v,[.025,.975])
    return result


def extend_score(args,layer,ph,roles,old,tmp):
    """Reapply the original full-anchor protocol to all held-out incident cases, checking archived scores."""
    study_dir=args.yy_dir.resolve()/"f"
    sys.path.insert(0,str(study_dir))
    from timing_study import frozen_scale, fitted
    from threadpoolctl import threadpool_limits
    source=args.ygb_phe/"Rdata"/(layer+".rds")
    with tempfile.TemporaryDirectory(dir=args.temp_dir) as work:
        work=Path(work)
        subprocess.run([args.r_bin,str(study_dir/"timing_matrix.R"),str(source),str(work)],check=True)
        ids=pd.read_csv(work/"ids.txt",header=None,dtype=str).iloc[:,0]
        features=(work/"features.txt").read_text().splitlines()
        if ids.duplicated().any():raise ValueError("Duplicate assay identifiers")
        arr=np.memmap(work/"baseline.f32",dtype="<f4",mode="r",shape=(len(ids),len(features)),order="F")
        d=ph.merge(roles,on="eid",validate="1:1").merge(pd.DataFrame({"eid":ids,"row":np.arange(len(ids))}),on="eid",validate="1:1")
        if len(d)!=len(roles):raise ValueError("Original assay participants and current matrix disagree")
        base=d.icd_state.eq("prevalent") & d.icd_days.lt(0) & ~d.src_icd10_undated
        later=d.icd_state.eq("incident") & d.icd_days.between(366,3652) & d.src_icd10_days.gt(365) & ~d.src_icd10_undated
        train=d.role.eq("training") & (base|later)
        target=d.role.eq("test") & d.icd_state.eq("incident") & d.icd_days.gt(0) & d.any_followup_days.ge(0) & ~d.src_icd10_days.le(0) & ~d.src_icd10_undated
        keep=train|target
        selected=d[keep].copy()
        fit=train[keep].to_numpy();query=target[keep].to_numpy();positive=base[keep].to_numpy()
        weight=np.ones(len(selected))
        for flag in (positive,~positive):
            m=fit&flag;weight[m]=fit.sum()/(2*m.sum())
        with threadpool_limits(limits=args.cores):
            x,_=frozen_scale(arr[selected.row.to_numpy()],fit)
            s=fitted(x,fit,positive.astype(int),weight,query)
        new=selected.loc[query,["eid"]].assign(score=s.astype(np.float32))
    # Family labels from the actual frozen test exports. First-year and later events after ten
    # years have known event/follow-up times. Earlier deaths/censoring never create extra cases.
    fam=read_part(getattr(args,"projection_families",None) or tmp/(layer+"_risk_LOCAL_ONLY.tsv.gz"),["eid","group"]).rename(columns={"group":"family"})
    fam=pd.concat([old[["eid","family"]],fam]).drop_duplicates()
    new=new.merge(fam,on="eid",how="left",validate="1:1")
    matched=old.merge(new,on="eid",suffixes=("_old","_new"),validate="1:1")
    if len(matched)!=len(old) or not np.allclose(matched.score_old,matched.score_new,atol=1e-4,rtol=0):
        raise ValueError("Recomputed scores differ from archived held-out incident scores. Check matrix, roles and study version.")
    if new.family.isna().any():raise ValueError("Missing family for newly scored participant")
    return new


def analyze(args):
    root=args.analysis_root; base=root/"cvd_cad";tmp=base/"tmp/c1_timing_twins"
    ph=read_part(base/"aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz",PHE_COLUMNS)
    cases=ph[ph.icd_state.eq("incident") & ph.icd_days.gt(0) & ph.any_followup_days.ge(0)].copy()
    if cases.icd_days.gt(cases.any_followup_days).any():raise ValueError("First hospital date beyond follow-up")
    cases["prior"]=cases.ref_state.eq("prevalent") & cases.ref_days.lt(0)
    cases["no_prior"]=cases.any_first_days.gt(0)&~cases.any_undated&~cases.ref_days.le(0)&~cases.src_procedure_days.le(0)
    if (cases.prior&cases.no_prior).any():raise ValueError("History groups overlap")
    dates=[];coverage=[];metrics=[];files=[]
    for interval,z in intervals(cases):
        prev=z.ref_state.eq("prevalent");before=-z.loc[z.prior,"ref_days"]
        dates.append(dict(interval=interval,hospital_cases=len(z),baseline_REF=int(prev.sum()),strict_prior=int(z.prior.sum()),
                          day_zero=int(z.ref_days.eq(0).sum()),prior_pct=100*prev.mean(),prior_over_5y=int((before>1826).sum()),
                          median_years_before_baseline=before.median()/365.25,median_REF_to_hospital_years=((z.icd_days-z.ref_days)[z.prior]/365.25).median(),
                          recorded_SRD_before=int(z.src_srd_days.lt(0).sum()),recorded_GP_before=int(z.src_gp_days.lt(0).sum()),
                          lipid_Rx_before=int(z.src_lipid_rx_days.lt(0).sum())))
    for layer in args.layers:
        roles=read_part(tmp/(layer+"_predictivity_LOCAL_ONLY.tsv.gz"),["eid","role"])
        old=read_part(tmp/(layer+"_four_group_scores_LOCAL_ONLY.tsv.gz"),["eid","family","anchor_or_query","similarity_score","REF_prior","no_prior_any_source"])
        old=old[old.anchor_or_query.isin(["first_year","later_anchor"])].rename(columns={"similarity_score":"score"})
        assayed=cases.merge(roles,on="eid",validate="1:1")
        held=assayed[assayed.role.eq("test")]
        original=held.merge(old,on="eid",validate="1:1")
        check=original[original.icd_days<=365]
        if len(original)!=len(old) or not np.array_equal(check.prior,check.REF_prior) or not np.array_equal(check.no_prior,check.no_prior_any_source):
            raise ValueError("Date labels or outer split disagree with archived first-year groups")
        projection=extend_score(args,layer,ph,roles,old,tmp) if args.ygb_phe else old[["eid","family","score"]]
        scored=held.merge(projection,on="eid",validate="1:1")
        if not np.isfinite(scored.score).all() or scored.family.isna().any():raise ValueError("Invalid projection")
        strata_assayed=dict(intervals(assayed));strata_held=dict(intervals(held))
        for name,z in intervals(scored):
            n=len(strata_held[name]); v=strata_assayed[name]
            coverage.append(dict(layer=layer,interval=name,assayed=len(v),outer_test=n,scored=len(z),prior_scored=int(z.prior.sum()),
                                 comparison_scored=int(z.no_prior.sum()),unresolved=int((~(z.prior|z.no_prior)).sum()),coverage_pct=100*len(z)/n if n else np.nan))
            # Do not silently pool an interval with missing scores as if it covered the entire horizon.
            if not len(z) or len(z)<n:continue
            for matched in [False,True]:
                entry=family_auc(z,matched)
                metrics.append(dict(layer=layer,interval=name,comparison_rule="Within baseline lipid-treatment strata" if matched else "All classifiable",**entry))
        for tag in ["four_group_scores","icd_first","screen","profile_scores","original_profiles","predictivity","risk"]:
            f=tmp/(layer+"_"+tag+"_LOCAL_ONLY.tsv.gz")
            if not f.exists():continue
            ids=read_part(f,["eid"])
            row=held[held.eid.isin(ids.eid)]
            files.append(dict(layer=layer,file=f.name,all_rows=len(ids),heldout_first_year=int(row.icd_days.le(365).sum()),
                              heldout_years_2_10=int(row.icd_days.between(366,3652).sum()),heldout_after_10=int(row.icd_days.gt(3652).sum())))
        a=next(r for r in metrics if r["layer"]==layer and r["interval"]=="Year 1" and r["comparison_rule"]=="All classifiable")
        native=pd.read_excel(base/"main/c1_timing_twins"/(layer+".xlsx"),sheet_name="four_groups").set_index("group")
        if not np.isclose(a["auc"],native.loc["REF_prior","AUC_vs_no_prior"],atol=1e-5):
            raise ValueError("Year-one AUC does not reproduce the native result")
    notes=[
        ("Population","One record per participant with a first qualifying post-baseline hospital CAD date during valid observed follow-up. Date/source coverage and assay/split populations have separate denominators."),
        ("History","Date audit uses baseline-or-earlier UK Biobank REF. Molecular positives require strictly earlier REF. Comparators use the original full-anchor rules for no prior record, including an available positive mapped onset offset, no undated evidence, and no baseline-or-earlier REF or procedure."),
        ("Score","The full-anchor score was fitted in training families to pre-baseline and days 366–3652 ICD anchors, then evaluated in different families. Later development anchors were labeled by ICD timing even if historical REF existed. Test labels are reconstructed from the phenotype dates, as saved flags are first-year-specific."),
        ("Uncertainty","Pointwise percentile intervals use 1,000 family bootstrap draws and hold the fitted model fixed. Each interval compares participants in that time window. A pooled AUC can depend on the distribution of admission times. Intervals with incomplete score coverage are omitted from AUC calculations."),
        ("Treatment","The within-treatment sensitivity pools comparable pairs within treated and untreated participants with known baseline lipid treatment. It uses the same full-anchor score and differs from the separate manuscript screening-score analysis."),
        ("Time","Day bands: 1–90, 91–365, 366–730, 731–1826, 1827–3652, and >3652. Summary intervals overlap and must not be added. Years use 365.25 days. Sources may overlap, and treatment alone does not identify CAD."),
        ("Mode","Matched original protocol on raw local assays" if args.ygb_phe else "Saved main-figure scores only; the dates have no ten-year restriction. The screen, alternate molecular fits and risk/predictivity exports belong to distinct models."),
    ]
    return {"Readme":pd.DataFrame(notes,columns=["Item","Description"]),"Dates":pd.DataFrame(dates),"Score coverage":pd.DataFrame(coverage),
            "History AUC":pd.DataFrame(metrics),"File coverage":pd.DataFrame(files)}


def save(tables,out):
    out.parent.mkdir(parents=True,exist_ok=True)
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    with tempfile.NamedTemporaryFile(dir=out.parent,suffix=".xlsx",delete=False) as f: temp=Path(f.name)
    try:
        with pd.ExcelWriter(temp,engine="openpyxl") as w:
            for name,frame in tables.items():
                frame.to_excel(w,sheet_name=name,index=False,freeze_panes=(1,1))
                sheet=w.sheets[name];sheet.auto_filter.ref=sheet.dimensions
                for cell in sheet[1]:
                    cell.fill=PatternFill("solid",fgColor="19566B");cell.font=Font(color="FFFFFF",bold=True,size=11)
                for j,key in enumerate(frame.columns,1):
                    width=min(58,max(len(key),frame[key].astype(str).str.len().max())+3)
                    sheet.column_dimensions[get_column_letter(j)].width=width if name!="Readme" or j==1 else 105
                    if pd.api.types.is_float_dtype(frame[key]):
                        for cell in list(sheet.columns)[j-1][1:]:cell.number_format="0.0000" if key in ("auc","lower","upper") else "0.00"
                if name=="Readme":
                    for idx in range(2,len(frame)+2):
                        sheet.cell(idx,2).alignment=Alignment(wrap_text=True,vertical="center");sheet.row_dimensions[idx].height=48
        os.replace(temp,out)
    finally:temp.unlink(missing_ok=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--analysis-root",type=Path,required=True,help="analysis/yy directory")
    p.add_argument("--out",type=Path,default=None)
    p.add_argument("--layers",nargs="+",choices=["met","prot"],default=["met","prot"])
    p.add_argument("--ygb-phe",type=Path,help="With Rdata/met.rds and/or prot.rds, recompute the original anchor fit and project all held-out post-baseline events, including >10 years.")
    p.add_argument("--yy-dir",type=Path,default=Path.cwd(),help="scripts/yy directory (for --ygb-phe)")
    p.add_argument("--r-bin",default=str(Path(__file__).resolve().parents[2] / "0f/0os.sh"))
    p.add_argument("--temp-dir",type=Path,help="Scratch directory for temporary binary assay matrices")
    p.add_argument("--cores",type=int,default=4)
    a=p.parse_args();out=a.out or a.analysis_root/"paper/ehj/submission/CAD_all_followup.xlsx"
    save(analyze(a),out);print(out.resolve())
