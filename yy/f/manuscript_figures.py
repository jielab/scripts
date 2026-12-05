"""Publish matched figures and source workbooks for one YY trait."""
import argparse
from contextlib import ExitStack
import json
import os
from pathlib import Path
import tempfile

import pandas as pd
from file_lock import file_lock
from publication_panels import (plt, select as pick, date_panels, history_panels, molecular_panels,
    prediction_panels, support_panels, sensitivity_panels, risk_sensitivities, policy_sensitivities, graphical)

NAMES={"cvd_cad":"Coronary artery disease","mi":"Myocardial infarction","cvd_afib":"Atrial fibrillation",
       "cvd_hfail":"Heart failure","cvd_stroke_i":"Ischemic stroke","cvd_pad":"Peripheral artery disease"}
EMPTY=pd.DataFrame()

def add_book(stage,key,tables,metadata):
    with pd.ExcelWriter(stage/(key+".out.xlsx"),engine="openpyxl") as out:
        pd.DataFrame([metadata]).to_excel(out,sheet_name="figure",index=False)
        for name,frame in tables.items():
            if frame.empty:
                frame=pd.DataFrame([{"status":"No estimates for this scope; see figure and analysis status sheets."}])
            frame.to_excel(out,sheet_name=name,index=False,freeze_panes=(1,0))
            sh=out.sheets[name]; sh.auto_filter.ref=sh.dimensions
            for col in sh[1]:
                sh.column_dimensions[col.column_letter].width=min(42,max(15,len(str(col.value))+3))


def render(base,d,stage,trait,prov):
    layers=set(prov.layer)
    layer="met" if "met" in layers else "prot"
    risk_layer="prot_met" if "prot_met" in layers else ("met" if "met" in layers else "prot")
    specs=[
      ("Fig1","Sources and timing of first records",date_panels,(),"source_intervals source_patterns pairwise_dates baseline_discordance baseline_treatment ref_any date_provenance",
       "Timing bins have unequal durations. Within each REF group the examples prioritize the commonest pattern and the most frequent patterns with dated GP and lipid-prescribing records, then fill remaining rows by frequency. A lipid prescription is treatment context."),
      ("Fig2","Recorded history among first-year cases",history_panels,(layer,),"four_groups four_anchors four_flow four_overlap history_distributions history_contrasts history_increment history_threshold history_status icd_first_tests stratified_record_auc",
       "Panel a uses the separately frozen score. Panel b uses the full development anchors. Family-bootstrap confidence intervals apply to frozen decisions."),
      ("Fig3","Metabolic profile of prior disease",molecular_panels,(),"four_features",
       "All assayed first-year cases. Effects are scaled to the no-prior group SD. Family-clustered intervals and pooled Benjamini–Hochberg FDR come from the native analysis. Displayed features are selected by effect magnitude. Heatmap clustering uses average linkage of Euclidean distances across available prior-source contrasts."),
      ("Fig4","Screening the training cohort",prediction_panels,(risk_layer,),"lasso_roc lasso_performance lasso_differences lasso_coefficients lasso_status lasso_path",
       "Clinical plus protein glmnet on paired assays where available. Both fits use the same REF-eligible test population. Coefficients use each training set’s scaling and validation-selected penalty."),
      ("Fig5","Matched reference families and prediction error",support_panels,(layer,),"density_gradient density_contrast policy_value policy_status",
       "Higher-minus-lower contrast is standardized to common molecular-risk strata. Equal coverage uses the same selection quota within each risk decile. Lower Brier indicates lower average error."),
      ("Figs1","Sensitivity of the recorded-history score",sensitivity_panels,(layer,),"history_status history_threshold history_contrasts history_feature_set history_centres paired_assay_timing early_adjusted_contrast stratified_record_auc history_increment",
       "Source groups may overlap. The paired comparison uses only participants measured on both assays."),
      ("Figs2","Training exclusions across test definitions",risk_sensitivities,(),"lasso_differences lasso_performance lasso_status lasso_path",
       "The metabolic and random arms exclude equal numbers from the first-year training pool. Matching of test families is within each comparison."),
      ("Figs3","Matched-family and pruning controls",policy_sensitivities,(layer,),"density_gradient policy_pruning neighbor_models policy_tuning support_model policy_thresholds policy_value study_status",
       "Case and noncase errors are conditional summaries. The sparse training rule removes five percent of rankable training profiles."),
      ("GraphicalAbstract","Disease history and prediction error at enrollment",graphical,(layer,NAMES.get(trait,trait)),"four_groups density_gradient density_contrast",
       "Left: first-year cases. Right: participants with complete baseline matching coordinates in the ten-year risk set.")
    ]
    for key,title,draw,args,keys,note in specs:
        fig,extra=draw(d,*args)
        try:
            fig.savefig(stage/(key+".png"),dpi=420,facecolor="white")
        finally:
            plt.close(fig)
        book={k:d.get(k,EMPTY) for k in keys.split()}
        if key=="Fig3" and "layer" in book["four_features"]:
            book["four_features"]=pick(book["four_features"],layer="met")
        book.update(extra)
        book["source_runs"]=prov
        add_book(stage,key,book,dict(figure=key,trait=trait,title=title,interpretation=note))


SHEETS=("four_features four_groups four_anchors four_flow four_overlap icd_first_tests stratified_record_auc history_distributions "
        "history_contrasts history_increment history_threshold history_centres history_status history_feature_set early_adjusted_contrast "
        "lasso_status lasso_performance lasso_differences lasso_roc lasso_path lasso_coefficients selection "
        "density_gradient density_contrast twin_geometry policy_thresholds policy_status study_status "
        "policy_value neighbor_models support_model policy_tuning policy_pruning").split()


def summary(base,data):
    trait=base.name;lines=["# "+NAMES.get(trait,trait),"", "## Results from held-out families",""]
    z=pick(data.get("four_groups",EMPTY),layer="met",group="REF_prior")
    ref=pick(data.get("four_groups",EMPTY),layer="met",group="no_prior_any_source")
    if len(z) and len(ref) and pd.notna(z.iloc[0].get("AUC_vs_no_prior")):
        r=z.iloc[0];lines.append(f"First-year ICD cases with prior REF (n={int(r.N_outer_test):,}) had a median metabolic history score of {r.score_median:.3f}. Cases without a prior record (n={int(ref.iloc[0].N_outer_test):,}) had a median of {ref.iloc[0].score_median:.3f}. The AUC was {r.AUC_vs_no_prior:.3f} (95% CI {r.AUC_lower:.3f} to {r.AUC_upper:.3f}).")
    else:lines.append("The first-year metabolic REF contrast could not be estimated.")
    def estimate(description,key,column,**conditions):
        frame=pick(data.get(key,EMPTY),**conditions)
        if not len(frame) or column not in frame or pd.isna(frame.iloc[0][column]):
            lines.extend(["",description+" was unavailable."]);return
        r=frame.iloc[0];ci=(f" (95% CI {r.lower:+.4f} to {r.upper:+.4f})" if pd.notna(r.get("lower")) and pd.notna(r.get("upper")) else " (CI unavailable)")
        lines.extend(["",description+f" was {r[column]:+.4f}"+ci+"."])
    estimate("Change in first-year record-classification AUC after adding the metabolic score to age, sex and lipid treatment","history_increment","difference",layer="met",metric="AUC")
    features = pick(data.get("four_features",EMPTY),layer="met",group="REF_prior")
    if "FDR" in features and features.FDR.notna().any():
        lines.extend(["", f"In all assayed first-year cases, {(features.FDR < .05).sum()} of {features.FDR.notna().sum()} testable metabolic measures differed by recorded REF history at FDR < 0.05."])
    for metric in ("AUC","Brier","Calibration bias"):
        estimate("Paired change in ten-year protein-model "+metric+" after REF and metabolic screening", "lasso_differences","difference",arm="REF + metabolic screen",reference="ICD only",test_set="REF baseline eligible",layer="prot_met",metric=metric)
    for metric in ("AUC","Brier"):
        estimate("Paired change in ten-year "+metric+" after REF and metabolic screening of the training set","lasso_differences","difference",arm="REF + metabolic screen",reference="ICD only",test_set="REF baseline eligible",layer="met",metric=metric)
    estimate("High-minus-low family-count Brier difference after molecular-risk standardization","density_contrast","difference",layer="met")
    estimate("Brier difference for count-based vs risk-only selection at equal 50% coverage","policy_value","difference",layer="met",task="post_assay_error",policy="family_count",comparator="risk_only",budget=.5,metric="Brier")
    estimate("Paired change in Brier after blending molecular risk with local event rates","neighbor_models","difference",layer="met",model="blended_risk",metric="Brier_IPCW")
    lines.extend(["","The history endpoint measures agreement with recorded evidence. Positive ΔAUC and negative ΔBrier indicate improved performance. Family-bootstrap intervals condition on frozen development decisions."])
    return "\n".join(lines)+"\n"


def native_tables(base,layers):
    manifest=base/"aod/qc/dx_manifest.json"
    if not manifest.is_file():raise FileNotFoundError(f"Run yy.sh run for {base.name} first: {manifest}")
    fingerprint=json.loads(manifest.read_text())["endpoint_sha256"]
    records=[]; stacks={};views=[*layers,*(["prot_met"] if set(layers)=={"prot","met"} else [])]
    date_path=base/"aod/main/diagnosis_sources.xlsx"
    if not date_path.is_file():raise FileNotFoundError(f"Rerun yy.sh run for source dates: {base.name}")
    data=pd.read_excel(date_path,sheet_name=None);data["date_provenance"]=data.pop("provenance")
    if data["date_provenance"].iloc[0].snapshot_sha256!=fingerprint:raise ValueError("Date table and AOD snapshot differ")
    audits=base/"aod/main/ref_any.tsv"
    if audits.is_file():data["ref_any"]=pd.read_csv(audits,sep="\t")
    paired={}
    for view in views:
        path=base/"main/c1_timing_twins"/(view+".xlsx")
        if not path.is_file():raise FileNotFoundError(f"Run yy.sh run for {base.name}/{view}")
        with pd.ExcelFile(path) as source:
            p=source.parse("provenance").iloc[0]
            if p.trait!=base.name or p.layer!=view or p.snapshot_sha256!=fingerprint or p.protocol!="paper_history_twins_v3":
                raise ValueError(f"Rerun yy.sh run for {base.name}/{view} to generate matching figure inputs")
            records.append(dict(trait=p.trait,layer=view,seed=p.seed,bootstrap_draws=int(p.get("bootstrap_draws",300)),snapshot_sha256=fingerprint,roster_sha256=p.roster_sha256,protocol=p.protocol,fit_signature=p.fit_signature))
            for name in sorted(set(SHEETS)&set(source.sheet_names)):
                if name=="four_features" and view!="met":continue
                v=source.parse(name)
                if len(v):stacks.setdefault(name,[]).append(v.assign(layer=view))
            if view in ("met","prot"):
                f=base/"tmp/c1_timing_twins"/(view+"_icd_first_LOCAL_ONLY.tsv.gz")
                if f.is_file():
                    from c1_protocol import sha
                if f.is_file() and json.loads(p.private_hashes).get(f.name)==sha(f):
                    paired[view]=pd.read_csv(f,sep="\t",dtype={"eid":str,"group":str})
    if len({r["roster_sha256"] for r in records})!=1:raise ValueError("Assays use different outer family rosters")
    data.update({k:pd.concat(v,ignore_index=True) for k,v in stacks.items()})
    if set(paired)=={"met","prot"}:
        from validation_extensions import paired_assays
        data["paired_assay_timing"]=paired_assays(paired,reps=int(records[0]["bootstrap_draws"]),seed=int(records[0]["seed"]))
    elif set(layers)=={"met","prot"}:
        previous=base.parent/"paper"/base.name/"Figs1.out.xlsx"
        if previous.exists():
            with pd.ExcelFile(previous) as source:
                if "paired_assay_timing" in source.sheet_names:
                    old=source.parse("source_runs").set_index("layer").sort_index()
                    current=pd.DataFrame(records).set_index("layer").sort_index()
                    if old.index.equals(current.index) and old[current.columns].equals(current):
                        data["paired_assay_timing"]=source.parse("paired_assay_timing")
        if "paired_assay_timing" not in data:
            data["paired_assay_timing"]=pd.DataFrame([dict(status="Paired participant projections unavailable for this run")])
    return data,pd.DataFrame(records)


def publish(base,layers,output_root=None):
    base=Path(base).resolve()
    root=Path(output_root).resolve() if output_root else base.parent
    output=root/"paper"/base.name
    if len(layers)==1: output=output/layers[0]
    output.mkdir(parents=True,exist_ok=True)
    with file_lock(root/base.name/"qc/paper.lock"), ExitStack() as stack:
        stack.enter_context(file_lock(base/"qc/c1_timing_twins/study.lock"))
        data,records=native_tables(base,layers)
        with tempfile.TemporaryDirectory(prefix=".paper-",dir=output) as temp:
            stage=Path(temp)
            render(base,data,stage,base.name,pd.DataFrame(records))
            (stage/"paper_results.md").write_text(summary(base,data),encoding="utf-8")
            # Restore the previous coherent figure set if publication fails partway.
            files=list(stage.iterdir()); backup=stage/"old";backup.mkdir();replaced=[]
            try:
                for path in files:
                    dest=output/path.name
                    if dest.exists():os.link(dest,backup/path.name)
                    os.replace(path,dest);replaced.append(dest)
            except BaseException:
                for dest in reversed(replaced):
                    old=backup/dest.name
                    if old.exists():os.replace(old,dest)
                    else:dest.unlink()
                raise
    print(f"{output}: Fig1–Fig5, Figs1–Figs3 and GraphicalAbstract with individually paired .out.xlsx workbooks",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--trait-dir",type=Path,required=True)
    p.add_argument("--biom",default="prot,met")
    p.add_argument("--output-root",type=Path)
    a=p.parse_args();publish(a.trait_dir,a.biom.split(","),a.output_root)
