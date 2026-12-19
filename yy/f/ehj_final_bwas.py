"""Aggregate sources for the final CAD paper, including the paired LDL contrasts."""
import numpy as np
import pandas as pd

OUTCOMES = {
    "cvd_cad": "Coronary artery disease", "mi": "Myocardial infarction",
    "cvd_pad": "Peripheral artery disease", "cvd_afib": "Atrial fibrillation",
    "cvd_hfail": "Heart failure", "stroke_i": "Ischemic stroke",
}
ARMS = {"A": "Hospital records only", "B": "Add baseline self-report",
        "C": "Add primary care and procedures"}
MODELS = {
    "basic_on_sensitivity_sample": "Basic model",
    "lipid_medication_only": "Add lipid medication",
    "treatment_and_behaviour": "Add medication, BMI and behaviors",
    "no_baseline_lipid_medication": "No lipid medication at baseline",
    "baseline_lipid_medication": "Lipid medication at baseline",
}
TABLE_INDEX = {
    "Table 1": "baseline_characteristics", "Table 2": "history_auc; Combined panels; Remote history AUC",
    "Table S1": "All cases; Target comparisons; windows", "Table S2": "four_groups; history_contrasts; history_threshold; review_curve; threshold_cells; review_strata; review_random_pmf; history_increment",
    "Table S3": "Remote history AUC; Source checks", "Table S4": "markers",
    "Table S5": "lasso_status; lasso_coefficients; lasso_performance; lasso_differences",
    "Table S6": "density_gradient; decomposition; density_contrast",
    "Table S7": "loss_forecast_test; neighbor_models; policy_pruning; policy_value; bbc_policy_value",
    "Table S8": "six_panels; reference_fields",
    "Table S9": "window_auc", "Table S10": "bwas_priority; bwas_panels; bwas_counts",
    "Table S11": "bwas_LDL_estimates; bwas_sensitivity; bwas_increment; bwas_random_after_srd",
    "Table S12": "bwas_counts; bwas_priority; bwas_panels",
}


def baseline_characteristics(scores, phenotype):
    subset = scores.anchor_or_query.eq("first_year") & (scores.REF_prior | scores.no_prior_any_source)
    first = scores.loc[subset, ["eid", "REF_prior", "similarity_score"]].dropna(subset=["similarity_score"])
    fields = ["age", "sex", "bmi", "sbp", "dbp", "bb_TC", "bb_HDL", "bb_HBA1C", "baseline_lipid_i0", "icd_days"]
    data = first.merge(phenotype[["eid", *fields]], on="eid", validate="1:1", how="left", indicator=True)
    if not data._merge.eq("both").all():
        raise ValueError("Missing baseline records for held-out first-year NMR cases")
    records = []
    for prior, group in data.groupby("REF_prior", sort=False):
        for field in ["similarity_score", *fields]:
            x = group[field].dropna()
            row = dict(prior=prior, field=field, group_N=len(group), available=len(x))
            if field in {"sex", "baseline_lipid_i0"}:
                if not x.isin([0, 1]).all():
                    raise ValueError(f"Unexpected binary coding for {field}")
                row.update(positive=int(x.sum()), percent=100*x.mean())
            else:
                row.update(zip(["q25", "median", "q75"], x.quantile([.25, .5, .75])))
            records.append(row)
    return pd.DataFrame(records)


def bwas_tables(root, cad_book=None, expected_runs=None):
    cad_book = cad_book or root/"cvd_cad/bwas/CAD_BWAS.xlsx"
    with pd.ExcelFile(root/"paper/bwas/YY_BWAS.xlsx") as combined, pd.ExcelFile(cad_book) as cad:
        runs = combined.parse("methods")
        runs = runs[runs["item"].isin(["Run", "Endpoint SHA-256"])].pivot(index="trait", columns="item", values="detail")
        if set(runs.index) != set(OUTCOMES) or runs.isna().any().any():
            raise ValueError("Final CAD publication requires completed BWAS results for all six outcomes")
        for trait,run in (expected_runs or {}).items():
            if runs.at[trait,"Run"]!=run:
                raise ValueError(f"BWAS for {trait} belongs to a different analysis run: expected {run}")
        meta = cad.parse("methods").set_index("item").detail
        if meta["Trait"] != "cvd_cad" or not (runs.loc["cvd_cad"] == meta[runs.columns]).all():
            raise ValueError("The CAD BWAS and six-outcome workbook refer to different runs")
        outputs = {"bwas_runs": runs.reset_index()}
        for sheet, name in [
            ("source_counts", "counts"), ("panel_summary", "panels"), ("priority_markers", "priority"),
            ("priority_sensitivity", "sensitivity"), ("increment_after_srd", "increment"),
            ("random_after_srd", "random_after_srd"), ("unstable_markers", "unstable"),
        ]:
            outputs["bwas_" + name] = combined.parse(sheet)
        panel = outputs["bwas_panels"]
        if set(zip(panel.trait, panel.layer)) != {(t, k) for t in OUTCOMES for k in ["met","prot","bbc"]} or len(panel)!=18:
            raise ValueError("Incomplete or duplicated outcome-by-assay BWAS panel")
        for name, sheet in [("priority","priority_markers"), ("sensitivity","priority_sensitivity")]:
            local = cad.parse(sheet)
            joint = outputs["bwas_"+name].query("trait == 'cvd_cad'").drop(columns="trait")
            keys = ["layer","marker","model","contrast"]
            pd.testing.assert_frame_equal(local.sort_values(keys).reset_index(drop=True),
                                          joint[local.columns].sort_values(keys).reset_index(drop=True),
                                          check_dtype=False, rtol=1e-10, atol=1e-12)
        estimates = cad.parse("estimates")
        outputs["bwas_LDL_estimates"] = estimates.query("layer == 'bbc' and marker == 'bb_LDL'").reset_index(drop=True)
    return outputs


def figure5_data(priority, sensitivity):
    subset = priority.query("layer == 'bbc' and marker == 'bb_LDL' and model == 'basic' and contrast == 'C-A'").set_index("trait", verify_integrity=True)
    if set(subset.index)!=set(OUTCOMES):
        raise ValueError("Expected one routine LDL estimate for each of six outcomes")
    cad = subset.loc["cvd_cad"]
    models = sensitivity.query("trait == 'cvd_cad' and layer == 'bbc' and marker == 'bb_LDL' and contrast == 'C-A'").set_index("model", verify_integrity=True)
    rows=[]
    for arm,label in ARMS.items():
        rows.append(("a",label,cad["HR_"+arm],cad["HR_low_"+arm],cad["HR_high_"+arm],np.nan,np.nan))
    for model,label in MODELS.items():
        r=models.loc[model]
        rows.append(("b",label,r.delta_logHR,r.delta_low,r.delta_high,np.nan,np.nan))
    for trait,label in OUTCOMES.items():
        r=subset.loc[trait]
        if r.valid_draws != r.requested_draws or r.valid_draws < 1:
            raise ValueError(f"Incomplete matched random-exclusion refits for {trait}")
        rows.append(("c",label,r.delta_logHR,r.delta_low,r.delta_high,r.random_p025,r.random_p975))
    data=pd.DataFrame(rows, columns=["panel","label","estimate","lower95","upper95","random_p025","random_p975"])
    if not np.isfinite(data[["estimate","lower95","upper95"]]).all().all() or not ((data.lower95 <= data.estimate) & (data.estimate <= data.upper95)).all():
        raise ValueError("Invalid LDL estimate or interval")
    controls=data.loc[data.panel.eq("c"), ["random_p025","random_p975"]]
    if not np.isfinite(controls).all().all() or (controls.random_p025>controls.random_p975).any():
        raise ValueError("Invalid random-control interval")
    return data
