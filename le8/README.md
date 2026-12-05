# LE8

This workflow produces incident biomarker associations and clinical, glmnet and LightGBM benchmarks for C1, followed by C2 causal analyses, C3 colocalization, C4 molecular connections and C5 cell annotation. Keep this directory beside the existing shared scripts and data infrastructure. The associated YY timing study has its own launcher and output root.

## Run

```bash
./le8.sh run --wait TRUE
./le8.paper.sh run --wait TRUE
```

Defaults are `cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi` and both `prot,met`. To run only CAD, add `--Y cvd_cad` to both commands. To inspect the planned LSF jobs, add `--plan-only`. To run C1 alone use `./le8.sh c1_correlate`. The shared R and Python environments and C2–C5 reference resources are the same as in the parent project.

## The endpoint

One job per trait reads `fod_icd10_<trait>`, `cnt_icd10_<trait>`, `fod_ref_<trait>` and `cnt_ref_<trait>` from `Rdata/all.rds`. The administrative end, death and loss to follow-up determine each person's observation window.

If an older `all.rds` lacks a REF date/count pair, the endpoint exporter reconstructs it in memory from `Rdata/fod.date0.rds` using `common/fod.lst` and `common/fod.each.lst`. All mapped raw fields must be present; missing participant records remain unknown. This does not rewrite `all.rds`, substitute CAD for MI, or treat missing REF inputs as negative.

| ICD-10 in the window | Official REF | Incident endpoint |
| --- | --- | --- |
| Dated on or before baseline | Any | Prevalent, excluded from incident analysis |
| Dated after baseline through censoring | Any, including prior REF | Incident on the ICD-10 date |
| Negative | Positive in the window, or recorded without a usable date | Missing |
| Negative | Negative | Control until censoring |
| Unresolved ICD, invalid follow-up, or unresolved REF in a potential control | As applicable | Missing |

After-censor diagnoses fall outside the observed window. For a participant with no date, a zero source count documents a negative. Missing source counts with no date are kept as uncertain. C1 association and prediction, and participant-level components of C2–C5, receive the same trait-specific endpoint. External disease GWAS and molecular QTL inputs retain their published definitions.

## Results

The definition has its own `<trait>/<layer>/main/icd_ref_masked/` output and corresponding QC directory. Existing unmasked ICD estimates can be kept alongside these results. A per-trait endpoint manifest records sample counts, the follow-up end, and the endpoint hash. The C1 risk benchmarks run on a shared family-disjoint split, with preprocessing learned on development data, a common censoring model, and paired family-bootstrap contrasts on held-out participants. glmnet uses binomial logistic LASSO for fixed-horizon incidence, and LightGBM uses the same outcome, covariate and validation protocol.

`paper/<trait>/mechanism_summary.xlsx` contains the endpoint counts, risk metrics, paired differences and native C1–C5 result locations for the requested layers. Marker-level incident PWAS/MWAS estimates remain in the C1 association workbook and in the RDS consumed by the mechanism modules.
