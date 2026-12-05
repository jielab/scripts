# YY

YY studies when disease was first recorded relative to the baseline blood draw. Yin denotes a post-baseline diagnosis and Yang denotes a pre-baseline diagnosis. The history score uses strictly pre-baseline ICD records as positive training anchors, and ICD days 366–3652 as comparison anchors. The first-year test group uses days 1–365. Same-day records count as baseline disease in the incidence risk set.

## Run

Install this directory beside the project's existing `0f/` and `ygb/`. YY uses the existing LE8 Python and R environments, the YGB phenotype and assay RDS files, linked date sources and the shared family map. It can run with the `le8/` source directory absent. The defaults are `cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi`, `prot,met`, seed 2026, and 1,000 family-bootstrap draws. Both layers together also produce the paired protein–metabolite comparison.

```bash
./yy.sh run --wait TRUE
./yy.paper.sh run --wait TRUE
```

The first command submits one allocation per trait. Each allocation finishes the date audit before analyzing the snapshot it produced. Raw reruns use the source data and assay versions present at execution. For exact replication, use the original data and family map. If available, pass the existing protocol-bound family roster with `--outer-roster /path/to/c1_outer_roster_seed2026.tsv`. The adjacent `.protocol.json` belongs with the roster. `--as-of YYYY-MM-DD` freezes the raw date audit. The administrative end of follow-up comes from `0f/pheno.R`.

The default output root is `analysis/yy`. Source-specific results are in `<trait>/aod/`, date reports in `date-check/`, and study workbooks in `<trait>/main/c1_timing_twins/`.

## Manuscript figures

From scripts/yy, regenerate the CAD report from a completed joint metabolic and protein analysis.

```bash
./yy.paper.sh run --Y cvd_cad --wait TRUE
```

Run `./yy.paper.sh` or `./yy.paper.sh -h` to display help. Run `./yy.paper.sh each` to render all six traits in `analysis/yy/paper/<trait>/`. The `ehj` module generates one six-outcome article in `paper/ehj/`. Explicit single-assay reports retain their original plotting code and write to their assay-specific directory.

Each combined report contains Fig1–5, Figs1–12, and GraphicalAbstract. Each figure has a 600-dpi PNG, vector PDF and a same-named `.out.xlsx`. The opening sheet contains the figure legend. The remaining sheets contain plotting inputs, source counts and fitted-run provenance. `source/` contains aggregate tables only. The report also writes figure legends and a short numerical results file.

| Figure | Analysis |
| --- | --- |
| Fig1 | Six dated evidence sources in recurrent observed histories, a count-weighted Sankey and prevalence of prior REF by time to hospital ICD |
| Fig2 | Full-anchor history scores, yield across fixed frozen-score bands, treatment-stratified concordance and paired incremental performance |
| Fig3 | FDR volcano, hierarchical clustering of source-specific contrasts, annotated metabolic pathways and triglyceride composition across particle sizes |
| Fig4 | ICD-only and screened clinical plus protein fits on common ICD-eligible and REF-eligible test cohorts, with paired discrimination, loss and calibration |
| Fig5 | Fixed absolute matched twin counts, coverage of future events, ten-year error and decomposition of the high–low difference |
| Figs1–4 | History sources, timing, centers, clinical analytes, and screening sensitivity |
| Figs5–9 | Pruning and equal coverage, heatmap of baseline risk and twin count, six endpoints, calibration and timing by treatment |
| Figs10–12 | Paired dates and workload, individual error forecasting, and frozen non-lipid scores |

The combined report reads the native `met.xlsx`, `prot.xlsx` and `prot_met.xlsx` workbooks under `main/c1_timing_twins/`, `aod/main/diagnosis_sources.xlsx`, the AOD manifest and saved `aod/tmp/phenotypes_LOCAL_ONLY.tsv.gz`. It also reads four saved metabolic projections under `tmp/c1_timing_twins/`, named `met_{four_group_scores,screen,policy,risk}_LOCAL_ONLY.tsv.gz`. These are the original, locally retained inputs. The report checks recorded fit provenance, matching cohort totals and frozen-threshold counts. The same family partitions, calipers, protein fits and thresholds are reused. Cross-outcome panels use available workbooks from the same analysis root.

Rendering requires base R with Cairo, Python with pandas, NumPy, SciPy and openpyxl, and the existing YY environment. Once the combined report has run, you can recreate both artwork and spreadsheets from aggregate tables alone, after adjusting the R script if desired.

```bash
python f/ehj_workbooks.py /path/to/analysis/yy/paper/cvd_cad/source /path/to/redraw
```

A matched twin is an observed reference participant satisfying the baseline clinical, behavioral and assay-coordinate matching rules. Each reference family contributes at most one person. The ten-year Brier score measures disease-risk prediction error. Figs11 separately evaluates a baseline forecast of that individual squared error. Full-anchor and frozen scores, date audit versus first-year classification, and the two common Fig4 test cohorts have separate denominators. A metabolic screen indicates agreement with prior history. Individual onset was not adjudicated.

## CAD-led European Heart Journal article

```bash
./yy.paper.sh each --wait TRUE
./yy.paper.sh ehj --wait TRUE
```

For a single local or LSF plan use `./yy.paper.sh each,ehj`. On LSF this submits six independent trait jobs followed by `yy.ehj` with a `done(job_id)` dependency on each of the six jobs. Add `--wait TRUE` to keep the submitting shell open until completion. To summarize one endpoint use `./yy.paper.sh each --Y mi`. For the joint article omit `--Y` and retain both assays. EHJ reads the original six studies directly and regenerates the CAD artwork in staging, so it can also run alone. Existing YY fits, splits, dates and thresholds are reused. No separate LE8 installation is needed beyond the existing YY runtime.

`analysis/yy/paper/ehj/` contains Manuscript.docx, Abstract.docx, Graphical_abstract_text.docx, six main figures, 16 supplementary figures, the graphical abstract and individual source workbooks. `Six_outcomes.xlsx` and `six_outcomes/` contain aggregated results for all six endpoints. `source/` contains the underlying CAD figure tables. No participant identifiers are exported. The two editable Word templates are populated using Python's standard library. Author details, funding and disclosures are to be confirmed by the authors.

The additional analyses link first-year episode dates, compare MI molecular profiles by broader coronary history, and evaluate a single CAD count rule in the same people across all six outcomes. Shared family draws provide simultaneous uncertainty for six risk-standardized Brier contrasts. The ranking analysis adapts LE8's tied-score IPCW AUC and average precision to paired cross-outcome predictions. In this analysis an off-diagonal model score is used only to rank participants. See the legends and per-figure workbooks for populations, sparse-stratum rules and uncertainty methods. To redraw the new combined panels from aggregate data run `Rscript f/ehj_cross_figures.R /path/to/paper/ehj/six_outcomes /path/to/existing/draw-directory`.
