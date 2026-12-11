# Educational attainment and sweetness preference
Drop this archive into the existing **scripts/** checkout (beside 0f/, ygb/, flt/).
The code ZIP includes the complete pinned flt/ directory. Install the full flt/ directory from this release so the analysis and paper entry points use the same version. See docs/RUN_FLT_CN.md for brain resources and the complete workflow.

Use the two top-level commands in [RUN_FLT_CN.md](../docs/RUN_FLT_CN.md) for all new runs. The integrated pipeline exports measured participant data once into a private run-specific cache, fits every selected Y and removes that transient export after all collections succeed. The programs below retain the historical stand-alone education analyses for explicit replay.

## Individual commands
- `./sweet/flt.sweet.sh bounds` reproduces the public component contrasts using the bundled complete 187-trait exports, without participant data.
- `./sweet/flt.sweet.sh profile` runs the cohort, WebQ, MRI, protein and metabolite modules without requiring Cog/NonCog summary statistics. It uses R/data.table and Python/numpy/pandas/scipy.
- `./sweet/flt.sweet.sh genetics` runs four-trait joint LDSC without participant files. Set SWEET_COHORT to a completed FLT cache to reuse matching LDSC inputs if desired. The default fallback reads the project common GWAS files.
- `./sweet/flt.sweet.sh run` runs both. No arguments display help.
- To re-run the deterministic model test: `python3 sweet/test_models.py`. The fixture includes ties, negative response codes, a constant missing feature, signed outcomes and missing values. Joint estimates and HC1 errors are compared with a separate direct matrix calculation.

## Input mapping
The launcher sources ../0f/0os.sh for local/LSF paths. FLT_PROJECT defaults to $ANALYSIS_ROOT/flt. The preferred cache is the completed available panel, resolved through main/results/available/completed.json and tmp/available/run-*/cohort/fpq-cross-section.rds. The archived five-outcome job plan also supplies the intended location (tmp/available/run-001/cohort in the inspected run). If the cache was moved or multiple other completed panels exist, set SWEET_COHORT to the exact cross-sectional RDS from the intended run. FLT_YGB defaults to $DIR_YGB. FLT_MRI_DICTIONARY defaults to $DIR_FILES/diet/MRI_analysis_dictionary.csv. Auxiliary overrides include FLT_GWAS, FLT_LDSC_REF, FLT_RSCRIPT, FLT_PYTHON, SWEET_OUT and SWEET_CORES.

The YGB source files are Rdata/prot.raw.rds, met.raw.rds, img.raw.rds and img.visits.rds from ygb/phe.sh, and rap/diet.tab.gz. The launcher reads measured assays rather than the KNN-imputed analysis tables. One eid per input is required. If raw assay caches were not generated with an earlier YGB release, generate them with the current ygb/phe.sh workflow. The FLT participant cache must have fields p20643, p20644, p20734, p20735 and the FLT-derived qualification factor low/middle/high. MRI uses img_p<field>, img_p26521 (intracranial volume) and p54_i2 from img.visits. The WebQ core inputs are p26127_i0..4 (grams/day) and p26002_i0..4 (energy). If the additional p100370/p100490 fields were not exported, their tests appear as non-estimable; missing sugar reports are never recoded to no added sugar.

Joint LDSC uses R GenomicSEM and data.table, EU HapMap3 LD files, and the two food contrasts plus Cog and NonCog. Use the same ancestry/build, released effect orientation and N specification as the original analyses. Default root is $DIR_GWAS. The standard layout is flt/common/G738/gwas/G738.gz, flt/common/G855/gwas/G855.gz, edu/common/Cog/gwas/Cog.gz and edu/common/NonCog/gwas/NonCog.gz. Input columns are SNP,EA,NEA,BETA,SE,P,N. Existing FLT munged foods from the same run can be reused. For missing Cog/NonCog per-SNP N, the public component pipeline uses release-level N=257700/510795. Overrides SWEET_SUMSTATS_G738, SWEET_SUMSTATS_G855, SWEET_SUMSTATS_COG and SWEET_SUMSTATS_NONCOG take complete munged .sumstats.gz files (SNP,N,Z,A1,A2). Supply European HM3 data on the same reference alleles/order convention used by GenomicSEM. The program fits the raw historical sweetened-minus-unsweetened GWAS and orients output signs only once.

To include a direct behavioural test, supply an authorized genome-wide munged delay-discounting file as SWEET_DISCOUNT and set SWEET_DISCOUNT_DIRECTION to higher_impulsive or higher_patient according to its codebook. The 134,935-participant study (Thorpe et al., DOI 10.1038/s41380-025-03356-8) describes the full 23andMe data application. Top hits alone are insufficient. Education is included alongside the two drinks, Cog, NonCog and discounting, using cached brain-edu or brain/common/edu/gwas/edu.gz; SWEET_SUMSTATS_EA can override it. The three delay tests are Holm-corrected together. Without this external file, the four-trait model still runs and G2 must remain unreported or be removed.

## Outputs and manuscript fields
- C1: tables/groups.csv and between_drinks.csv. Group proportions include ties.
- D1: tables/webq.csv. Use the term degree_unsweet_vs_nondegree_sweet for observed groups. Also report preference slopes. Effects are in outcome SD; multiply by sd_feature to convert to g/day or fraction of high-dose occasions.
- I1/P1/M1: tables/img.csv, prot.csv, met.csv, fill_counts.csv and compare_degree_unsweet_vs_nondegree_sweet.csv. Report exact field names, labels, both estimates and CIs. group effect compares degree/unsweetened with no-degree/sweetened; neither alone isolates interaction.
- X1: term interaction and tables/compare_interaction.csv. Report estimable N per feature; do not drop null modalities. Each q family pools planned features and drinks within layer and contrast; same-person coffee and tea concordance is descriptive.
- G1/G2: genetics/joint_rg.csv, trait_manifest.csv, ldsc_sampling.rds, session.txt. Report each drink’s difference and Holm correction. The optional patience row for education has drink=education.
- Standardized differences and interaction estimates are never combined across GWAS and cohort units.

## Public result and code snapshots
jielab/scripts commit fa93e607120918cb579fb2aaa20d785118987725 (flt, ygb/phe.sh and its measured assay functions, yy, le8, flux). jielab/analysis commit 60c5dcda5904068ca0c8e97a9a8c9b23d810cf92, flt/paper/main/Supplementary_Tables.xlsx. wenyanxian/flt_ses commit 19df5974688e46dfe7c49c59ca40ffd1648f9b9f, analysis/02ldsc_hdl/flt_{cog,noncog}/ldsc_hdl_results.csv (bundled verbatim). Original liking GWAS PMID 35585065. The study compares a selected pair of contrasts within a larger prior screen.

To refresh Figure 1 and the manuscript's existing source tables from a new education results workbook:

    python3 sweet/extract_workbook.py /path/to/Supplementary_Tables.xlsx extracted
    python3 sweet/bounds.py sweet/data/cog.csv sweet/data/noncog.csv component_bounds.csv
    python3 sweet/make_figure.py extracted component_bounds.csv public_outputs

Those optional commands require Python lxml and matplotlib in addition to the model dependencies. The workbook extractor targets the inline-string workbook emitted by the pinned FLT reporting version, using the S01–S15 sheet order. The make_figure utility expects the rs1620977 and beverage follow-up tables to have been generated. A null or missing new result should be reviewed before carrying existing text forward.

E1 (tables/reform.csv) addresses a competing environmental explanation. The profiling run reads the four baseline RAP fields 34, 52, 1647 and 845 from rap/vip.tab.gz, supplementing from rap/raw/pheno.tab.gz when needed. SWEET_SCHOOL_TSV may point to a RAP TSV or TSV.gz with eid and those original field names to avoid scanning a large export. Primary reduced-form estimates (in rating points, or probability points for staying to age 16) use an England-born cohort, the September 1957 cutoff and a 36-month window. The two drink tests are Holm-adjusted. Age-at-leaving is assumed at least 16 for degree holders lacking a reported age, and missing otherwise. Report the first stage and placebo cohorts. If core fields are absent, reform.csv records that status. An inconclusive policy result cannot rule out learning about sugar or the influence of attending university.
