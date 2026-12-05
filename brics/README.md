# BRICS

**Block Risk and Individual Count Scoring** estimates one risk score per LD block for each participant. It fits a regional predictor and records how many training participants have similar profiles. After cohort preparation, the single-GWAS analysis and available multi-panel scoring can run concurrently. When four discovery panels are available, BRICS also fits the PRS-CSx, DiscoDivas and four-channel block-stack comparison.

## Run on the lab HPC

Install this directory as `scripts/brics/` beside the shared `scripts/0f/`. The input paths and LSF defaults come from `../0f/0os.sh`. The package includes the scoring code, the LD builder, PCA projection, vendored PRS-CS and PRS-CSx samplers and the optional PRSformer entry. Their original licenses are included. Use a working scientific environment with `BRICS_PYTHON` set to its Python executable, or run `./install.sh run` to set up the dependencies in `env.yml`.

```bash
cd /work/sph-huangj/scripts/brics
./2.csx.sh run --traits height,ldl,t2dm --method auto --wait TRUE &&
./brics.sh run --grch 38 --traits height,ldl,t2dm --wait TRUE &&
./brics.paper.sh run --traits height,ldl,t2dm --wait TRUE
```

Each entry discovers its own inputs when `--traits` is omitted. The weights entry discovers raw GWASs, the analysis entry discovers published weight catalogs, and the paper entry discovers saved block analyses. On the HPC, use `--wait TRUE` between the three commands as shown. Each weights chromosome is an LSF job. Publication waits for all chromosomes. Use `--plan-only` to inspect the dependencies. Run any entry with `-h` for its modules, options, paths and examples.

The standard GRCh38 block map is `${DIR_LD}/38/consensus/uni.bed`. The standard target PCs are the existing UKB projection into 1KG. The numbered LD, PCA and exploratory PRSformer entries remain available. `brics.sh prepare` builds the cohort and single-GWAS block matrix. The default `brics.sh run` includes these steps.

## Discovery and target inputs

| Raw discovery GWASs for one trait | Default weights from `2.csx.sh run --method auto` | Target analysis |
|---|---|---|
| Unsuffixed `ad.gz` or one labelled `ad.EAS.gz` | Independent PRS-CS-auto | Fig1, Fig2, twins and ABM |
| Two or three labelled GWASs | Joint PRS-CSx and independent PRS-CS per panel | Primary single-GWAS analysis; Fig3 records missing joint channels |
| `ldl.EUR.gz`, `ldl.AFR.gz`, `ldl.EAS.gz`, `ldl.SAS.gz` | Joint, META and independent posteriors | Primary single-GWAS analysis plus four-panel Fig3 |
| Unsuffixed GWAS alongside two or more labelled GWASs | Additional independent PRS-CS-auto from the unsuffixed GWAS (`cs.single`) | Fig2 uses this independent discovery; Fig3 follows four-panel eligibility |

`--dir-gwas DIR` on `2.csx.sh` overrides `${DIR_GWAS}/4brics/common`. Supported names use the extensions `.gz`, `.tsv.gz`, `.txt.gz`, `.tsv`, `.txt`, including the existing nested `name/gwas/name.gz` convention. Multiple equivalent files for one panel are ambiguous. Each GWAS must provide SNP identifier, effect/other alleles, BETA or OR, and SE or P. Set the discovery LD population per unsuffixed trait in `single_gwas.population_by_trait` (default EUR). For a quantitative discovery use N. For a binary discovery provide effective N, case/control counts, a documented effective-N column or an explicit `inference.n_gwas` override. Declare binary traits with only N in `outcome_types` to enforce effective-N handling. When a separate unsuffixed discovery has its own N override, use `inference.n_gwas.<trait>.SINGLE`. Upstream inference uses discovery statistics, the LD reference and the target SNP map (PVAR); it does not read target dosages or outcomes.

`--method cs` selects one panel. An unsuffixed discovery has priority; otherwise the primary panel is the trait-specific choice, EUR if available by default, then the first available in EUR, AFR, EAS, SAS order. `--method csx` requires at least two labelled panels. An unsuffixed file is never counted as an additional ancestry. The automatic choice is evaluated separately for every trait.

Fixed shrinkage candidates for PRS-CSx are configured in `inference.phi_values`. Elastic-net mixing parameters are configured in `block_models.alpha_values`. To change the initial LD partition distances, pass `--d-values-kb` to `0.ld_uni.sh`. The standard workflow uses the values in the supplied configuration and the existing consensus BED.

## Posterior handoff

Both inference methods publish `${DIR_GWAS}/4brics/csx_weights/<trait>/weights/manifest.tsv` and `<score_name>.chr<N>.tsv` there. The manifest records the score name, family, phi, panel, reference and target builds and file pattern. Chromosome files include alleles, SNP effect, dosage offset and GRCh38 target information. New outputs use portable filenames. The current catalog is switched only after all chromosomes have succeeded. Preparation, raw MCMC files and provenance live under `<trait>/runs/`. Repeating a matching run reuses verified exports. `--replace TRUE` publishes a fresh generation and retains the previous files.

Pass `--dir-weights DIR` to both `2.csx.sh` and `brics.sh` to use another weights root, or set `inputs.weights_dir` in the shared config. The reader accepts `cs` and `cs_single` families with `cs.*` score names, and `csx` and `csx_meta` families with `csx.*` score names. Each chromosome file must match the published score name. All selected trait catalogs are checked before analysis jobs are submitted. The fresh inference command computes a new generation for an older catalog whose raw inputs and inference settings it cannot verify. A downstream run does not launch discovery MCMC. `--analysis-root DIR` on the analysis and paper entries changes the BRICS output root independently.

* Target inputs include chrN PGEN/PVAR/PSAM, the outcome, age and sex, and family IDs or the relationship file. The multi-ancestry model additionally uses reference-projected PCs and ancestry for DiscoDivas. Single-GWAS fitting can run with age, sex and family IDs when projected inputs are absent. The paper records available ancestry groups.
* Point `cohort.phenotype_columns` to the desired phenotype field. A new trait defaults to its own column name. The original height, LDL and baseline T2DM definitions are retained. Specify binary or continuous in `outcome_types` when needed. Automatic detection examines observed TRAIN labels and recognizes two-class 0/1 outcomes. For AD, choose and document the case definition, follow-up and discovery/target overlap before interpreting results.

## Models and outputs

All primary scientific fits and per-person records live under `analysis/brics/main/<trait>/`. The catalog and index are `analysis/brics/main/methods.tsv` and `analysis/brics/main/index.html`. Figures and plotting workbooks are published under `analysis/brics/paper/<trait>/`. LSF plans and logs are stored separately. Individual-level files remain within the controlled analysis directory.

| Figure | Scientific comparison | Principal source |
|---|---|---|
| Fig1 | Physical chromosome map, score variance per block, cumulative concentration | `single.blocks/atlas.tsv` |
| Fig2 | Genome-wide PRS-CS including SNPs outside the BED, covered sum, elastic net, ridge and their single-reference stack on the same TEST roster | `single.stack/` |
| Fig3 | Four-channel stack versus PRS-CSx and DiscoDivas, paired by participant and bootstrapped by family | `block.stack/`, `block.glmnet.constant/` |
| Fig4 | Zero-donor fraction by ancestry, retained and rejected profiles, pooled and within-ancestry high-count subsets | `twins/support.tsv.gz`, `twins/coverage.tsv` |
| Fig5 | Direct donor-based predictions and the CAL blend, supported-TRAIN refit, ancestry- and role-matched random removal | `abm/predictions.tsv.gz`, `abm/match.json` |
| Figs1–Figs3 | Calibration, signed regional coefficients and incremental error forecasting | Each PNG has a same-stem `.out.xlsx` workbook |

Fig3 is generated for every trait. With four discovery panels it displays the measured performance irrespective of direction or magnitude. With an incomplete panel it records inapplicability in the figure and workbook. A missing required fit in a four-panel analysis causes the paper command to identify the incomplete stage. Optional sensitivity results are included when available. A paper run expects the default primary fits to have completed.

The main quantitative metric is predictive R², computed as one minus the ratio of the TEST sum of squared errors to the TEST total sum of squares. The binary report includes AUROC, average precision, Brier score and calibration. The workbooks retain ancestry-specific estimates, evaluable counts, outcome prevalence and paired uncertainty where estimable. The CI uses 200 family resamples by default and can be increased in `evaluation.bootstrap`.

## Reading a single-reference model

`single.blocks/scores.npy` is persons × BED intervals. `ids.tsv` and `features.tsv` define the axes. Empty blocks are retained. Gap SNPs are audited. The covered-sum additivity check and exported allelic weights are saved alongside the matrix. Fig1 normalizes each TRAIN block-score variance by the sum of the block variances. Phenotype variance explained and between-block covariances are separate quantities.

Both sides of the covered-sum versus regional comparison use the same participants, posterior, SNP coverage, outcome and age/sex design. TRAIN fits the weights, family-held-out TRAIN predictions provide offsets, TUNE selects regularization and CAL fits a convex ensemble of the covered-sum, ridge and elastic-net predictions. The genome-wide comparator additionally includes mapped SNPs outside the BED. `single.stack/stack_weights.tsv`, `block_coefficients.tsv` and `ridge/block_coefficients.tsv` expose both levels of reweighting. For four-panel traits the default also fits the single auto-META regional model and its matched global control. The Fig1 workbook gives both block atlases and their concentration estimates. The Fig3 workbook gives the auto-META performance and paired contrasts. The four-channel arm retains the DiscoDivas individual gates, constant-gate ablation and calibration weights.

## Reading a twin profile

The radius comes from the distribution of kth-neighbor distances in a TRAIN pilot. Scales, radius, pruning cutoff and donor eligibility are frozen. The query’s entire family is excluded. `twins/support.tsv.gz` gives raw and retained donor counts, distinct families, nearest retained donor, its distance and the most extreme block for each participant. A zero count describes support relative to this donor population, radius and representation. Fig4 gives the ancestry denominators needed to interpret it.

The primary regional model trains on all eligible TRAIN families. A separate refit prunes low-support TRAIN and TUNE participants and is tested against an equal-size random-removal arm. The direct matched predictor adds the mean retained donors’ family-out-of-fold global residual to the query’s global prediction. A CAL-fitted convex combination with the regional predictor is also evaluated. With zero donors the direct predictor uses the global estimate and the combined predictor uses the regional estimate. An estimated zero combination weight is reported.

`abm/predictability.tsv.gz` contains individual count-based selection flags and expected squared prediction error from a risk-only and a risk-plus-count forecast. These use disjoint calibration-family sets for fitting and choosing thresholds and are issued before opening TEST outcomes. The anchor is the TUNE-selected regional model. The report evaluates the frozen choices, including case/control retention and prevalence-standardized Brier loss for binary traits.

## Reuse

```bash
./brics.sh predict --model /path/to/single.stack/stack.joblib \
  --blocks /path/to/new_blocks --covariates new_age_sex.tsv --out predicted.tsv.gz
./brics.sh match --reference /path/to/twins --blocks /path/to/new_blocks \
  --families new_id_group_ancestry.tsv --out matched.tsv.gz
```

New profiles use the exact discovery weights, BED order, allele coding and frozen dosage-imputation frequencies used for training. The weight specification and catalog are checked when projecting. Keep the private donor reference with the training institution. Additional multi-ancestry sensitivity methods include `universal.fixed`, `block.lightgbm`, `blocknet.disco.global` and the `direct.*` ablations. These can be requested with `--method`. In particular, `universal.auto` uses the joint PRS-CSx META posterior. The primary single-GWAS model uses independent PRS-CS discovery weights.

The shared posterior default is `${DIR_GWAS}/4brics/csx_weights`; relative `--dir-weights` paths are resolved from `${DIR_WORK}`, so `--dir-weights data/gwas/4brics/csx_weights` works from the scripts directory. `3.disco.sh` and `brics.sh` consume these exports. `4.prsformer.sh` prepares its own inputs and does not consume CSx weights; `brics.paper.sh` reads completed `main/<trait>` results.
