# BRICS boundary and predictability controls

The default `./brics.sh run` includes these controls and the refits described in LOCUS_ABLATION.md. The following standalone invocation is optional for development.

```bash
./f/brics.controls.sh run --traits height,ldl,t2dm --cores 20
```

Auto-detection submits one single-node LSF job per trait on the cluster. Each of three fixed seeds produces a contiguous and a dispersed partition. All six are fit serially in the evidence stage. To run only the fast forecast evaluation, use `--analysis count`. Use `--analysis map` for regional map controls alone. `--analysis-root` overrides the shared BRICS path. `--submit local`, `--queue`, `--wait TRUE` and `--plan-only` are supported. The same entry accepts an additional trait such as `ad` once its ordinary BRICS analysis including ABM has completed.

## Does the LD map contribute beyond flexible regional weighting?

The comparator uses the exact discovered single-source posterior, the original list of covered SNPs, genotype dosages, target ALT allele, TRAIN missing-dosage frequencies and affine offsets. On each chromosome it permutes the original block SNP counts and assigns covered SNPs consecutively by GRCh38 position (target ID breaks ties). This preserves the number of predictors, structural zeros and SNP-count distribution per chromosome. The null windows can span genomic gaps. The genomic length, effect-size distribution and cross-boundary LD may change. The control directly tests the single.regional model. The four-channel block.stack uses additional predictors and is outside this control.

The fit reuses the primary family-OOF global baseline recipe, identical TRAIN/TUNE rosters, covariates, elastic-net grid, tuning rules and prediction scale. The native covered global covariate is used in both arms. Every person's recomputed control sum must agree with the native sum within scoring precision. Output includes actual boundary overlap and tied-position splits. The three map seeds (104729, 130363, 155921) were fixed independently of the phenotypes. Each seed is reported. The summary averages the loss for the three maps separately for each individual; it does not ensemble their predictions. The interval conditions on the fitted models and chosen maps. These few local alternative maps do not constitute a formal randomization test over all possible partitions.

`map.paired.tsv` reports native minus control performance on common TEST people, overall and by ancestry. For binary traits, case and control strata provide class-specific Brier loss. AUROC is undefined in a one-class stratum and is reported missing when no within-stratum discrimination is estimable. Negative MSE/Brier differences and positive predictive R²/AUROC differences favor the native map. Cluster-sandwich 95% intervals aggregate paired empirical influence by family. Predictive R² includes uncertainty in the TEST variance. Sparse strata warrant particular care.

## Does donor count identify harder predictions before outcomes are known?

The anchor is the frozen `single.regional` prediction. A large error exceeds the 80th percentile of its observed squared errors in CAL-B. This endpoint and the 20%, 50% and 80% coverage rules are fixed before reading the TEST labels. All methods share the same high-error endpoint. Three frozen ranking scores are compared: negative twin count, the existing risk/covariate error forecast, and that forecast's count-augmented counterpart. Higher scores indicate a higher predicted chance of a large error or higher expected error.

`predictability.discrimination.tsv` reports TEST AUROC for identifying large errors and paired AUROC differences versus the risk-only ranking. This evaluates prediction-error discrimination, separate from disease AUROC. It uses empirical midranks for ties and family-clustered, paired influence intervals. `predictability.coverage.tsv` reports realized coverage, selected and full-roster loss, and paired differences versus risk-only selection at each CAL-B coverage target. Squared loss is Brier loss for a binary phenotype. A deterministic, outcome-independent participant-ID hash resolves large count ties at the boundary. The count can be zero among those selected when the target coverage exceeds the fraction with donors. The existing reports show availability of an actual matched donor. Coverage denominators include all eligible roster members, while loss and ROC use observed phenotypes. Global thresholds apply to each subgroup. Ancestry-specific realized coverage and the separate case/control rows reveal differences in composition. The case/control rows use outcome status for retrospective auditing only.

The original CAL-A/CAL-B group hash is reused: CAL-A fits the upstream forecasters and CAL-B defines the new thresholds. Calibration sample and cutoff uncertainty are outside the TEST intervals. In binary disease, the high-error endpoint may be dominated by cases; read the class-specific results and case retention. These are conditional cohort averages and discrimination statistics, not patient-specific guarantees. The current UKB test split has already been inspected. Confirmatory claims require applying frozen choices to a new cohort or untouched holdout.

## Outputs and reuse

Aggregate tables are published via `controls/<trait>/index.tsv` and `controls/<trait>/summary/`. A dispersed control permutes SNP membership within chromosome while keeping the contiguous control’s bin sizes and original SNP contributions. It is not a BED map. `map.paired.tsv`, `dispersed.paired.tsv` and `contiguous_vs_dispersed.tsv` give the three contrasts. For quantitative traits higher predictive R² is better. For all traits lower squared loss is better.

Restricted predictions and map bundles stay under `main/<trait>/_private/map_refits/`. The .gitignore created for a new main directory cannot change any tracked Git history. Never synchronize prior `controls/*/maps` directories to a public remote. The condensed report is `paper/BRICS/brics_Aggregates.zip`.

## Sensitivity of individual predictions to the partition

The joint workflow writes four additional summary tables. The label-free reports `map.stability.tsv`, `map.pairs.tsv` and `map.thresholds.tsv` distinguish the entire roster, the TEST roster and TEST participants with outcomes. Rankings include ties at each threshold. The per-person spread in the probability of T2D is stored as a probability, so multiply by 100 for percentage points. The mean of the map-specific losses is distinct from the loss of the average prediction.

The `map.ensemble.tsv` table compares an equal-weight average of the alternate maps and an equal-weight average including the consensus predictions to the consensus alone. The metric columns identify AUROC, predictive R², MSE or Brier. Positive gain always favours the ensemble. Uncertainty uses paired family influence contributions, conditional on the fitted maps. The variance decomposition is verified for each subgroup. Class-specific Brier comparisons include no within-class AUROC.

The joint job also adds `map_sd` to the existing error forecasts. The score is the population standard deviation across the three contiguous control predictions for each individual. The target remains a large squared error of the consensus predictor. The CAL-B thresholds, tie handling and coverage targets are identical to those for count. The comparison is exploratory. A standalone count-only run does not require the three maps and omits this score.
