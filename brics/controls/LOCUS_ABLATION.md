# LD-block ablation

The default `./brics.sh run` includes full independent CS ablations and core META ablations for joint CSx traits. The following commands are optional development examples. The standalone entry chooses independent CS when present, then META. Use --source meta to select META when both are available.

```bash
bash f/locus_ablation.sh run --traits height,ldl,t2dm --cores 20
```

Automatic LSF mode submits one job per trait. Each worker reuses the frozen score matrix and intact model predictions. It refits a covered-sum global model and the original elastic-net regional correction for each reduced input, with the same age/sex terms, labelled TRAIN and TUNE participants, family folds and penalty grid. SNP effects and the BED map stay fixed. Ranking uses variance of the selected block score in the complete TRAIN roster. Ranked scenarios drop or retain 1, 4 and 10 blocks. The new analyses also keep the intact global score and restrict correction to the top 10 or the remainder, add 20 PCs to both arms when available, and test three adjacent chromosome 19 blocks for LDL-C. The triplet was chosen after examining the existing coefficients. A single variable block supplies one genetic predictor, so the single-block-only arm reports the global model. A separate interval can be prespecified for one trait using zero-based half-open GRCh38 coordinates. The interval selects whole overlapping blocks. For the accompanying EUR-target AD configuration, after its upstream fit:

```bash
bash f/locus_ablation.sh run --config config/ad_eur.yml --traits ad --interval chr19:44000000-46000000 --cores 20
```

This illustrative window includes multiple genes in the APOE region. The comparison measures dependence on that region and cannot attribute an effect to APOE alone.

Per-trait results appear under `<analysis-root>/locus_ablation/<trait>/`. The independent CS directory is `train_ranked`, and the META directory is `meta_auto`. The smaller --scope core analysis adds the suffix `_core`. An explicit interval has its own directory. `blocks.tsv` contains BED coordinates, ranking, TRAIN variance shares and inclusion flags. `performance.tsv` contains frozen-model accuracy in ALL and ancestry strata. `paired_contrasts.tsv` reports MSE or Brier differences with pointwise family-bootstrap intervals. A negative `regional_minus_global` difference favours the regional model. A positive `regional_minus_global_change_from_intact` after removal means that the regional advantage shrank. The two other contrasts quantify the absolute loss change within each model. Cached predictions and fitted models stay under `main/<trait>/locus_ablation/`. Use `--submit local` in an existing compute allocation and `--wait TRUE` for a blocking LSF submission.

`prediction_contrasts.tsv` reports paired differences in predictive R² or AUROC using within-family influence sums. A positive `gain` favours the regional model. A negative `gain_minus_intact` indicates smaller gain under the restricted specification. Interpret effects on the performance metric separately from effects on squared loss.

## Paired follow-up contrasts

The full population fit and the deletion of the ten highest-variance blocks are both repeated with PC1 to PC20 in the baseline. In `adjust_pc20_drop_top10`, the paired reference is `adjust_pc20`. The complete publication run expects the twenty projected components from the standard cohort stage.

For LDL-C, the centre and both flanks are identified by all six GRCh38 boundaries. The paired reference for flank deletion is centre deletion. The code uses the top-block refit if it coincides with the centre and creates a separate centre refit otherwise. The comparison between correcting only the flanks and correcting the full triplet assesses adding the centre to those correction features. The comparison between correction outside the flanks and correction outside the centre tests two different exclusions. All correction-only models retain the original genome-wide score. The focal regions were chosen after examining this sample.

`paired_change` is the current gain minus the gain for `paired_reference`, with a paired influence-function interval. The full-variant gain is always available as the reference for the separate `gain_minus_intact` field. Brier and MSE intervals from the bootstrap stay in the loss table.
