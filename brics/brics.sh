#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
BRICS: block re-weighted continuous shrinkage on a shared LD map.

Usage:
  ./brics.sh run|prepare [options]
  ./brics.sh predict|match [options]

Modules:
  prepare                         Build the target cohort and single-GWAS block matrix (optional).
  run                             Build dependencies, fit the primary models, matched maps and ablations.
  predict                         Apply a frozen regional/stack model; see predict --help.
  match                           Count TRAIN donors for new profiles; see match --help.
  Weights                         Generate discovery posteriors with ./2.csx.sh run.
  Publication                     Generate the article and supplement data with ./brics.paper.sh run.

Methods (--method CSV):
  single.blocks, single.stack     Independent PRS-CS block matrix, global/elastic-net/ridge and stack.
  twins, abm                      Family-excluded donor counts, matched predictions and error forecasts.
  csx.score, csx, disco           CSx scoring and benchmark (2+ panels), DiscoDivas (4 panels).
  block.glmnet                    Regional elastic net on ancestry channels.
  block.glmnet.disco              Regional elastic net with individual DiscoDivas ancestry weights.
  block.glmnet.constant           Compare individual gates with a constant-gate model.
  blocknet.disco, block.stack     Regional neural model and calibration-set ensemble.
  universal.auto, universal.fixed Auto/fixed-phi META block and matched global models.
  block.lightgbm                  Regional boosting sensitivity analysis.
  blocknet.disco.global           Global-input neural comparison.
  direct.linear, direct.regional_ridge, direct.global_mlp, direct.blocknet
                                  Direct-model sensitivity comparisons.
  cohort, all                     Prepare the roster, or request every applicable method.
  evidence                        Matched boundary controls, refit masks, PC sensitivity and ABM audit.
  Default                         Run applicable methods. CS includes single.stack, abm and evidence.
                                  Joint CSx includes the global benchmark. With all four BRICS panels,
                                  also run block.stack, block.glmnet.constant and universal.auto.
                                  For both branches on a CSx trait use 2.csx.sh --cs-controls TRUE.

Inputs and outputs:
  Weights                         <root>/<trait>/pgs/brics/manifest.tsv from 2.csx.sh.
                                  <root>/<trait>/pgs/<trait>.<label>.gz is the PLINK-ready export.
  Target                          GRCh38 PGEN/PVAR/PSAM, phenotype, covariates, family data, uni.bed.
                                  Four-panel fits also use the projected PCs and ancestry assignments.
  Analysis                        <analysis-root>/main/<trait>/<method>/ ; methods.tsv and index.html
                                  in main/; submission scripts and logs in jobs/ and logs/.

Options for run and prepare:
  --traits CSV                    Trait names [configured height,ldl,t2dm].
  --method CSV                    Select methods and include their dependencies [primary set above].
  --dir-weights DIR               Posterior root [DIR_GWAS/main/common]. Alias --dir-gwas.
  --genotype-dir DIR              Override GRCh38 target genotype directory.
  --analysis-root DIR             BRICS fit and paper root [ANALYSIS_ROOT/brics or config].
  --config FILE                   Paths, outcome definitions and model settings [config/brics.yml].
  --grch 38                       Target genome build [38].
  --submit auto|local|hpc         Select local execution or LSF [auto].
  --queue NAME                    Default HPC queue for scoring, 38 for the combined regional models.
  --cores N                       CPU budget [20 on HPC]. Short serial stages request fewer slots.
  --wait TRUE|FALSE               Wait for submitted LSF jobs [FALSE].
  --replace TRUE|FALSE            Refit stages or reuse matching completed fits [FALSE].
  --plan-only                     Write the plan without running or submitting it.
  -h, --help                      Show this help.

Examples:
  ./2.csx.sh run --traits height,ldl,t2dm --cs-controls TRUE --wait TRUE
  ./brics.sh run --traits height,ldl,t2dm --wait TRUE
  ./brics.sh run --traits ad --method single.stack,abm --plan-only
  ./brics.sh prepare --traits ldl --grch 38
  ./brics.sh run --traits ldl --dir-weights data/gwas/main/common --method block.stack
  ./brics.paper.sh run --traits height,ldl,t2dm
HELP
}
case "${1:-}" in ""|help) usage;exit 0;; esac
for arg in "$@"; do
    case "$arg" in
      -h|--help)
        case "$1" in
          predict) cat <<'HELP'
BRICS predict: apply a frozen model to a new block-score matrix.

Usage:
  ./brics.sh predict --model FILE --blocks DIR --covariates FILE --out FILE

Options:
  --model FILE                    Fitted single.stack/stack.joblib or regional model.joblib.
  --blocks DIR                    Matching scores.npy, ids.tsv, features.tsv and weight_spec.json.
  --covariates FILE               TSV with id, age and the same sex coding used for fitting.
  --out FILE                      Output predictions (.tsv or .tsv.gz).
  -h, --help                      Show this help.
HELP
            ;;
          match) cat <<'HELP'
BRICS match: find support for new profiles in a fitted TRAIN donor reference.

Usage:
  ./brics.sh match --reference DIR --blocks DIR --families FILE --out FILE [options]

Options:
  --reference DIR                 Completed twins/ directory.
  --reference-blocks DIR          Original single.blocks/ directory if it has moved.
  --blocks DIR                    Query scores.npy, ids.tsv, features.tsv and weight_spec.json.
  --families FILE                 TSV with query id, group_id and ancestry. Use shared family IDs.
  --out FILE                      Per-person support and matched-donor output.
  -h, --help                      Show this help.
HELP
            ;;
          *) usage;;
        esac
        exit 0;;
    esac
done
exec bash "$root/f/run_entry.sh" brics "$@"
