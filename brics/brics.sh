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
  prepare                         Prepare the target cohort and applicable CS/CSx scores.
  run                             Build dependencies, fit the primary models, matched maps and ablations.
  predict                         Apply a frozen regional/stack model; see predict --help.
  match                           Count TRAIN donors for new profiles; see match --help.
  Weights                         Generate discovery posteriors with ./2.csx.sh run.
  Publication                     Generate the article and supplement data with ./brics.paper.sh run.

Methods (--method CSV):
  single.blocks, single.stack     Independent PRS-CS block matrix, global/elastic-net/ridge and stack.
  twins, abm                      Family-excluded donor counts, matched predictions and error forecasts.
  csx.score, csx                  CSx scoring and benchmark (2+ panels).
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
                                  Joint CSx includes the global benchmark, block.stack,
                                  block.glmnet.constant, blocknet.disco.global, universal.auto and
                                  META block ablation. Matched four-panel controls are attempted
                                  separately for five-panel height, ldl and t2dm.
                                  For both branches on a CSx trait use 2.csx.sh --cs-controls TRUE.

Inputs and outputs:
  Weights                         <root>/<id>/gwas/ from 2.csx.sh, including <trait>.ALL/gwas/
                                  for a joint catalog and each source's own csx/ for its weights.
  Target                          GRCh38 PGEN/PVAR/PSAM, phenotype, covariates, family data, uni.bed.
  DiscoDivas                      Only reads existing 3.disco/<trait>/ outputs. No DiscoDivas fitting.
                                  Active brics.disco.<trait> jobs are awaited via done(jobid).
                                  Without a fit or active job, Disco-dependent models are skipped.
  Analysis                        <analysis-root>/main/<trait>/<method>/ ; methods.tsv and index.html
                                  in main/; submission scripts and logs in jobs/ and logs/.

Options for run and prepare:
  --traits CSV                    Trait names [discover base traits in the selected root].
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
  --replace TRUE|FALSE            Skip verified stages before submission. TRUE refits BRICS stages [FALSE].
  --plan-only                     Write the plan without running or submitting it.
  -h, --help                      Show this help.

Examples:
  ./brics.sh run --submit hpc --queue 38 --wait TRUE
  ./brics.sh run --traits ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
  ./brics.sh run --traits ad --method single.stack,abm --plan-only
  ./brics.sh prepare --traits ldl --grch 38
  ./brics.sh run --traits ldl --dir-weights data/gwas/main/common --method block.stack
  ./brics.paper.sh run --submit hpc --queue 38 --wait TRUE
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
