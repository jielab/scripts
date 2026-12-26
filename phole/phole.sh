#!/usr/bin/env bash

# Public help returns before runtime setup, input access or job submission.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    case "${1:-}" in
        ""|-h|--help|help)
            cat <<'PUBLIC_ENTRY_HELP'
PHOLE: protein interaction input checks, analysis and validation.

Usage:
  ./phole.sh run|MODULE [options]

Modules:
  run                              Input checks -> prepare -> edge-check -> fit -> discover -> validate -> plot.
  MODULE[,MODULE...]               Select cross-check, manifest, specificity-check, fingerprint-check,
                                   prepare, edge-check, fit, discover, validate or plot.
  fingerprint-plan | rebuild-plan  Write reviewable plans.

Options:
  --queue NAME --cores N --memory-gb N Resources [queue 33, shared CPU budget, 32 GiB]
  --dir-out DIR --protein-map FILE Results and protein mapping
  --replace TRUE|FALSE             Recompute or reuse outputs [TRUE]
  --plan-only                      Preview commands without submitting
  -h, --help                       Show this help.

Study and execution options:
  --submit VALUE                   Execution environment [auto]; explicit overrides remain available
  --wait TRUE|FALSE                Wait.
  --python VALUE                   Scientific interpreter [PHOLE_PYTHON / WORKFLOW_PYTHON]
  --hours VALUE                    Hours. [120]
  --dir-gwas-root PATH             Four-cohort full-GWAS root (YGB subfolder is prot)
  --dir-cross-root PATH            Four-cohort mplot root [completed PHOLE rebuild, otherwise --dir-gwas-root]
  --annotation PATH                Protein annotation [<gwas-root>/prot.annot.tsv]
  --sentinels PATH                 Build sentinel table [shared OS_SNP_LIST / DIR_YGB/common/snp.lst]
  --primary VALUE                  Primary. [ygb]
  --category VALUE                 Category. [common]
  --assay-manifest PATH            Explicit complete-summary manifest takes precedence over path discovery
  --candidate-loci PATH            Candidate loci.
  --dataset-builds VALUE           User-confirmed actual files [ygb=38,ckb=38,decode=38,scot=38]; override for different inputs [ygb=38,ckb=38,decode=38,scot=38]
  --dataset-ancestries VALUE       Cohort ancestries [ygb=EUR,ckb=EAS,decode=EUR,scot=EUR]; pass an empty string for unknown [ygb=EUR,ckb=EAS,decode=EUR,scot=EUR]
  --refresh-summaries              After the initial cross-check, rebuild four mplot summaries and audit their output
  --allow-scan                     Allow sequential full-summary reads if tabix is unavailable (default) [True]
  --no-allow-scan                  Require indexed extraction; disable sequential full-file reads
  --tabix VALUE                    Tabix. [tabix]
  --cis-flank N                    Cis flank. [500000]
  --coordinate-window VALUE        Use corroborated gene bodies or supplied points before adding cis-flank [body]
  --map-build VALUE                Declared build of optional protein-map CHR/POS [38]
  --trans-rich N                   Trans rich. [5]
  --discovery-protein-list PATH    Discovery protein list.
  --target-protein-list PATH       Optional canonical PROTs retained as matrix targets in every cohort
  --target-selection-scope VALUE   Target selection scope. [unknown]
  --specificity-queries PATH       External-selected own-cis query list [specificity/specificity-queries.tsv]
  --skip-specificity-window-scan   Query external sentinel variants only; do not inspect full target cis intervals
  --with-fingerprint-gwas          After cross-check, discover complete GWAS paths and run different-protein regional follow-up; does not rewrite .sig.txt
  --fingerprint-pairs PATH         Explicit frozen different-target hypotheses; otherwise select current T1/T2 candidates
  --fingerprint-selection VALUE    Summary-based nomination rule; core-six means current T1/T2 tier, not a forced case count [core-six]
  --fingerprint-region-flank N     Full-GWAS window on each side of union summary leads; gene cis windows separately use --cis-flank [250000]
  --locus-bed PATH                 Locus bed.
  --locus-build VALUE              Locus build.
  --locus-bed-coordinates VALUE    Locus bed coordinates. [bed0]
  --folds N                        Folds. [5]
  --rank-grid VALUE                Rank grid. [0,2,4,8]
  --iterations N                   Iterations. [30]
  --ridge VALUE                    Ridge. [5.0]
  --seed N                         Seed. [20261105]
  --min-targets N                  Min targets. [10]
  --validation-min-targets N       Optional coverage threshold for external validation [--min-targets]
  --min-null N                     Min null. [30]
  --max-candidates N               Max candidates. [50]

Examples:
  ./phole.sh run --plan-only
  ./phole.sh cross-check --plan-only
  ./phole.sh prepare,edge-check,fit,discover,validate,plot
PUBLIC_ENTRY_HELP
            exit 0 ;;
        all) printf 'Use run for the complete workflow; see -h.\n' >&2; exit 2 ;;
    esac
fi
if [[ ${1:-} == run ]]; then shift; set -- cross-check,manifest,specificity-check,fingerprint-check,prepare,edge-check,fit,discover,validate,plot "$@"; fi
# Public PHOLE workflow and submission interface.
usage() {
    bash "${BASH_SOURCE[0]}" --help
}
set -euo pipefail
# Print one concise help page and stop before the Python parser.
for _phole_arg in "$@"; do
    case "$_phole_arg" in -h|--help) usage; exit 0 ;; esac
done
unset _phole_arg
PHOLE_ENTRY_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
phole_runtime_override=${PHOLE_PYTHON:-${WORKFLOW_PYTHON:-}}
source "$PHOLE_ENTRY_DIR/../0f/workflow_env.sh"
workflow_init phole "$@"
# Use the tested project runtime on HPC without activating or changing shared environments.
# Explicit --python and PHOLE_PYTHON remain authoritative; other machines retain shared defaults.
if [[ $submit == hpc && -z ${PHOLE_PYTHON:-} && -x "$DIR_SOFTWARE/venvs/phole-v5/bin/python" ]]; then
    export PHOLE_PYTHON="$DIR_SOFTWARE/venvs/phole-v5/bin/python"
elif [[ $submit == local && -z $phole_runtime_override ]]; then
    source "$PHOLE_ENTRY_DIR/../0f/local_runtime.sh"
    export PHOLE_PYTHON=$(workflow_local_runtime phole python "$(workflow_local_runtime '' python python3)")
fi
unset phole_runtime_override
exec "${PHOLE_PLAN_PYTHON:-python3}" "$PHOLE_ENTRY_DIR/f/pipeline.py" "${WORKFLOW_ARGS[@]}"
