#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
LE8 | Incident disease associations, prediction and molecular mechanisms

Usage:
  ./le8.sh run|MODULE[,MODULE...] [options]

Modules:
  run                              Run C1 through C5 and molecular PGS follow-up for each selected trait and assay.
  c1_correlate                     PWAS/MWAS and held-out clinical, glmnet and LightGBM comparisons.
  c2_cause                         Causal analyses, including two-sample MR and MR-link-2.
  c3_coloc                         Colocalization, enrichment and fine-mapping.
  c4_connect                       LE8-supervised panels, clustering and mediation.
  c5_cellulation                   Cell-type annotations and evidence.
  pgs_focus                        Analyze available molecular polygenic scores.
  install                          Check or install configured dependencies.
  evidence | viewer                Index or view results.

Options:
  --Y CSV                          Outcomes [cvd_cad,cvd_pad,cvd_afib,cvd_hfail,mi].
  --biom CSV                       Assays [prot,met].
  --dx-date icd                    Incident ICD-10. Baseline cases are excluded. REF-only controls are masked.
  --methods CSV                    C1 models [clinical,glmnet,lightgbm].
  --config FILE                    C1 method configuration [config/c1_methods.json].
  --association run|skip|auto      C1 association analysis [run].
  --min-cases-with-biom N          Minimum assay-specific case count.
  --bootstrap N                    C1 family bootstrap draws [1000].
  --ygb-phe DIR                    YGB phenotype directory.
  --replace TRUE|FALSE             Recompute or reuse completed, matching stages [TRUE].
  --python FILE                    Scientific Python interpreter.
  --r-bin FILE                     Local Rscript executable. LSF uses the shared R launcher.
  --analysis-root DIR              Project analysis directory.
  --plan-dir DIR                   Directory for the generated plan.
  --queue NAME                     LSF CPU queue from 0f/0os.sh.
  --cores N                        CPU budget per analysis job from 0f/0os.sh.
  --jobs-N N                       Concurrent local jobs.
  --submit auto|local|hpc           Auto-detect local execution or LSF [auto].
  --wait TRUE|FALSE                Wait for submitted jobs [FALSE].
  --plan-only                      Write the plan and commands without starting work.
  -h, --help                       Show this help.

Examples:
  ./le8.sh run
  ./le8.sh c1_correlate --Y cvd_cad --biom prot,met --plan-only
  ./le8.sh run --replace FALSE
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
if [[ $1 == --plan-only ]]; then set -- run "$@"; fi
if [[ $1 == run ]]; then shift; set -- c1_correlate,c2_cause,c3_coloc,c4_connect,c5_cellulation,pgs_focus "$@"; fi
if [[ $1 == *, ]]; then usage >&2; exit 2; fi
IFS=, read -ra selected_modules <<< "$1"
for module in "${selected_modules[@]}"; do
    case "$module" in
        install|evidence|viewer|c1_correlate|c2_cause|c3_coloc|c4_connect|c5_cellulation|pgs_focus) ;;
        *) printf 'Unknown module: %s\n' "$module" >&2; usage >&2; exit 2 ;;
    esac
done
LE8_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$LE8_ROOT/f/entry.sh"
set -- "${WORKFLOW_ARGS[@]}"
source "$LE8_ROOT/../0f/console.sh"
{
    le8_main "$@"
    exit $?
}
