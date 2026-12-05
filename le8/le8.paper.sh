#!/usr/bin/env bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../0f" && pwd -P)/paper_name.sh"
workflow_paper_name "${BASH_SOURCE[0]}" "$@"
set -euo pipefail

usage() {
    cat <<'HELP'
LE8 | Mechanism workbooks and detailed publication outputs

Usage:
  ./le8.paper.sh run|paper|share|shiny [options]

Modules:
  run | report                     Summarize endpoint counts, paired C1 models and C2–C5 evidence by trait.
  paper --details                  Generate detailed publication outputs for selected scopes.
  share                            Export a portable viewer bundle.
  shiny                            Launch the local viewer or prepare viewer inputs on HPC.

Options:
  --Y CSV                          Outcomes [cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi].
  --biom CSV                       Assays [prot,met].
  --fit-joint                      Include the joint-assay model in detailed processing.
  --fit-genetic                    Include the genetic model.
  --fit-reference                  Fit reference models.
  --index-only                     Index existing paper results.
  --replace TRUE|FALSE             Recompute or reuse complete outputs [TRUE].
  --python FILE --r-bin FILE       Scientific Python and local Rscript.
  --analysis-root DIR              Project analysis directory.
  --plan-dir DIR                   Directory for the generated plan.
  --queue NAME                     LSF CPU queue [33].
  --cores N                        CPU budget per analysis job [HPC 20, local 16].
  --jobs-N N                       Concurrent local jobs.
  --submit auto|local|hpc           Auto-detect local execution or LSF [auto].
  --wait TRUE|FALSE                Wait for submitted jobs [FALSE].
  --plan-only                      Write the plan and commands without starting work.
  -h, --help                       Show this help.

Outputs:
  analysis/le8/paper/<trait>/mechanism_summary.xlsx

Examples:
  ./le8.paper.sh run
  ./le8.paper.sh paper --details --Y cvd_cad --biom prot,met --plan-only
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
if [[ $1 == --plan-only ]]; then set -- run "$@"; fi
if [[ $1 == run || $1 == report || $1 == paper ]]; then
    shift
    # Keep the detailed native fit switches supported by the former run command.
    action=paper_summary
    for arg in "$@"; do
        case "$arg" in --details|--fit-joint|--fit-genetic|--fit-reference|--index-only) action=paper ;; esac
    done
    set -- "$action" "$@"
fi
if [[ $1 == *, ]]; then usage >&2; exit 2; fi
IFS=, read -ra selected_modules <<< "$1"
for module in "${selected_modules[@]}"; do
    case "$module" in
        paper_summary|paper|share|shiny) ;;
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
