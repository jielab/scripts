#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
Diet publication: render figures, assemble tables and build the offline report.

Usage:
  ./diet.paper.sh run|paper|web [options]
  ./diet.paper.sh prepare-enrichr [--dir-output DIR] [--config FILE]

Modules:
  prepare-enrichr                 Query DOSE Fig5j gene sets directly on the login node.
  run                             Prepare Enrichr on the login node, then run paper and web.
  paper                           Render PNG figures and numbered .xlsx tables.
  web                             Refresh the viewer from existing analysis output.

Output directory: analysis/diet/paper/

Options:
  --study dose|maha|all            Study selection [all].
  --cohort ygb|nhanes|chns|charls|all
                                  Cohort selection [all].
  --config FILE                   Pipeline configuration [config/diet.json].
  --dir-output DIR                Results root containing completed analyses.
  --dir-files DIR                 Dictionary/resource directory.
  --rscript FILE                  R interpreter; alias --r-bin.
  --python FILE                   Python interpreter; alias --python-bin.
  --submit auto|local|hpc         Execution environment [auto: detect local/LSF].
  --cores N                       CPU budget from shared 0f/0os.sh.
  --queue NAME                    HPC CPU queue [33].
  --wait TRUE|FALSE               Wait for workflow completion [FALSE].
  --job-memory-gb N               Job memory limit in GiB.
  --job-hours N                   Job duration limit in hours.
  --dir-jobs DIR                  Directory for generated commands and plans.
  --plan-only                     Write a plan without executing or submitting.
  --dry-run                       Print scientific commands without executing.
  -h, --help                      Show this help.

Examples:
  # After diet.sh finishes, run from the login node (includes Enrichr preparation).
  ./diet.paper.sh run --study all --cohort all
  ./diet.paper.sh run --study all --cohort all --plan-only
  ./diet.paper.sh paper --study dose --cohort ygb --dry-run
  ./diet.paper.sh run --study all --cohort all --wait TRUE
  ./diet.paper.sh web --study all --cohort all
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
HELPERS=${DIET_HELPERS:-$(dirname -- "$ROOT")/0f}
if [[ $1 == prepare-enrichr ]]; then
    shift
    prepare_python=${DIET_PYTHON:-${DIET_ENV_PREFIX:+$DIET_ENV_PREFIX/bin/python3}}
    prepare_python=$(command -v "${prepare_python:-python3}") || { echo 'Python 3 is required for Enrichr.' >&2; exit 2; }
    export PYTHON_BIN=$prepare_python
    source "$HELPERS/0os.sh"
    exec "$prepare_python" "$ROOT/f/enrichr.py" prepare "$@"
fi
source "$HELPERS/paper_name.sh"
workflow_paper_name "${BASH_SOURCE[0]}" "$@"
if [[ $1 == --plan-only ]]; then set -- run "$@"; fi
if [[ $1 == run ]]; then
    # Prepare before submission; preview modes must remain side-effect free.
    prepare_args=()
    prepare_online=1
    study=all
    cohort=all
    args=("$@")
    for ((i=1; i<${#args[@]}; i++)); do
        case "${args[i]}" in
            --plan-only|--dry-run|--write-cmd|--list-steps|-h|--help) prepare_online=0 ;;
            --config|--dir-output)
                ((i+1<${#args[@]})) || { echo "Missing value for ${args[i]}" >&2; exit 2; }
                prepare_args+=("${args[i]}" "${args[i+1]}"); i=$((i+1)) ;;
            --config=*|--dir-output=*) prepare_args+=("${args[i]}") ;;
            --study) study=${args[i+1]:-}; i=$((i+1)) ;;
            --cohort) cohort=${args[i+1]:-}; i=$((i+1)) ;;
            --study=*) study=${args[i]#*=} ;;
            --cohort=*) cohort=${args[i]#*=} ;;
        esac
    done
    if ((prepare_online)) && [[ $study == all || $study == dose ]] && [[ $cohort == all || $cohort == ygb ]]; then
        bash "$ROOT/diet.paper.sh" prepare-enrichr "${prepare_args[@]}"
    fi
    shift; set -- paper,web "$@"
fi
case "$1" in
    paper|web|paper,web) ;;
    *) printf 'Unknown module: %s\n' "$1" >&2; usage >&2; exit 2 ;;
esac
diet_entry="$ROOT/diet.paper.sh"
source "$ROOT/f/entry.sh"
