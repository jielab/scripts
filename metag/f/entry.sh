#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Start the METAG parallel workflow with the configured Python environment.

Usage (from scripts/):
  bash metag/f/entry.sh [workflow arguments]

Environment:
  METAG_CODE_ROOT, METAG_PYTHON
QUICKSTART_HELP
    exit 0
fi
set -euo pipefail
if [[ ${1:-} == --qc-worker ]]; then
    shift
    HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
    module=$1
    shift
    if [[ ${1:-} == --help-full ]]; then
        shift
        source "$HERE/f/env.sh"
        if [[ $module == group_summary ]]; then
            exec "$METAG_PYTHON" "$HERE/f/split_summary.py" group-summary "$@" --help
        fi
        exec "$METAG_PYTHON" "$HERE/f/${module}.py" "$@" --help
    fi
    for arg in "$@"; do
        if [[ $arg == -h || $arg == --help ]]; then
            bash "$HERE/f/usage.sh" "$module"
            exit 0
        fi
    done
    source "$HERE/f/env.sh"
    exec "$METAG_PYTHON" "$HERE/../0f/submit.py" --project metag-qc "$module" "$@"

fi
METAG_CODE_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
source "$METAG_CODE_ROOT/f/env.sh"
workflow_args "$@"
set -- "${WORKFLOW_ARGS[@]}"
"$METAG_PYTHON" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) else "metag HPC needs Python >= 3.10; load a site Python module or set METAG_PYTHON in env.sh")'
"$METAG_PYTHON" -c 'import yaml' || { echo 'PyYAML is required in METAG_PYTHON (python -m pip install PyYAML).' >&2; exit 1; }
exec "$METAG_PYTHON" "$METAG_CODE_ROOT/f/parallel_cli.py" "$@"

