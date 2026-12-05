#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Route METAG QC modules to their worker and planner.

Usage (from scripts/):
  bash metag/f/qc_entry.sh MODULE [options]

Environment:
  METAG_PYTHON
QUICKSTART_HELP
    exit 0
fi
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
module=$1
shift
if [[ ${1:-} == --help-full ]]; then
    shift
    source "$HERE/f/env.sh"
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

