#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Dispatch YY analysis or manuscript rendering through the shared runtime.

Usage (from scripts/):
  source yy/f/entry.sh analysis [options]

Environment:
  WORKFLOW_RSCRIPT, YY_RSCRIPT, YY_PYTHON, LE8_PYTHON, DIR_WORK, PYTHON_BIN, R_BIN,
  WORKFLOW_PYTHON
SCRIPT_HELP
    exit 0
fi
action=$1
shift
source "$root/../0f/workflow_env.sh"
workflow_init yy "$@"
source "$root/../0f/local_runtime.sh"
if [[ $submit == hpc ]]; then
    export YY_RSCRIPT=$WORKFLOW_RSCRIPT
    [[ -x $YY_RSCRIPT ]] || export YY_RSCRIPT="$root/f/shared_r.sh"
    export YY_PYTHON=${YY_PYTHON:-${LE8_PYTHON:-$DIR_WORK/.conda/envs/le8/bin/python3}}
    if [[ -r "$(dirname "$YY_PYTHON")/../lib/libstdc++.so.6" ]]; then
        export LD_LIBRARY_PATH="$(dirname "$YY_PYTHON")/../lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    fi
else
    export YY_PYTHON=${YY_PYTHON:-${PYTHON_BIN:-$(workflow_local_runtime le8 python3 python3)}}
    export YY_RSCRIPT=${YY_RSCRIPT:-${R_BIN:-Rscript}}
fi
exec "$WORKFLOW_PYTHON" "$root/f/workflow_definition.py" "$action" "${WORKFLOW_ARGS[@]}"
