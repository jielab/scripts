#!/usr/bin/env bash
set -euo pipefail
umask 077
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
source "$root/../0f/workflow_env.sh"
workflow_select_submit "$@"
source "$root/../0f/0os.sh"
python=${BRICS_PYTHON:-${BRICS_CONDA_ENV:-${DIR_WORK}/.conda/envs/brics}/bin/python}
if ! command -v "$python" >/dev/null 2>&1; then python=python3; fi
python=$(command -v "$python")
prefix=$(dirname "$(dirname "$python")")
if [[ -f $prefix/lib/libstdc++.so.6 ]]; then
    export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
export PATH="$(dirname "$python"):$PATH"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
exec "$python" "$root/controls/locus_ablation.py" "$@"
