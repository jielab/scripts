#!/usr/bin/env bash
# Source and call matplotlib_python, or run with bash to print the interpreter.
# Probes are opt-in so unrelated workloads keep their own Python runtime.
matplotlib_python() {
    local envs=${DIR_WORK:-/work/sph-huangj}/.conda/envs py path
    local -A seen=()
    for py in "${SHARED_PYTHON:-}" "$envs/py311/bin/python3" "$envs/gu/bin/python3" \
              python3 "${CONDA_PREFIX:-/usr}/bin/python3" "$envs"/*/bin/python3; do
        [[ -n $py ]] || continue
        path=$(type -P -- "$py") || continue
        [[ -x $path && ! ${seen[$path]+yes} ]] || continue
        seen[$path]=1
        if MPLBACKEND=Agg "$path" -B -c 'import matplotlib.pyplot, numpy' >/dev/null 2>&1; then
            printf '%s\n' "$path"
            return 0
        fi
    done
    echo 'No Python can import matplotlib.pyplot and numpy. Set SHARED_PYTHON to a working interpreter.' >&2
    return 1
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    matplotlib_python
fi
