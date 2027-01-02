#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Resolve HealthFlux paths, Python and runtime settings.

Usage (from scripts/):
  source le8/world/f/runtime.sh

Functions:
  flux_paths, flux_runtime

Environment:
  FLUX_ROOT, FLUX_ENV, CONDA_PREFIX, OS_GU_CONDA, DIR_WORK, FLUX_PYTHON
QUICKSTART_HELP
    exit 0
fi
# Resolve paths without borrowing a Python environment.
flux_paths() {
    local requested=auto previous='' arg
    for arg in "$@"; do
        if [[ $previous == --machine ]]; then requested=$arg; fi
        case "$arg" in --machine=*) requested=${arg#*=} ;; esac
        previous=$arg
    done
    submit=$requested
    source "$FLUX_ROOT/../../0f/0os.sh" || return
    export FLUX_MACHINE=$submit
    if [[ -z ${FLUX_ENV:-} ]]; then
        local candidate
        for candidate in "${CONDA_PREFIX:-/nonexistent}" "$HOME/anaconda3/envs/ai" "$HOME/miniforge3/envs/ai" "$HOME/.conda/envs/ai" "$OS_GU_CONDA/envs/ai" "$DIR_WORK/.conda/envs/ai"; do
            if [[ ${candidate##*/} == ai && -x $candidate/bin/python && -d $candidate/conda-meta ]]; then
                export FLUX_ENV=$candidate
                break
            fi
        done
        export FLUX_ENV=${FLUX_ENV:-$HOME/.conda/envs/ai}
    fi
}

flux_runtime() {
    flux_paths "$@" || return
    if [[ -n ${LE8_FLUX_PYTHON:-} ]]; then
        export FLUX_PYTHON="$LE8_FLUX_PYTHON"
        [[ -x "$FLUX_PYTHON" ]] || { echo "Set LE8_FLUX_PYTHON to an executable" >&2; return 2; }
        return 0
    fi
    if [[ -n ${FLUX_PYTHON:-} && $FLUX_PYTHON != "$FLUX_ENV/bin/python" ]]; then
        echo "ERROR: FLUX_PYTHON must be $FLUX_ENV/bin/python; unset the old override." >&2
        return 2
    fi
    export FLUX_PYTHON=$FLUX_ENV/bin/python
    if [[ ! -x $FLUX_PYTHON || ! -d $FLUX_ENV/conda-meta ]]; then
        echo "ERROR: Existing ai environment missing: $FLUX_ENV. Set FLUX_ENV to its absolute path." >&2
        return 2
    fi
    export PYTHONNOUSERSITE=1
    export LD_LIBRARY_PATH="$FLUX_ENV/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    "$FLUX_PYTHON" -I "$FLUX_ROOT/f/check_install.py" --preflight --prefix "$FLUX_ENV" || return
}
