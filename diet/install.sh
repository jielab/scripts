#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
Diet analysis environment

Usage:
  ./install.sh run [--prefix DIR] [--with-optional]
  ./install.sh --check [--prefix DIR] [--with-optional]

Modes:
  --check   Inspect the configured runtime.
  run       Reuse a compatible runtime or install the required dependencies.

Reuse a compatible runtime, or prepare a dedicated Conda environment for MAHA and DOSE.
Run directly on the login node when a new software environment is needed.
The default prefix is DIR_SOFTWARE/diet/env. Set DIET_ENV_PREFIX to the
installed prefix when running the workflows. Existing HPC runtimes can
also run the analyses directly.

Options:
  --prefix DIR       Dedicated environment to create or update.
  --with-optional    Also install optional R plotting/prediction packages.
  --check            Check the selected/shared runtime without installing.
  -h, --help         Show this help.

Examples:
  ./install.sh --check
HELP
}

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if (( $# == 0 )); then usage; exit 0; fi
if [[ $1 == run ]]; then shift; fi
HELPERS=${DIET_HELPERS:-$root/../0f}
prefix=${DIET_ENV_PREFIX:-}
optional=()
check_only=false
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --prefix) [[ -n ${2:-} && $2 != -* ]] || { echo '--prefix needs a directory' >&2; exit 2; }
                  prefix=$2; shift 2 ;;
        --with-optional) optional=(--with-optional); shift ;;
        --check) check_only=true; shift ;;
        *) printf 'Unknown option: %s\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
done
source "$root/../0f/install_modules.sh"
[[ -z ${LSB_JOBID:-} ]] || { echo 'Install the environment on the login node.' >&2; exit 2; }
check_runtime() (
    source "${DIET_HELPERS:-$root/../0f}/0os.sh" || return
    [[ -z $prefix ]] || export DIET_ENV_PREFIX="$prefix"
    source "$root/f/runtime_env.sh" || return
    "$DIET_PYTHON" "$root/../0f/install_python.py" --check -r "$root/require.txt" &&
    "$DIET_PYTHON" -c 'import numpy,pandas,scipy,sklearn,matplotlib,PIL,fitz,joblib,threadpoolctl,lightgbm,xgboost,catboost,shap,packaging,nibabel,nilearn,skimage,vtk,enigmatoolbox,openpyxl' &&
    "$DIET_RSCRIPT" --vanilla "$root/f/install.R" --check "${optional[@]}"
)
if [[ $check_only == true ]]; then check_runtime; exit; fi
if check_runtime; then
    echo '[REUSE] Existing MAHA/DOSE runtime satisfies requirements'; exit 0
fi
if [[ -z $prefix ]]; then
    export PYTHON_BIN=${PYTHON_BIN:-$(command -v python3)}
    source "${DIET_HELPERS:-$root/../0f}/0os.sh"
    prefix="$DIR_SOFTWARE/diet/env"
else
    source "${DIET_HELPERS:-$root/../0f}/0os.sh"
fi
prefix=$(realpath -m -- "$prefix")
conda_bin=${CONDA_EXE:-conda}
command -v "$conda_bin" >/dev/null || { echo 'Load Conda on the login node before installing.' >&2; exit 1; }
for input in "$root/env.yml" "$root/require.txt" "$root/f/install.R"; do
    [[ -s $input ]] || { printf 'Missing installer input: %s\n' "$input" >&2; exit 1; }
done
if [[ -f $prefix/conda-meta/history ]]; then
    # Preserve a usable base; pip and R below repair only missing requirements.
    if ! "$conda_bin" run --prefix "$prefix" python -c 'import sys; assert sys.version_info >= (3,11)' ||
       { [[ $submit != hpc ]] && ! "$conda_bin" run --prefix "$prefix" Rscript --vanilla -e 'stopifnot(getRversion() >= "4.5.0")'; }; then
        "$conda_bin" env update --prefix "$prefix" --file "$root/env.yml"
    fi
else
    "$conda_bin" env create --prefix "$prefix" --file "$root/env.yml"
fi
unset PYTHONHOME PYTHONPATH R_HOME R_LIBS R_LIBS_SITE
export R_LIBS_USER="$prefix/lib/R/library" R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null PYTHONNOUSERSITE=1
run=("$conda_bin" run --no-capture-output --prefix "$prefix")
"${run[@]}" python "$root/../0f/install_python.py" --requirement "$root/require.txt"
if [[ $submit == hpc ]]; then
    export DIET_R_LIBRARY=${DIET_R_LIBRARY:-$DIR_SOFTWARE/diet/R-library}
    mkdir -p "$DIET_R_LIBRARY"
    export WORKFLOW_R_LIBS_USER="$DIET_R_LIBRARY:$WORKFLOW_R_LIBS_USER"
    "$WORKFLOW_RSCRIPT" --vanilla "$root/f/install.R" "${optional[@]}"
else
    "${run[@]}" Rscript --vanilla "$root/f/install.R" "${optional[@]}"
fi
"${run[@]}" python -m pip check
if ((${#optional[@]})); then "${run[@]}" python "$root/f/check_offscreen.py"; fi
printf 'To use this environment for diet jobs:\nexport DIET_ENV_PREFIX=%q\n' "$prefix"
