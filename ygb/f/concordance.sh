#!/usr/bin/env bash
# Standalone read-only comparison. No linkage to the imputation worker snapshot.
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
mode=$1
shift
export WORKFLOW_NEEDS_R=0 PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
for arg in "$@"; do
    if [[ $arg == -h || $arg == --help ]]; then
        # Help needs modern Python but no genotype libraries or runtime setup.
        for exe in "${YGB_CONCORDANCE_PYTHON:-}" "${PHASE_SOFTWARE:-${DIR_WORK:-/work/sph-huangj}/software/phase}/py/bin/python" "${IMP_ENV:-${DIR_WORK:-/work/sph-huangj}/.conda/envs/ygb-impute}/bin/python" "$(command -v python3 || :)"; do
            if [[ -x $exe ]] && "$exe" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
                exec "$exe" -Bu "$here/concordance.py" "$mode" -h
            fi
        done
        echo 'Concordance help requires Python 3.10 or newer.' >&2
        exit 2
    fi
done
source "$here/../../0f/0os.sh"
py=${YGB_CONCORDANCE_PYTHON:-}
if [[ -z $py ]]; then
    for exe in "${PHASE_SOFTWARE:-$DIR_WORK/software/phase}/py/bin/python" \
        "${IMP_ENV:-$DIR_WORK/.conda/envs/ygb-impute}/bin/python" \
        "$SHARED_PYTHON" "$(command -v python3 || :)"; do
        if [[ -x $exe ]] && "$exe" -c 'import sys, numpy, pgenlib; sys.exit(sys.version_info<(3,10))' 2>/dev/null; then
            py=$exe
            break
        fi
    done
fi
[[ -x $py ]] || { echo 'Use the Python installed by ./install.sh phase or set YGB_CONCORDANCE_PYTHON (Python >=3.10, numpy, pgenlib).' >&2; exit 2; }
exec "$py" -Bu "$here/concordance.py" "$mode" "$@"
