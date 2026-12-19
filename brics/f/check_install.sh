#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Check the installed BRICS Python and R environments.

Usage (from scripts/):
  bash brics/f/check_install.sh

Environment:
  BRICS_PYTHON, BRICS_RSCRIPT
SCRIPT_HELP
    exit 0
fi
# Read-only check of the base BRICS recipe (optional PRSformer extras are separate).
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
python=${BRICS_PYTHON:-python3}
"$python" "$root/../0f/install_python.py" --check \
    'numpy>=1.26,<3' 'pandas>=2.2,<3' 'scipy>=1.13,<2' \
    'scikit-learn>=1.4,<2' 'h5py>=3.10' 'torch>=2.4' pyarrow \
    'joblib>=1.3' 'threadpoolctl>=3.2' 'pyyaml>=6' openpyxl \
    'matplotlib>=3.8' zstandard lightgbm 'pgenlib==0.95.2'
"$python" - <<'PY'
import sys
assert sys.version_info >= (3, 11)
import numpy, pandas, scipy, sklearn, h5py, torch, pyarrow, joblib
import threadpoolctl, yaml, openpyxl, matplotlib, zstandard, lightgbm, pgenlib
PY
command -v plink2 >/dev/null
command -v zstd >/dev/null
rscript=${BRICS_RSCRIPT:-$(dirname -- "${BASH_SOURCE[0]}")/rscript.sh}
case "$rscript" in
    */rscript.sh|*/0os.sh) rcmd=(bash -- "$rscript") ;;
    *) rcmd=("$rscript") ;;
esac
"${rcmd[@]}" --vanilla -e 'stopifnot(getRversion() >= "4.3", getRversion() < "5"); for(p in c("data.table","ggplot2","openxlsx","patchwork","MASS","glmnet","jsonlite")) stopifnot(requireNamespace(p,quietly=TRUE))'
echo 'BRICS base runtime PASS'
