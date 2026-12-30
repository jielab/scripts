#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export PYTHONDONTWRITEBYTECODE=1
if (( $# == 0 )) || [[ $1 == -h || $1 == --help ]]; then
  cat <<'HELP'
YGB | Fusco et al., Nature Genetics (2026) | Fig2–6 and source workbooks
  ./1.pQTL.sh plot                             Refresh figures from workbooks, no RDS
  ./1.pQTL.sh r2 --primary cojo                R2 from local protein PGS only
  ./1.pQTL.sh r2 --primary cojo --protein ABO  Subset_R2.xlsx for one protein
  ./1.pQTL.sh run --primary cojo               R2 and Fig2–6, LSF queue 38, 24 cores
  ./1.pQTL.sh run --primary cojo --plan-only   Show inputs, endpoints and job
  ./1.pQTL.sh check --primary cojo             Inspect local paths and dependencies
  ./1.pQTL.sh run -h                           Show all options
  --primary auto|cojo|OmicsPred|OOF           Default: cojo
  --submit auto|local|hpc                     Default: auto
Results: DIR_ANALYSIS/le8/1.pQTL/     Inputs: DIR_GWAS/prot/pQTL/ or --inputs
COJO: DIR_GWAS/prot/common/ABO/pgs/cojo/ABO.cojo.pgs.gz
CSx:  DIR_GWAS/main/common/ad/pgs/csx/ad.csx.pgs.gz
An endpoint CSx score cannot substitute for a protein pPGS. See README.md.
HELP
  exit
fi
[[ $1 == run || $1 == r2 || $1 == plot || $1 == check ]] || { echo "Specify plot, r2, run, check or -h" >&2; exit 2; }
args=("$@")
export submit=auto
while (( $# )); do
  case "$1" in
    --submit) export submit="${2:?}"; shift ;;
    --submit=*) export submit="${1#*=}" ;;
    --plan-only|-h|--help|check|plot) export WORKFLOW_NEEDS_R=0 PYTHON_BIN="$(command -v python3)" ;;
  esac
  shift
done
source "$here/../0f/0os.sh"
py=${LE8_PYTHON:-${PYTHON_BIN:-python3}}
if [[ $py == */* && ! -x $py ]]; then py=${PYTHON_BIN:-python3}; fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "$py" "$here/f/pqtl.py" "${args[@]}"
