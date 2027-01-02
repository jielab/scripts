#!/usr/bin/env bash
set -euo pipefail
umask 077
case ${1:-} in
    ""|-h|--help|help)
        cat <<'HELP'
Compare two GRCh38 PLINK 2 datasets by chromosome. Inputs are read-only.

Usage:
  ./compare.sh [--chr autosome,X,XY] [options]   (default module: impute)
  ./compare.sh impute|phase|pfile|sites [options]

Modules:
  impute        Compare 38/imp against 38/imp.LIFT (GT, dosage r, r2, MAE and RMSE).
  phase         Compare 38/hap against 38/hap.LIFT (GT and phase switches).
  sites         Count exact PVAR matches (CHR, POS, ID, REF, ALT). Local, no genotypes.
  pfile         Compare two explicit PFILE directories with the dosage metrics.

Options:
  --chr LIST                 Default autosome,X,XY. X is non-PAR, XY is PAR1+PAR2.
  --dir-a DIR --dir-b DIR    Candidate and reference. Tables use new and lift for A and B.
  --workers N                Processes per chromosome [HPC 16, local/phase 1].
  --memory-gb N --block-size N  LSF memory per chromosome [24 GiB] and sites per read [32].
  --dir-out DIR              Analysis root [ANALYSIS_ROOT/gen/compare/MODULE].
  --submit local|hpc         Run locally or submit one job per chromosome to LSF.
  --queue NAME               LSF queue [38].
  --plan-only                Prepare commands without submitting jobs.
  --qc-b DIR --ids CSV       sites only. Read B site QC and report selected IDs.
  --summary-only             Rebuild the summary from verified results.
  --strict                   Fail if any requested input is missing.
  --allow-swap               Align unique nonpalindromic SNV REF/ALT swaps.
  --force                    Recalculate completed comparisons.
  -h, --help                 Use MODULE -h for all options.

Main results:
  main/summary.tsv, main/maf.tsv and main/chrN/{summary.tsv,maf.tsv,variants.tsv.gz,samples.tsv.gz}.
  Samples are matched by IID. Site matching uses position and alleles.
  Neither input needs imputation job records, BCF or auxiliary tables.

Examples:
  cd /work/sph-huangj/scripts/gen
  ./compare.sh phase --chr 22 --submit local
  G=/work/sph-huangj/data/gen/ygb/38
  ./compare.sh sites --dir-a "$G/hap.1" --dir-b "$G/hap.2" --chr autosome,X,XY,Y,MT \
    --qc-b /work/sph-huangj/analysis/gen/phase.2 --ids rs429358,rs7412
  ./compare.sh impute --chr autosome,X,XY \
    --dir-a /work/sph-huangj/data/gen/ygb/38/imp \
    --dir-b /work/sph-huangj/data/gen/ygb/38/imp.LIFT \
    --submit hpc --queue 38 --workers 16 --strict
HELP
        exit 0 ;;
    --*) set -- impute "$@"; mode=impute ;;
    phase|impute|pfile|sites) mode=$1 ;;
    *) echo 'Expected impute, phase, pfile or sites. See ./compare.sh -h.' >&2; exit 2 ;;
esac
shift
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export WORKFLOW_NEEDS_R=0 PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME
lightweight=0
for arg in "$@"; do
    if [[ $arg == -h || $arg == --help ]]; then lightweight=1; fi
done
if [[ $mode == sites || $lightweight == 1 ]]; then
    for exe in "${YGB_CONCORDANCE_PYTHON:-}" "${PHASE_SOFTWARE:-${DIR_WORK:-/work/sph-huangj}/software/phase}/py/bin/python" "${IMP_ENV:-${DIR_WORK:-/work/sph-huangj}/.conda/envs/ygb-impute}/bin/python" "$(command -v python3 || :)"; do
        if [[ -x $exe ]] && "$exe" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
            exec "$exe" -Bu "$here/f/compare.py" "$mode" "$@"
        fi
    done
    echo 'This command requires Python 3.10 or newer.' >&2; exit 2
fi
source "$here/../0f/0os.sh"
py=${YGB_CONCORDANCE_PYTHON:-}
if [[ -z $py ]]; then
    for exe in "${PHASE_SOFTWARE:-$DIR_WORK/software/phase}/py/bin/python" \
        "${IMP_ENV:-$DIR_WORK/.conda/envs/ygb-impute}/bin/python" \
        "$SHARED_PYTHON" "$(command -v python3 || :)"; do
        if [[ -x $exe ]] && "$exe" -c 'import sys, numpy, pgenlib; sys.exit(sys.version_info < (3,10))' 2>/dev/null; then
            py=$exe
            break
        fi
    done
fi
[[ -x $py ]] || { echo 'Use ./install.sh phase or set YGB_CONCORDANCE_PYTHON to Python >=3.10 with numpy and pgenlib.' >&2; exit 2; }
exec "$py" -Bu "$here/f/compare.py" "$mode" "$@"
