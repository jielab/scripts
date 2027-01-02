#!/usr/bin/env bash
set -euo pipefail
umask 077
case ${1:-} in
    ""|-h|--help|help)
        cat <<'HELP'
Compare two GRCh38 PLINK 2 datasets by chromosome. Inputs are read-only.

Usage:
  ./compare.sh --chr autosome,X,XY [--plan-only]
    LSF per chromosome, imp (new) vs imp.2 (lift), analysis/gen/compare/chr*.*
  ./compare.sh run|impute|phase|pfile|sites [options]

Modules:
  run, impute   Compare 38/imp against 38/imp.LIFT (GT, dosage r, r2, MAE and RMSE).
  phase         Compare 38/hap against 38/hap.LIFT (GT and phase switches).
  sites         Count exact PVAR matches (CHR, POS, ID, REF, ALT). Local, no genotypes.
  pfile         Compare two explicit PFILE directories with the dosage metrics.

Options:
  --chr LIST                 Default autosome,X,XY. X is non-PAR, XY is PAR1+PAR2.
  --dir-a DIR --dir-b DIR    Candidate and reference. Tables use new and lift for A and B.
  --dir-in DIR --dir-lift DIR  Equivalent input names.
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
  ./compare.sh impute --chr autosome,X,XY --submit hpc --queue 38
  ./compare.sh phase --chr 22 --submit local
  G=/work/sph-huangj/data/gen/ygb/38
  ./compare.sh sites --dir-a "$G/hap.1" --dir-b "$G/hap.2" --chr autosome,X,XY,Y,MT \
    --qc-b /work/sph-huangj/analysis/gen/phase.2 --ids rs429358,rs7412
  ./compare.sh pfile --chr 22 --dir-a "$G/imp" --dir-b "$G/imp.LIFT" \
    --dir-out /work/sph-huangj/analysis/gen/compare/chr22 --plan-only
HELP
        exit 0 ;;
    --chr)
        [[ $# == 2 || ( $# == 3 && $3 == --plan-only ) ]] || {
            echo 'Usage: compare.sh --chr LIST [--plan-only]' >&2; exit 2
        }
        base=/work/sph-huangj
        data=$base/data/gen/ygb/38
        out=$base/analysis/gen/compare
        # Reuse the PFILE input checks, resource requests and worker manifests.
        report=$(bash "${BASH_SOURCE[0]}" pfile --chr "$2" --strict --force \
            --dir-a "$data/imp" --dir-b "$data/imp.2" --dir-out "$out" \
            --submit hpc --plan-only)
        echo "$report"
        plan=${report##*Plan: }
        [[ $plan == "$out"/jobs/*/plan.json && -f $plan ]] || exit 1
        jobs=${plan%/*}
        for cmd in "$jobs"/chr*.cmd; do
            name=${cmd##*/}
            name=${name%.cmd}
            [[ $name =~ ^chr([1-9]|1[0-9]|2[0-2]|X|XY)$ ]] || exit 1
            grep -q '^exec .* worker ' "$cmd"
            sed -i -e "s|^#BSUB -oo .*|#BSUB -oo \"$out/$name.%J.log\"|" \
                -e "s|^#BSUB -eo .*|#BSUB -eo \"$out/$name.%J.err\"|" \
                -e 's/^exec //' "$cmd"
            printf 'cd %q\nname=%q\n' "$out" "$name" >> "$cmd"
            cat >> "$cmd" <<'WORKER'
for suffix in summary.tsv maf.tsv variants.tsv.gz samples.tsv.gz qc.json; do
    src="main/$name/$suffix"
    dst="$name.$suffix"
    if [[ ! $src -ef $dst ]]; then
        ln "$src" "$dst.$LSB_JOBID.tmp"
        mv -Tf "$dst.$LSB_JOBID.tmp" "$dst"
    fi
done
WORKER
            bash -n "$cmd"
        done
        if [[ ${3:-} == --plan-only ]]; then exit 0; fi
        for cmd in "$jobs"/chr*.cmd; do
            echo "Submitting ${cmd##*/}"
            bsub < "$cmd" | tee -a "$jobs/submitted.log"
        done
        exit 0 ;;
    run) mode=impute ;;
    phase|impute|pfile|sites) mode=$1 ;;
    *) echo 'Expected run, impute, phase, pfile or sites. See ./compare.sh -h.' >&2; exit 2 ;;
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
