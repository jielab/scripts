#!/usr/bin/env bash
# YGB GRCh38 | POE stage 3. gen/impute.sh owns preparation, arrays, merge and release.
set -euo pipefail
umask 077

usage() {
    cat <<'HELP'
POE | 3. Imputation | YGB GRCh38
  ./3.impute.sh                         Show this page without submitting
  ./3.impute.sh -h                      Show this page
  ./3.impute.sh run                     Submit all 22 autosomes, X and XY to LSF
  ./3.impute.sh status                  Read-only status for the same 24 outputs
  ./3.impute.sh run --chr X,XY          Only X (non-PAR) and XY (PAR1 + PAR2)
  ./3.impute.sh run --chr autosome      Only the 22 autosomes
  ./3.impute.sh run --chr table1        Only the 10 Nature Table 1 chromosomes
  ./3.impute.sh status --chr 1-3,11     Check a subset

  --chr LIST        Default autosome,X,XY. table1 = 3,4,5,6,7,11,14,15,16,20
  --dir-in DIR      /work/sph-huangj/data/gen/ygb/38/hap.poe
  --dir-out DIR     /work/sph-huangj/data/gen/ygb/38/imp.poe
  --dir-work DIR    /work/sph-huangj/analysis/poe/3.impute

Run options
  --queue NAME      LSF queue [38]
  --threads N       Cores per task [24]
  --batch N         Samples per batch per chromosome [100000]
  --memory-gb N     Optional LSF memory reservation
  --hours N         Optional LSF wall time
  --submit MODE     hpc (default) or local (execute on this host)

Wait for hap.poe/READY.json from ./2.phase.sh run. Only run starts computation.
All 24 PFILEs come directly from hap.poe. If only autosomes are present,
use ./2.phase.sh run to add X and XY. Check poe/sex.qc.tsv before imputation.
Typed-site inheritance is not extrapolated to imputed variants. This panel
does not include non-PAR Y or MT.
X uses male haploid and female diploid batches. Both XY segments are diploid.
gen/impute.sh handles preparation, sample arrays, merge and --check-hds.
Repeat run with the same paths to retry. Keep runtime until all jobs finish.
Permanent output: chrN.{pgen,pvar,psam}, qc/RELEASE.json and qc/chrN/ with
config.json, qc.json, audit.json, batches.tsv, preparation and batch QC and
READY.json. See qc/chrXY/PAR1/ and PAR2/ for the two separate PAR reports.
Run ./poe.sh run separately for autosomal POE association.
HELP
}

fail() { printf '[3.impute] %s\n' "$*" >&2; exit 2; }
case ${1:-} in
    ''|-h|--help|help) usage; exit 0 ;;
    run|status) action=$1; shift ;;
    *) fail "Use ./3.impute.sh -h, run or status" ;;
esac
for arg in "$@"; do
    case $arg in -h|--help) usage; exit 0 ;; esac
done
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$here/f/env.sh"
gen=$DIR_GEN/ygb/38
src=$gen/hap.poe
out=$gen/imp.poe
work=$DIR_ANALYSIS/poe/3.impute
chrom=autosome,X,XY
queue=38
threads=24
batch=100000
submit=hpc
resources=()
while (( $# )); do
    [[ $# -ge 2 && -n ${2:-} && $2 != -* ]] || fail "Missing value for $1"
    case $1 in
        --chr) chrom=$2 ;;
        --dir-in) src=$2 ;;
        --dir-out) out=$2 ;;
        --dir-work) work=$2 ;;
        --queue|--threads|--cores|--batch|--memory-gb|--hours|--submit)
            [[ $action == run ]] || fail "$1 is a run option"
            case $1 in
                --queue) queue=$2 ;;
                --threads|--cores) threads=$2 ;;
                --batch) batch=$2 ;;
                --submit) submit=$2 ;;
                *) resources+=("$1" "$2") ;;
            esac ;;
        *) fail "Unknown option $1" ;;
    esac
    shift 2
done
[[ $chrom != table1 ]] || chrom=3,4,5,6,7,11,14,15,16,20
# gen validates numeric ranges and duplicate chromosomes. Y and MT must not be skipped silently.
token='(autosome|X|XY|[0-9]+(-[0-9]+)?)'
[[ $chrom =~ ^$token(,$token)*$ ]] || fail "Use autosome,X,XY or a subset. The panel excludes Y non-PAR and MT."
args=("$action" --chr "$chrom" --dir-in "$src" --dir-out "$out" --dir-work "$work" --poe-release)
if [[ $action == run ]]; then
    args+=(--check-hds --queue "$queue" --threads "$threads" --batch "$batch" --submit "$submit")
    if (( ${#resources[@]} )); then args+=("${resources[@]}"); fi
fi
exec bash "$here/../gen/impute.sh" "${args[@]}"
