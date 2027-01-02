#!/usr/bin/env bash
# Independent positive controls for the ancient allele3 analyses.
set -eo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
help_text() {
cat <<'EOF'
Usage   ./0.replicate.sh run|reich|willerslev|sds|check [options]
  run            All three studies. Ancient inputs are read once.
  reich          Akbari 2026 Fig. 3, 479 lead trajectories and X/LD checks.
  willerslev     Barrie and Irving-Pease 2024. MS, LCT, FADS and optional ARS.
  sds            Field 2016 Fig. 1 simulation + Fig. 3 if UK10K scores exist.
  check          Report paths without submitting or reading big genotype files.

  --submit auto|local|hpc   --queue 38   --cores 4   --wait TRUE|FALSE
  --python PATH             Scientific Python from the allele3 environment
  --out DIR                 Default ${ANALYSIS_ROOT}/allele5/0.replicate
  --ancient-dir DIR         Default ${DIR_GEN}/ancient
  --pgen-prefix PREFIX      Default 38/ancient within the ancient directory
  --metadata TSV            PCA metadata. Nature.xlsx is a fallback.
  --hq FILE                 HighQualityVariants.tsv
  --selection FILE          Selection_Summary_Statistics_01OCT2025.tsv.gz
  --source-data DIR         Reaudit archived Source_Data CSV counts, no PGEN
  --ars FILE                Optional 2024 ancestry, phenotype, mean, std CSV
  --sds-file FILE           Official 7-column UK10K .tab.gz, TSV or ZIP
  --plan-only               Equivalent to check
  -h | --help               Help only. No download, installation or job.

Examples
  ./0.replicate.sh check
  ./0.replicate.sh run
  ./0.replicate.sh sds --sds-file /path/SDS_UK10K_n3195_release_Sep_19_2016.tab.gz
  ./0.replicate.sh run --source-data /path/Source_Data --submit local
EOF
}
case ${1:-} in
    ''|-h|--help|help) help_text; exit 0 ;;
    run|reich|willerslev|sds|check) module=$1; shift ;;
    *) help_text >&2; exit 2 ;;
esac
submit=auto; queue=38; cores=4; wait_job=FALSE; py=; out=; opts=()
while (($#)); do
    case "$1" in
        -h|--help) help_text; exit 0 ;;
        --plan-only) module=check; shift; continue ;;
        --*=*) arg=$1; shift; set -- "${arg%%=*}" "${arg#*=}" "$@" ;;
    esac
    [[ $# -ge 2 && -n $2 ]] || { echo "Missing value for $1" >&2; exit 2; }
    case "$1" in
        --submit) submit=$2 ;;
        --queue) queue=$2 ;;
        --cores) cores=$2 ;;
        --wait) wait_job=${2^^} ;;
        --python) py=$2 ;;
        --out|--dir-out) out=$(realpath -m -- "$2") ;;
        --ancient-dir|--pgen-prefix|--metadata|--hq|--selection|--source-data|--ars|--sds-file)
            opts+=("$1" "$(realpath -ms -- "$2")") ;;
        *) echo "Unknown option $1" >&2; exit 2 ;;
    esac
    shift 2
done
[[ $cores =~ ^[1-9][0-9]*$ && $wait_job =~ ^(TRUE|FALSE)$ ]] || exit 2
# Do not dereference the GRCh38 PGEN symlink to its GRCh37 backing file.
export ALLELE_JOB_QUEUE=$queue
export WORKFLOW_NEEDS_R=0
if [[ -n $py ]]; then export PYTHON_BIN=$(command -v -- "$py"); fi
source "${ALLELE_OS_CONFIG:-$here/../0f/0os.sh}"
set -a
source "${ALLELE_CONFIG:-$here/allele3.env}"
set +a
set -u
out=${out:-"$ANALYSIS_ROOT/allele5/0.replicate"}
py=${py:-${ALLELE_PYTHON:-python3}}
if [[ $module == check && ! -x $py ]] && ! command -v "$py" >/dev/null; then py=python3; fi
py=$(command -v -- "$py") || { echo "Specify --python /path/to/python" >&2; exit 2; }
export OMP_NUM_THREADS="$cores" OPENBLAS_NUM_THREADS="$cores" MKL_NUM_THREADS="$cores"
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
cmd=("$py" "$here/f/replicate.py" "$module" --out "$out" "${opts[@]}")
if [[ $module == check || $submit == local || -n ${LSB_JOBID:-} ]]; then exec "${cmd[@]}"; fi
command -v bsub >/dev/null || { echo 'bsub unavailable. Load LSF or specify --submit local.' >&2; exit 2; }
mkdir -p "$out/logs"
bsub_args=(-q "$queue" -n "$cores" -R 'span[hosts=1]' -J "allele3.rep"
           -o "$out/logs/$module.%J.out" -e "$out/logs/$module.%J.err")
if [[ $wait_job == TRUE ]]; then bsub_args+=(-K); fi
printf -v job 'exec %q ' "${cmd[0]}"
printf -v rest '%q ' "${cmd[@]:1}"
printf 'Output    %s\n' "$out"
exec bsub "${bsub_args[@]}" <<< "#!/bin/bash
$job$rest"
