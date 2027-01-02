#!/usr/bin/env bash
set -eo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
help_three() {
cat <<'EOF'
allele3  |  GRCh38   •   fixed non-reference ranks by modern frequency
  ./allele3.sh run                H1 antiquity and rebound, H2 affinity, H3 genomic context
  ./allele3.sh check              Read-only check of inputs, scan receipts and shard sizes
  ./allele3.sh archive --source-data DIR   Reanalyse paper/Source_Data CSVs only
  ./allele3.paper.sh run          Figures, TSVs, Source_Data and Results.md
  ./allele3.paper.sh run --source-data DIR  Regenerate from prior paper exports
  ./2.herv_scan.sh stability      Retention classes with coverage eligibility
  ./3.allele3_scan.sh catalogues  Check both ranked input archives
  ./4.avi_scan.sh scores --targets FILE   Get base-specific Atlas scores for chrom,pos TSV
  ./allele3.sh legacy run         Optional earlier supplementary analyses
  ./allele3.sh legacy -h          Original module listing
  ./0.replicate.sh run            Paper controls under analysis/allele3/0.replicate

Options
Durable GRCh38 stores: data/annot/allele3/38/{2.herv_scan,3.allele3_scan,4.avi_scan}.
Keep the whole directory. Rebuilding analysis/allele3 does not require a new scan.
  --analysis-root DIR             Default analysis/allele3
  --out DIR                       Default main/three/results or paper
  --results DIR                   Input to the paper command
  --scan-root DIR --herv-root DIR --atlas DIR
  --ancient required|auto|off      Default required, H2/H3 only with off
  --profiles TSV --feature-schema TSV   Optional signed four-base molecular tracks
  --exclude-bed FILE              Additional GRCh38 BED0 mask, repeatable
  --chroms autosome|1,2,...       Partial runs get separate output directories
  --cores N --queue 38 --wait TRUE|FALSE --submit auto|local|hpc
  --replace TRUE|FALSE --python PATH --plan-only
HPC run submits allele3.prepare, allele3.chr1 through allele3.chr22, then allele3.merge.
--cores sets preparation/merge slots (4) and local parallelism. A scan uses one slot.
--plan-only previews the graph. --wait TRUE waits for the checked merge before returning.
EOF
}
if [[ $# == 0 ]]; then help_three; exit 0; fi
action=$1;shift
submit=auto;queue=${ALLELE_JOB_QUEUE:-38};waitjob=FALSE;cores=4;py=;plan=0;args=()
if [[ $action == paper || $action == check || $action == archive ]]; then cores=1; fi
while (($#));do
    if [[ $1 == --*=* ]];then arg=$1;shift;set -- "${arg%%=*}" "${arg#*=}" "$@";fi
    case "$1" in
        help|-h|--help|--help-full) help_three; exit 0 ;;
        --submit) submit=${2:?};shift 2 ;;
        --cores|--jobs) cores=${2:?};shift 2 ;;
        --queue) queue=${2:?};shift 2 ;;
        --wait) waitjob=${2^^};shift 2 ;;
        --python) py=${2:?};shift 2 ;;
        --dry-run|--plan-only) plan=1;args+=(--plan-only);shift ;;
        --source-data) if [[ $action == run ]];then action=archive;fi; args+=("$1" "${2:?}");shift 2 ;;
        --analysis-root) export ALLELE_ANALYSIS_ROOT=$(realpath -m -- "${2:?}");args+=("$1" "$ALLELE_ANALYSIS_ROOT");shift 2 ;;
        --out|--dir-out) args+=(--out "${2:?}");shift 2 ;;
        *) args+=("$1");shift ;;
    esac
done
[[ $cores =~ ^[1-9][0-9]*$ && $waitjob =~ ^(TRUE|FALSE)$ ]] || { echo 'Check --cores / --wait' >&2;exit 2; }
export WORKFLOW_NEEDS_R=0
if [[ -n $py ]]; then export PYTHON_BIN=$(command -v -- "$py"); fi
source "${ALLELE_OS_CONFIG:-$root/../0f/0os.sh}"
set -a
source "${ALLELE_CONFIG:-$root/allele3.env}"
set +a
set -u
py=${py:-${ALLELE_PYTHON:-python3}}
if [[ $action == check || $plan == 1 ]] && ! command -v "$py" >/dev/null; then py=python3; fi
py=$(command -v -- "$py") || { echo 'Use --python for the scientific interpreter.' >&2;exit 2; }
cmd=("$py" -u "$root/f/three.py" "$action" --cores "$cores" "${args[@]}")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
if [[ $action == run && $submit == hpc && -z ${LSB_JOBID:-} ]]; then
    exec "${cmd[@]}" --lsf --queue "$queue" --wait "$waitjob"
fi
if [[ $plan == 1 || $action == check || $submit == local || -n ${LSB_JOBID:-} ]]; then exec "${cmd[@]}";fi
command -v bsub >/dev/null || { echo 'Load LSF or use --submit local.' >&2;exit 2; }
log="$ALLELE_ANALYSIS_ROOT/jobs/three/logs"
mkdir -p "$log"
jobname="allele3.$action"
opt=(-J "$jobname" -q "$queue" -n "$cores" -R 'span[hosts=1]' -oo "$log/$action.%J.log" -eo "$log/$action.%J.err")
if [[ $waitjob == TRUE ]];then opt+=(-K);fi
{
    printf '#!/usr/bin/env bash\nset -euo pipefail\ncd -- %q\n' "$PWD"
    for k in ${!ALLELE_@} ${!PCA3D_@} DIR_GEN DIR_WORK DIR_ANNOT DIR_FILES ANALYSIS_ROOT OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS PYTHONDONTWRITEBYTECODE MPLBACKEND;do
        if [[ -v $k ]];then printf 'export %s=%q\n' "$k" "${!k}";fi
    done
    printf 'exec ';printf '%q ' "${cmd[@]}";printf '\n'
} | bsub "${opt[@]}"
