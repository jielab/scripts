#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
ALLELE3 | Publication tables and figures

Usage:
  ./allele3.paper.sh run|each|ng [options]

Modules:
  run | each,ng              Collect the evidence, then build the manuscript outputs.
  each                       Collect source tables and overview figures in paper/main.
  ng                         Build Figures 1–5, supplements and source tables in paper/ng.
                             Accepts an existing, complete paper/main archive.

Options:
  --analysis-root DIR        ALLELE3 analysis root.
  --out DIR                  Paper output directory [<analysis-root>/paper].
  --result-root DIR          Directory containing the completed scientific modules.
  --cross-cohort-root DIR    Cross-cohort population folders [main/cross_cohort].
  --scan-root DIR            Scan results containing gnomad/ and allofus/.
  --avi-root DIR             AVI scan results.
  --herv-root DIR            Completed 1KG HERV scan or archive.
  --pca-root DIR             Permanent PCA results.
  --targets CSV              Target catalogs [gnomad,allofus]. Alias: --target.
  --grch 38                  Reference genome build.
  --near BP,BP               Inner and outer limits of the near band [0,1000].
  --far BP,BP                Inner and outer limits of the far band [100000,1000000].
  --bootstrap N              Chromosome bootstrap draws for T4 [1000].
  --seed N                   Bootstrap seed [20261115].
  --python FILE              Scientific Python interpreter.
  --submit auto|local|hpc    Execution environment [auto].
  --cores N                  CPU slots [1].
  --queue NAME               LSF queue.
  --wait TRUE|FALSE          Wait for the submitted job [FALSE].
  --plan-only                Write the command and stop before execution.
  -h, --help                 Show this help.

Examples:
  ./allele3.paper.sh run --plan-only
  ./allele3.paper.sh each
  ./allele3.paper.sh ng
HELP
}
action=${1:-help}
case $action in
    help|-h|--help) usage; exit 0 ;;
    run|each,ng|report|paper) action=run; shift ;;
    each|ng) shift ;;
    *) printf 'Unknown command: %s\n' "$action" >&2; exit 2 ;;
esac
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
args=()
mode=${submit:-${SUBMIT:-auto}}; plan=0; slots=1; wait_for_job=FALSE; queue_name=; output=; python_bin=
while (($#)); do
    if [[ $1 == --*=* ]]; then option=$1; shift; set -- "${option%%=*}" "${option#*=}" "$@"; fi
    case $1 in
        --help|-h|--help-full) usage; exit 0 ;;
        --plan-only) plan=1; shift; continue ;;
        --submit|--python|--cores|--target|--queue|--wait|--analysis-root|--out|--result-root|--cross-cohort-root|--pca-root|--avi-root|--herv-root|--scan-root|--near|--far|--targets|--seed|--grch|--bootstrap)
            [[ $# -ge 2 && -n $2 && $2 != --* ]] || { echo "Missing value for $1" >&2; exit 2; } ;;
        *) echo "Unknown option: $1" >&2; exit 2 ;;
    esac
    case $1 in
        --cores)
            [[ $2 =~ ^[1-9][0-9]{0,3}$ ]] || { echo "$1 needs a positive integer" >&2; exit 2; }
            slots=$2 ;;
        --target) args+=(--targets "$2") ;;
        --submit) mode=$2 ;;
        --python) python_bin=$2 ;;
        --queue) queue_name=$2 ;;
        --wait) wait_for_job=${2^^} ;;
        --analysis-root) export ALLELE_ANALYSIS_ROOT="$(realpath -m -- "$2")" ;;
        --out) output=$(realpath -m -- "$2") ;;
        *) args+=("$1" "$2") ;;
    esac
    shift 2
done
[[ $wait_for_job == TRUE || $wait_for_job == FALSE ]] || { echo '--wait takes TRUE or FALSE' >&2; exit 2; }
export submit="$mode"
source "$root/../0f/0os.sh"
set -a
source "${ALLELE_CONFIG:-$root/allele3.env}"
set +a
project=$(realpath -m -- "$ALLELE_ANALYSIS_ROOT")
output=${output:-"$project/paper"}
if [[ $submit == hpc ]]; then
    python_bin=$("${ALLELE_PLANNER_PYTHON:-$SHARED_PYTHON}" "$root/f/scientific_python.py" "$python_bin")
else
    python_bin=${python_bin:-${ALLELE_PYTHON:-}}
    if [[ -z $python_bin ]]; then
        for candidate in "${CONDA_PREFIX:-/nonexistent}/bin/python" "$DIR_WORK/.conda/envs/allele3-evolution/bin/python" "$DIR_HOME/anaconda3/envs/allele3-evolution/bin/python"; do
            if [[ -x $candidate && ( $candidate != "${CONDA_PREFIX:-}/bin/python" || ${CONDA_DEFAULT_ENV:-} != base ) ]]; then python_bin=$candidate; break; fi
        done
    fi
    python_bin=$(command -v "${python_bin:-python3}")
fi
[[ $output == "$project/paper" ]] || { echo "Expected paper output $project/paper" >&2; exit 2; }
case "$project/" in "$output/"*) echo 'Choose a dedicated manuscript output directory' >&2; exit 2 ;; esac
[[ $output != "$project/main" ]] || { echo 'main/ contains scientific products' >&2; exit 2; }
mkdir -p -- "$output"/{logs,jobs,qc,tmp}
job=$(mktemp "$output/tmp/command-XXXXXXXX")
trap 'rm -f -- "$job"' EXIT
{
    printf '#!/usr/bin/env bash\nset -euo pipefail\ncd -- %q\n' "$PWD"
    printf 'export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=%q\n' "$output/tmp/matplotlib"
    printf 'exec %q ' "$python_bin"
    printf '%q ' "$root/f/paper_workflow.py" "$action" --analysis-root "$project" --out "$output" "${args[@]}"
    printf '\n'
} > "$job"
record=$(mktemp "$output/jobs/.command-XXXXXXXX")
cp -- "$job" "$record"
mv -f -- "$record" "$output/jobs/paper.cmd"
echo "$output/jobs/paper.cmd"
if ((plan)); then cat -- "$job"; exit 0; fi
if [[ $submit == hpc && -z ${LSB_JOBID:-} ]]; then
    queue_name=${queue_name:-${ALLELE_JOB_QUEUE:-}}
    options=(-J "allele3.paper" -n "$slots" -oo "$output/logs/paper.%J.log" -eo "$output/logs/paper.%J.err")
    [[ -z $queue_name ]] || options+=(-q "$queue_name")
    [[ $wait_for_job != TRUE ]] || options+=(-K)
    bsub "${options[@]}" < "$job"
else
    bash "$job" 2>&1 | tee -a "$output/logs/paper.log"
fi
