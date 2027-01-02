#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Configure allele3 runtime limits, tools and worker logging.

Usage (from scripts/):
  source allele3/f/0.run.sh

Functions:
  fail, need_value, positive_integer, verify_limits, launch_workflow, workflow_python,
  workflow_launch

Environment:
  WORKFLOW_NAME, ALLELE_EXECUTION_ARGS, ALLELE_CONFIG, ALLELE_ANALYSIS_ROOT, ANALYSIS_ROOT,
  WORKFLOW_LOG_DIR, WORKFLOW_CONSOLE, ALLELE_BATCH_WORKER, ALLELE_ALLOCATED_CORES, DIR_WORK
SCRIPT_HELP
    exit 0
fi
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    case ${1:-} in
        -h|--help|help)
            cat <<'ALLELE_HELP'
source ./0.run.sh  # 内部函数库，由所属入口加载
# 无独立分析模块；请通过所属项目的主 .sh 选择模块
# 参数和环境变量沿用调用方；不要作为全流程提交

内部共享函数库，不是独立分析命令。
由顶层入口 source，定义运行、日志和资源限制。
运行分析：bash /work/sph-huangj/scripts/allele3/allele3.sh -h
ALLELE_HELP
            exit 0 ;;
    esac
fi
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    echo 'This file is a sourced library. Use a root workflow .sh; see -h.' >&2
    exit 2
fi
# Shared process-tree limits and logging for the three root entry points.

fail() { printf '%s: %s\n' "${WORKFLOW_NAME:-allele3}" "$*" >&2; exit 2; }
# Scheduler/path bootstrap. No genomic file is opened on a submission host.

allele_split_runtime() {
    export WORKFLOW_NEEDS_R=0
    unset WORKFLOW_JOB_NAME
    source "$ROOT/../0f/workflow_env.sh"
    workflow_select_submit "$@" || return
    source "${ALLELE_OS_CONFIG:-$ROOT/../0f/0os.sh}" || return
    source "$ROOT/../0f/local_runtime.sh"
    if [[ -z ${ALLELE_PYTHON:-} ]]; then
        ALLELE_PYTHON=$(workflow_local_runtime allele3-evolution python3 python3)
    fi
    local executable
    executable=$(command -v -- "$ALLELE_PYTHON") || { echo "Python not found: $ALLELE_PYTHON" >&2; return 2; }
    export PATH="$(dirname -- "$executable"):$DIR_SOFTWARE/bin:$PATH"
}

allele_execution_init() {
    export WORKFLOW_NEEDS_R=0
    unset WORKFLOW_JOB_NAME
    local os_config=${ALLELE_OS_CONFIG:-$ROOT/../0f/0os.sh} arg
    local help=0
    for arg in "$@"; do
        case "$arg" in -h|--help|help|--help-full|--version) help=1 ;; esac
    done
    if [[ ! -f $os_config ]]; then
        if ((help)); then ALLELE_EXECUTION_ARGS=("$@"); return 0; fi
        fail "Shared OS configuration missing: $os_config. Install beside scripts/0f/0os.sh, or set ALLELE_OS_CONFIG."
    fi
    local -a expanded=()
    for arg in "$@"; do
        if [[ $arg == --*=* ]]; then expanded+=("${arg%%=*}" "${arg#*=}"); else expanded+=("$arg"); fi
    done
    # Resolve the machine before sourcing the shared path table.
    source "$ROOT/../0f/workflow_env.sh"
    workflow_select_submit "${expanded[@]}" || return
    # The shared file owns the OS roots. No separate OS table is maintained.
    source "$os_config"
    workflow_args "${expanded[@]}"
    set -- "${WORKFLOW_ARGS[@]}"
    export ALLELE_REPLACE=${ALLELE_REPLACE:-FALSE}
    ALLELE_EXECUTION_ARGS=()
    while (($#)); do
        case "$1" in
            --mane-gtf)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "$1 requires a GRCh38 GENCODE GTF"
                if [[ $2 == /* ]]; then export ALLELE_MANE_GTF=$2; else export ALLELE_MANE_GTF=$PWD/$2; fi
                shift 2 ;;
            --confirm-vcf)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "$1 requires an indexed GRCh38 genotype VCF/BCF or chromosome pattern"
                if [[ $2 == /* ]]; then export ALLELE_CONFIRM_VCF_PATTERN=$2; else export ALLELE_CONFIRM_VCF_PATTERN=$PWD/$2; fi
                shift 2 ;;
            --dir-out-allele3_scan|--dir-out-gnomad_detailed|--dir-out-avi_scan|--dir-out-herv_scan)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "$1 requires a directory"
                local product_dir=$2
                [[ $product_dir == /* ]] || product_dir=$PWD/$product_dir
                case "$1" in
                    --dir-out-allele3_scan) export ALLELE_SUMMARY_STORE=$product_dir ;;
                    --dir-out-gnomad_detailed) export ALLELE_SCAN_STORE=$product_dir ;;
                    --dir-out-avi_scan) export ALLELE_AVI_STORE=$product_dir ;;
                    --dir-out-herv_scan) export ALLELE_HERV_ARCHIVE=$product_dir ALLELE_HERV_SCAN_STORE=$product_dir ;;
                esac
                shift 2 ;;
            --cores)
                case "${0##*/}" in
                    allele3.sh|allele3.paper.sh|3.allele3_scan.sh) shift 2 ;;
                    *) ALLELE_EXECUTION_ARGS+=("$1" "$2"); shift 2 ;;
                esac ;;
            --grch)
                [[ $# -ge 2 && $2 == 38 ]] || fail '--grch requires 38 for this workflow'
                export ALLELE_GRCH=38; shift 2 ;;
            --replace)
                [[ $# -ge 2 && ( $2 == TRUE || $2 == FALSE ) ]] || fail '--replace requires TRUE or FALSE'
                export ALLELE_REPLACE=$2; shift 2 ;;
            --write-cmd) export ALLELE_WRITE_CMD=1; shift ;;
            --retry-failed|--dry-run|--preflight)
                fail "$1 was removed; use --plan-only to inspect or rerun with --replace FALSE" ;;
            --queue|--job-cores|--job-memory-gb|--job-hours|--max-running|--job-dir|--lsf-memory-scope)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "$1 requires a value"
                case "$1" in
                    --queue) export ALLELE_JOB_QUEUE=$2 ;;
                    --job-cores) export ALLELE_JOB_CORES=$2 ;;
                    --job-memory-gb) export ALLELE_JOB_MEMORY_GIB=$2 ;;
                    --job-hours) export ALLELE_JOB_HOURS=$2 ;;
                    --max-running) export ALLELE_MAX_RUNNING=$2 ;;
                    --job-dir) export ALLELE_JOB_DIR=$2 ;;
                    --lsf-memory-scope) export ALLELE_LSF_MEMORY_SCOPE=$2 ;;
                esac
                shift 2 ;;
            *) ALLELE_EXECUTION_ARGS+=("$1"); shift ;;
        esac
    done
    export ALLELE_GRCH=${ALLELE_GRCH:-38}
    [[ $ALLELE_GRCH == 38 ]] || fail 'ALLELE_GRCH must be 38'
    if [[ ${ALLELE_BATCH_WORKER:-0} != 1 ]]; then
        export ALLELE_ANALYSIS_ROOT=${ALLELE_ANALYSIS_ROOT:-${ANALYSIS_ROOT}/allele3}
        case "$ALLELE_ANALYSIS_ROOT" in
            */37|*/37/*) fail 'Analysis root conflicts with --grch 38' ;;
            *) ;; # Build is recorded in manifests; do not add another directory level.
        esac
    fi
    export ALLELE_EXECUTION_MODE=$submit
    if [[ ${ALLELE_BATCH_WORKER:-0} == 1 && $submit == hpc && -z ${LSB_JOBID:-} ]]; then
        fail 'HPC worker requires an LSF allocation (LSB_JOBID); use bsub to submit the generated .cmd'
    fi
    if (( ! help )); then
        printf '[execution] mode=%s worker=%s jobs_N=%s max_running=%s\n' "$submit" "${ALLELE_BATCH_WORKER:-0}" "$jobs_N" "${ALLELE_MAX_RUNNING:-32}"
        printf '[paths] DIR_DATA=%s ANALYSIS_ROOT=%s\n' "$DIR_DATA" "$ANALYSIS_ROOT"
    fi
}

allele_execution_dispatch() {
    local arg help=0 batch=0 planner dry=0
    for arg in "$@"; do
        case "$arg" in -h|--help|help|--help-full|--version) help=1 ;; --plan-only) dry=1 ;; esac
    done
    [[ ${1:-} != batch ]] || batch=1
    if ((help && ! batch)); then return 0; fi
    if [[ ${ALLELE_BATCH_WORKER:-0} == 1 ]]; then return 0; fi
    # Both backends first freeze the same scientific command as a .cmd file.
    # Only the receipt-aware dispatcher decides bash versus bsub execution.
    planner=${ALLELE_PLANNER_PYTHON:-${SHARED_PYTHON:-python3}}
    command -v "$planner" >/dev/null 2>&1 || planner=python3
    command -v "$planner" >/dev/null 2>&1 || fail 'Python 3 is required to generate the job plan'
    if [[ ${BASH_SOURCE[2]##*/} == 2.herv_scan.sh ]] && (( ! dry && ! help )); then
        if "$planner" "$ROOT/f/herv_archive.py" "$@"; then exit 0; fi
    fi
    local -a planned=("$planner" "$ROOT/f/batch_workflows.py" --entry "${BASH_SOURCE[2]}" --mode "${submit:-local}" -- "$@")
    exec "${planned[@]}"

}

workflow_memory_check() {
    local memory=$1 allocated=${ALLELE_ALLOCATED_MEMORY_GIB:-}
    if [[ ${ALLELE_BATCH_WORKER:-0} == 1 && ${submit:-local} == hpc ]]; then
        [[ -n ${LSB_JOBID:-} ]] || fail 'Missing LSF job allocation'
    else
        local budget=${ALLELE_ALLOCATED_MEMORY_GIB:-${ALLELE_JOB_MEMORY_GIB:-32}}
        ((memory <= budget)) || fail "Requested memory $memory GiB exceeds local budget $budget GiB; set --job-memory-gb"
    fi
}

workflow_cpu_check() {
    local count=$1 local_cap=${ALLELE_ALLOCATED_CORES:-$(getconf _NPROCESSORS_ONLN)} allocated=${ALLELE_ALLOCATED_CORES:-0}
    if [[ ${ALLELE_BATCH_WORKER:-0} == 1 && ${submit:-local} == hpc ]]; then
        ((count <= allocated)) || fail "Requested $count CPU slots exceeds allocated $allocated"
    else
        ((count <= local_cap)) || fail "Use at most $local_cap workers/threads on this local shared host"
    fi
}
# The two raw-input split commands initialize their own runtime after sourcing.
if [[ ${1:-} == --split-functions-only ]]; then return 0; fi

allele_execution_init "$@"
set -- "${ALLELE_EXECUTION_ARGS[@]}"
# Help remains available even when an explicitly configured path is missing.
_allele_help=0
for _allele_arg in "$@"; do
    case "$_allele_arg" in -h|--help|help|--help-full|--version) _allele_help=1 ;; esac
done
if ((_allele_help == 0)); then
    if [[ ${ALLELE_CONFIG+x} && ! -f $ALLELE_CONFIG ]]; then fail "Explicit ALLELE_CONFIG does not exist: $ALLELE_CONFIG"; fi
    if [[ -n ${ROOT:-} && -f ${ALLELE_CONFIG:-"$ROOT/allele3.env"} ]]; then
        set -a
        source "${ALLELE_CONFIG:-"$ROOT/allele3.env"}"
        set +a
    fi
fi
unset _allele_arg _allele_help

need_value() { [[ $# -ge 2 && -n $2 && $2 != --* ]] || fail "$1 requires a value"; }
positive_integer() { [[ $2 =~ ^[1-9][0-9]*$ && ${#2} -le 6 ]] || fail "$1 must be a positive integer"; }

verify_limits() {
    local expected=${1:?memory bytes required}
    shift
    local cgroup
    cgroup=$(awk -F: '$1 == "0" { print $3 }' /proc/self/cgroup)
    local base=/sys/fs/cgroup$cgroup
    if [[ -z $cgroup || ! -r $base/memory.max || $(<"$base/memory.max") != "$expected" ||
          $(<"$base/memory.swap.max") != 0 || $(<"$base/memory.oom.group") != 1 ]]; then
        printf '%s: cgroup RAM/swap/OOM-group verification failed; workload was not started\n' "${WORKFLOW_NAME:-allele3}" >&2
        exit 2
    fi
    printf '[%s] verified cgroup=%s memory.max=%s swap.max=0 oom.group=1\n' "${WORKFLOW_NAME:-allele3}" "$cgroup" "$expected" >&2
    exec "$@"
}

launch_workflow() {
    local command=$1 python=$2 entry=$3 out=$4 memory=$5 screen_interval=$6
    local verbose_screen=$7 dry_run=$8 logged=$9 native_help=${10}
    local log_out=${out%/} log_default
    local layout_root=${ALLELE_ANALYSIS_ROOT:-${ANALYSIS_ROOT:-$HOME/analysis}/allele3}
    if [[ $log_out == "$layout_root/"* ]]; then
        local relative=${log_out#"$layout_root/"} module
        module=${relative%%/*}
        log_default="$layout_root/$module/logs"
        [[ $relative == "$module" ]] || log_default+=/${relative#*/}
    else
        log_default="$log_out/logs"
    fi
    local log_dir=${WORKFLOW_LOG_DIR:-$log_default}
    local product_log
    product_log=$("$python" "$ROOT/f/product_paths.py" "$out" --kind logs --permanent-only)
    [[ -z $product_log ]] || log_dir=$product_log
    shift 10
    local -a args=("$@")
    local _path_index _path_option
    for ((_path_index=0; _path_index<${#args[@]}-1; _path_index++)); do
        _path_option=${args[_path_index]}
        case "$_path_option" in
            --metadata|--coordinates|--eigenvec|--basis-dir|--reuse-basis-dir|--target-glob|--target-info|--reuse-from|--fasta|--vcf-dir|--dir-vcf|--pfile-dir|--library|--ancient-dir|--dir-ancient|--source|--store|--scan-dir|--dir-modern)
                printf '[resolved path] %s = %s\n' "$_path_option" "${args[_path_index+1]}" ;;
        esac
    done
    if ((dry_run)); then
        printf 'Working-set budget=%s GiB; no extra OS memory cap; output=%s\n' "$memory" "$out"
        if ((logged)); then
            printf 'Screen progress interval=%ss; verbose=%s; full logs=%s/\n' "$screen_interval" "$verbose_screen" "$log_dir"
        fi
        printf '%q ' "$python" "$entry" "${args[@]}"; printf '\n'
        return 0
    fi
    command -v "$python" >/dev/null 2>&1 || fail "Python not found: $python. Install env.yml or supply --python. Help: ./allele3.sh -h"
    # Use matching native tools (bcftools/PLINK) from the selected environment.
    python=$(command -v "$python")
    PATH="$(dirname -- "$python"):$PATH"
    export PATH
    export PYTHONDONTWRITEBYTECODE=1
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    export MPLCONFIGDIR=${MPLCONFIGDIR:-"$HOME/.cache/allele3-evolution/matplotlib"}
    if ((native_help)); then exec "$python" "$entry" "${args[@]}"; fi
    "$python" "$ROOT/f/product_paths.py" "$out"
    local -a launch=("$python" "$ROOT/f/workflow_data_check.py" --workflow "$command" --module-out "$out" --
        "$python" "$entry" "${args[@]}")
    # These modules already own their shallow output layout and perform the
    # source-specific checks themselves. Do not relocate their reusable shards
    # or 52-sample census into the historical publication/tmp layout.
    case "$command" in
        pca-study|herv-cohort|herv-highlights|summary-scan|avi-scan|scan-scan|scan-verify|scan-scan-verify|enrich_test|allele_test|avi_window_enrichment|herv_region_enrichment|archaic_tract_enrichment|alt_impact_similarity)
            launch=("$python" "$entry" "${args[@]}") ;;
    esac
    if ((logged)); then
        local -a console=("$python" "${WORKFLOW_CONSOLE:-$ROOT/f/console.py}" --log-dir "$log_dir"
            --label "$command" --interval "$screen_interval")
        ((verbose_screen == 0)) || console+=(--verbose)
        launch=("${console[@]}" -- "${launch[@]}")
    fi
    if [[ ${ALLELE_BATCH_WORKER:-0} == 1 && ${submit:-local} == hpc ]]; then
        workflow_memory_check "$memory"
        printf '[allocation] LSF job=%s cores=%s; LSF controls memory and runtime\n' "$LSB_JOBID" "$ALLELE_ALLOCATED_CORES" >&2
        exec "${launch[@]}"
    fi
    exec "${launch[@]}"

}

workflow_python() {
    local requested=$1 candidate
    shift
    if [[ -n $requested ]]; then printf '%s\n' "$requested"; return; fi
    if [[ ${submit:-local} == hpc ]]; then
        printf '%s\n' "${DIR_WORK}/.conda/envs/allele3-evolution/bin/python"
        return
    fi
    if [[ -n ${CONDA_PREFIX:-} && ${CONDA_DEFAULT_ENV:-} != base && -x $CONDA_PREFIX/bin/python ]]; then
        printf '%s\n' "$CONDA_PREFIX/bin/python"; return
    fi
    for candidate in "$@"; do
        if [[ -x $candidate ]]; then printf '%s\n' "$candidate"; return; fi
    done
    if [[ -n ${CONDA_PREFIX:-} && -x $CONDA_PREFIX/bin/python ]]; then
        printf '%s\n' "$CONDA_PREFIX/bin/python"; return
    fi
    printf 'python3\n'
}


workflow_launch() {
    local label=$1 python=$2 entry=$3 out=$4 memory=$5 interval=$6
    local verbose=$7 dry_run=$8 logged=$9
    shift 9
    positive_integer --memory-limit-gb "$memory"
    positive_integer --screen-log-interval "$interval"
    workflow_memory_check "$memory"
    export WORKFLOW_NAME=$label
    launch_workflow "$label" "$python" "$entry" "$out" "$memory" "$interval" \
        "$verbose" "$dry_run" "$logged" "$((1-logged))" "$@"
}

if declare -F allele_prepare_inputs >/dev/null; then allele_prepare_inputs "$@"; fi
allele_execution_dispatch "$@"

