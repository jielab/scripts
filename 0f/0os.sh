#!/usr/bin/env bash

# Display standalone help before loading runtimes or scheduling work.
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'PUBLIC_ENTRY_HELP'
Resolve local and HPC roots, CPU budgets and R configuration.

Usage (from scripts/):
  source 0f/0os.sh            # configure this shell
  bash 0f/0os.sh --check-zlib             # test C and C++ with actual compression
  bash 0f/0os.sh --zlib-cxx g++ -O3 worker.cpp -o worker
  ZLIB_ROOT=/opt/zlib bash 0f/0os.sh --check-zlib
  bash 0f/0os.sh --vanilla script.R [args]  # run Rscript
  bash 0f/0os.sh --R --version              # run R

Functions:
  os_detect_submit, os_r_setup, workflow_args

Environment:
  LSF_ENVDIR, LSF_SERVERDIR, WORKFLOW_LOCAL_MAX_JOBS, HPC_ROOT, DIR_WORK, DIR_DAT,
  WORKFLOW_CORES, DIR_BIG, DIR_TMP, DIR_DATA

Shared options to workflow_args:
  --submit auto|local|hpc    Select execution host [auto].
  --cores N --jobs-N N       CPUs per job and local concurrency.
  --dir-dat DIR --dir-big DIR   Override the shared roots.
  --wait TRUE|FALSE          Wait for submitted jobs.
PUBLIC_ENTRY_HELP
    exit 0
fi
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then set -e; fi
# C, C++ and R workers need zlib headers even when the active Conda compiler
# uses a sysroot without /usr/include. Only the two zlib headers are bundled.
# Avoid exporting /usr/include or an unrelated environment's whole SDK.
_os_zlib_path() {
    local key=$1 added=$2 tag="_OS_ZLIB_$1" old part result=$2
    old=${!tag-}
    local -a parts=()
    IFS=: read -r -a parts <<< "${!key-}"
    for part in "${parts[@]}"; do
        [[ -n $part && $part != "$old" && $part != "$added" ]] || continue
        result="${result:+$result:}$part"
    done
    if [[ -n $result ]]; then
        export "$key=$result"
    else
        unset "$key"
    fi
    export "$tag=$added"
}

os_zlib_setup() {
    local shipped=$1/0f/zlib/include base=${ZLIB_ROOT:-${ZLIB_PREFIX:-}}
    local inc=${ZLIB_INCLUDE_DIR:-} lib=${ZLIB_LIBRARY_DIR:-} d f
    local -a roots=("$base" "${CONDA_PREFIX:-}" "${IMP_ENV:-}" "${LD_RUNTIME_PREFIX:-}")
    for d in allele3-evolution py311 R4.5.3 gu ygb-impute; do
        roots+=("${DIR_WORK:-${HPC_ROOT:-/work/sph-huangj}}/.conda/envs/$d")
    done
    if [[ -z $inc && -n $base ]]; then inc=$base/include; fi
    if [[ -z $inc && -r $shipped/zlib.h && -r $shipped/zconf.h ]]; then inc=$shipped; fi
    if [[ -z $inc ]]; then
        for d in "${roots[@]}" /usr/local /usr; do
            [[ -n $d && -r $d/include/zlib.h && -r $d/include/zconf.h ]] || continue
            inc=$d/include
            break
        done
    fi
    if [[ -n $inc && ( ! -r $inc/zlib.h || ! -r $inc/zconf.h ) ]]; then
        printf 'Invalid zlib include directory %s. Need both zlib.h and zconf.h.\n' "$inc" >&2
        return 2
    fi
    if [[ -n $lib ]]; then
        roots=("$lib")
    else
        local -a dirs=()
        if [[ -n $base ]]; then
            dirs+=("$base/lib" "$base/lib64" "$base/lib/${HOSTTYPE:-x86_64}-linux-gnu")
        else
            for d in "${roots[@]}"; do
                [[ -z $d ]] || dirs+=("$d/lib" "$d/lib64")
            done
            dirs+=(/usr/local/lib /usr/lib64 /lib64 "/usr/lib/${HOSTTYPE:-x86_64}-linux-gnu" /usr/lib /lib)
        fi
        roots=("${dirs[@]}")
    fi
    # The linker accepts the absolute SONAME if a runtime-only installation
    # lacks the unversioned development symlink. Nothing is installed or linked.
    export OS_ZLIB_INCLUDE="$inc" OS_ZLIB_LIBRARY=''
    for d in "${roots[@]}"; do
        for f in libz.so libz.so.1 libz.a; do
            if [[ -r $d/$f && -f $d/$f ]]; then
                OS_ZLIB_LIBRARY=$d/$f
                break 2
            fi
        done
    done
    if [[ -z $OS_ZLIB_LIBRARY && -n $base$lib ]]; then
        printf 'Missing libz in the requested zlib prefix. Check ZLIB_ROOT or ZLIB_LIBRARY_DIR.\n' >&2
        return 2
    fi
    [[ $inc != /usr/include ]] || inc=''
    _os_zlib_path CPATH "$inc"
    # Only explicitly requested prefixes affect other libraries at link time.
    if [[ -n $OS_ZLIB_LIBRARY && -n $base$lib ]]; then lib=${OS_ZLIB_LIBRARY%/*}; fi
    _os_zlib_path LIBRARY_PATH "$lib"
}

_os_zlib_compile() {
    local compiler=$1 lib=$OS_ZLIB_LIBRARY
    shift
    local -a includes=() links=()
    if [[ -n $OS_ZLIB_INCLUDE && $OS_ZLIB_INCLUDE != /usr/include ]]; then
        includes+=("-I$OS_ZLIB_INCLUDE")
    fi
    if [[ -n $lib ]]; then
        case $lib in
            /usr/lib/*|/usr/lib64/*|/lib/*|/lib64/*|*.a) ;;
            *) links+=("-Wl,-rpath,${lib%/*}") ;;
        esac
        links+=("$lib")
    else
        links+=(-lz)
    fi
    "$compiler" "${includes[@]}" "$@" "${links[@]}"
}

_os_zlib_check() (
    set -eu
    local dir cc out default_cc=cc default_cxx=g++
    dir=$(mktemp -d "${TMPDIR:-/tmp}/os-zlib.XXXXXXXX")
    trap 'rm -rf -- "$dir"' EXIT
    printf 'zlib include=%s library=%s\n' "${OS_ZLIB_INCLUDE:-compiler default}" "${OS_ZLIB_LIBRARY:--lz}"
    cat > "$dir/probe.c" <<'C'
#include <stdio.h>
#include <string.h>
#include <zlib.h>
int main(void) {
    const Bytef src[] = "YGB";
    Bytef dst[128], copy[128];
    uLongf n = sizeof dst, m = sizeof copy;
    if (compress(dst, &n, src, sizeof src) != Z_OK ||
        uncompress(copy, &m, dst, n) != Z_OK ||
        m != sizeof src || memcmp(src, copy, m)) return 1;
    printf("PASS header=%s runtime=%s\n", ZLIB_VERSION, zlibVersion());
    return 0;
}
C
    command -v cc >/dev/null || default_cc=gcc
    command -v g++ >/dev/null || default_cxx=x86_64-conda-linux-gnu-c++
    for cc in "${CC:-$default_cc}" "${CXX:-$default_cxx}"; do
        out=$dir/probe
        printf '%s ' "$cc"
        _os_zlib_compile "$cc" "$dir/probe.c" -o "$out"
        "$out"
    done
)

# Compiler-only invocations do not initialize R, Python, LSF or the network.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == --zlib-cxx || ${1:-} == --check-zlib ) ]]; then
    os_zlib_setup "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)" || exit 2
    if [[ $1 == --check-zlib ]]; then
        _os_zlib_check
    else
        shift
        [[ $# -ge 2 ]] || { echo 'Usage: --zlib-cxx COMPILER SOURCE [options]' >&2; exit 2; }
        _os_zlib_compile "$@"
    fi
    exit $?
fi

# Keep generated Python bytecode outside the synchronized source tree.
export PYTHONDONTWRITEBYTECODE=1
# One OS-specific path table. Shell names use underscores, not hyphens.
# Detect the execution environment; an explicit override remains available.
# Override submit, jobs_N or DIR_* before calling a project entry.
os_detect_submit() {
    local requested=${1:-auto}
    case "$requested" in
        local|hpc) printf '%s\n' "$requested" ;;
        auto)
            if [[ -n ${LSB_JOBID:-}${LSF_ENVDIR:-}${LSF_SERVERDIR:-} ]] || command -v bsub >/dev/null 2>&1; then
                printf 'hpc\n'
            elif [[ $(readlink -f -- "${BASH_SOURCE[0]}") == /work/sph-huangj/scripts/* ]]; then
                # A login shell with an unloaded LSF module must not run locally.
                printf 'hpc\n'
            else
                printf 'local\n'
            fi ;;
        *) echo 'submit must be auto, local or hpc' >&2; return 2 ;;
    esac
}
submit=$(os_detect_submit "${submit:-${SUBMIT:-auto}}") || return
export submit SUBMIT="$submit"
# Single source of truth for local workflow-job concurrency. HPC has no job-count ceiling.
export WORKFLOW_LOCAL_MAX_JOBS=8
if [[ ! -v jobs_N || ${jobs_N} == "${_OS_DEFAULT_jobs_N-}" ]]; then
    if [[ $submit == local ]]; then jobs_N=$WORKFLOW_LOCAL_MAX_JOBS; else jobs_N=1; fi
fi
if [[ $submit == local ]]; then _OS_DEFAULT_jobs_N=$WORKFLOW_LOCAL_MAX_JOBS; else _OS_DEFAULT_jobs_N=1; fi
export _OS_DEFAULT_jobs_N
export jobs_N
[[ $jobs_N =~ ^[1-9][0-9]*$ ]] || { echo 'jobs_N must be a positive integer' >&2; return 2; }
# Path defaults are tracked so re-sourcing after a mode/root change recomputes
# derived paths, while explicit custom overrides survive. No directories created.
_os_default() {
    local name=$1 value=$2 marker=_OS_DEFAULT_$1
    if [[ ! -v $name || ${!name} == "${!marker-}" ]]; then
        printf -v "$name" '%s' "$value"
    fi
    export "$name"
    printf -v "$marker" '%s' "$value"
    export "$marker"
}
export SCRIPTS_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
_os_default HPC_ROOT /work/sph-huangj
# Two roots: DIR_DAT holds small files/code/software/analysis; DIR_BIG holds data.
# The derived DIR_* values are shared by existing scientific workers.
# TaiYi /data -> QiMing /work/sph-huangj/data (never /data on QiMing).
if [[ $submit == hpc ]]; then
    _os_default WORKFLOW_CORES 20
    _os_default MEMORY_DEFAULT_GIB 80
    _os_default DIR_WORK "$HPC_ROOT"
    _os_default DIR_DAT "$DIR_WORK"
    _os_default DIR_BIG "$DIR_WORK/data"
    _os_default DIR_TMP "$DIR_DAT"
    _os_default OS_GU_CONDA "$DIR_WORK/software/gu/conda"
    _os_default SHARED_PYTHON "$DIR_WORK/.conda/envs/py311/bin/python3"
else
    _os_default WORKFLOW_CORES 16
    _os_default MEMORY_DEFAULT_GIB 32
    _os_default DIR_WORK /mnt/d
    _os_default DIR_DAT /mnt/d
    _os_default DIR_BIG /mnt/f
    _os_default DIR_TMP "$DIR_DAT"
    local_conda=$DIR_WORK/software/anaconda3
    [[ -x $local_conda/bin/conda || ! -x $HOME/anaconda3/bin/conda ]] || local_conda=$HOME/anaconda3
    _os_default OS_GU_CONDA "$local_conda"
    unset local_conda
    _os_default SHARED_PYTHON python3
    if [[ -d "$DIR_DAT/R_lib/Linux" ]]; then
        _os_default R_LIBS_USER "$DIR_DAT/R_lib/Linux"
    fi
fi
# Planners use the shared interpreter; scientific environments remain project-specific.
for _os_python_name in LE8_PLANNER_PYTHON ALLELE_PLANNER_PYTHON PHOLE_PLAN_PYTHON GWAS_PLAN_PYTHON; do
    _os_default "$_os_python_name" "$SHARED_PYTHON"
done
unset _os_python_name
[[ $WORKFLOW_CORES =~ ^[1-9][0-9]*$ ]] || { echo '--cores / WORKFLOW_CORES must be a positive integer' >&2; return 2; }
_os_default DIR_DATA "$DIR_BIG"
_os_default DIR_SCRATCH "$DIR_TMP"
# Temporary process files use DIR_RUNTIME_TMP; analysis is persistent.
# Most persistent inputs follow the large-data root; local YGB phenotypes use DIR_DAT/phe.
_os_default DIR_ANNOT "$DIR_DATA/annot"
_os_default DIR_GEN "$DIR_DATA/gen"
_os_default DIR_PGS "$DIR_GEN/ygb/38/pgs"
_os_default DIR_GWAS "$DIR_DATA/gwas"
_os_default DIR_LD "$DIR_DATA/LD"
_os_default DIR_METAG "$DIR_DATA/metag"
_os_default DIR_SOFTWARE "$DIR_DAT/software"
# LD planners and native tools use the same mode decision as every other project.
_os_default LD_PYTHON "$SHARED_PYTHON"
if [[ $submit == hpc ]]; then
    _os_default LD_RUNTIME_PREFIX "${LD_ENV_PREFIX:-$DIR_WORK/.conda/envs/py311}"
    _os_default LD_PYTHON "$LD_RUNTIME_PREFIX/bin/python3"
    _os_default PLINK2 "$DIR_SOFTWARE/bin/plink2"
    _os_default LD_CXX "$LD_RUNTIME_PREFIX/bin/x86_64-conda-linux-gnu-c++"
    _os_default LD_ZSTD_PREFIX "$LD_RUNTIME_PREFIX"
else
    _os_default PLINK2 plink2
    _os_default LD_CXX g++
fi
_os_default DIR_FILES "$DIR_DAT/files"
_os_default DIR_PHE "$DIR_DAT/phe"
_os_default LOCAL_ONLY_MARK '🈲'
_os_default HPC_HOST 172.18.6.12
_os_default HPC_PORT 18188
_os_default HPC_USER sph-huangj
_os_default JOB_HOURS 120
_os_default LOCAL_JOB_BACKEND local
_os_default HPC_JOB_BACKEND lsf
_os_default DIR_YGB "$DIR_PHE/ygb"
_os_default DIR_YGB_RAW "$DIR_YGB/rap/raw"
# Additional resource roots shared by Shell, Python, and R.
_os_default DIR_HOME "$HOME"
_os_default DIR_RUNTIME_TMP /tmp
_os_default DIR_WINDOWS_DRIVE /mnt/c
_os_default DIR_WINDOWS "$DIR_WINDOWS_DRIVE/Windows"
_os_default DIR_WINDOWS_PROGRAMDATA "$DIR_WINDOWS_DRIVE/ProgramData"
_os_default DIR_WINDOWS_PROGRAMFILES "$DIR_WINDOWS_DRIVE/Program Files"
_os_default DIR_WINDOWS_PROGRAMFILES_X86 "$DIR_WINDOWS_DRIVE/Program Files (x86)"
_os_default DIR_WINDOWS_USERS "$DIR_WINDOWS_DRIVE/Users"
_os_default OS_RSCRIPT_WINDOWS "$DIR_SOFTWARE/win/R-4.5.1/bin/Rscript.exe"
_os_default OS_RTOOLS_WINDOWS "$DIR_SOFTWARE/win/rtools45"
# Adapters query this list; root names are defined only in this table.
OS_PATH_KEYS=(SCRIPTS_ROOT DIR_WORK DIR_DAT DIR_BIG DIR_DATA DIR_TMP DIR_SCRATCH
    DIR_SOFTWARE DIR_FILES DIR_PHE DIR_YGB DIR_YGB_RAW DIR_ANALYSIS DIR_ANNOT DIR_GEN DIR_PGS DIR_GWAS DIR_LD DIR_METAG
    DIR_RUNTIME_TMP DIR_HOME DIR_WINDOWS_DRIVE DIR_WINDOWS DIR_WINDOWS_PROGRAMDATA
    DIR_WINDOWS_PROGRAMFILES DIR_WINDOWS_PROGRAMFILES_X86 DIR_WINDOWS_USERS
    OS_RSCRIPT_WINDOWS OS_RTOOLS_WINDOWS ANALYSIS_ROOT)
if [[ $submit == hpc ]]; then
    for _os_desktop_name in DIR_WINDOWS_DRIVE DIR_WINDOWS DIR_WINDOWS_PROGRAMDATA DIR_WINDOWS_PROGRAMFILES DIR_WINDOWS_PROGRAMFILES_X86 DIR_WINDOWS_USERS OS_RSCRIPT_WINDOWS OS_RTOOLS_WINDOWS; do
        export -n "$_os_desktop_name" "_OS_DEFAULT_$_os_desktop_name"
    done
    unset _os_desktop_name
fi
_os_default OS_FILES_ROOT "$DIR_FILES"
_os_default OS_SNP_LIST "$DIR_YGB/common/snp.lst"
_os_default OS_AXT_ROOT "$DIR_ANNOT/axt/37"
# Analysis outputs are persistent and follow the small-file root.
_os_default ANALYSIS_ROOT "$DIR_DAT/analysis"
_os_default DIR_ANALYSIS "$ANALYSIS_ROOT"
_os_default SCRATCH_ANALYSIS_ROOT "$ANALYSIS_ROOT"
_os_default PERSISTENT_ANALYSIS_ROOT "$ANALYSIS_ROOT"
_os_default METAG_ROOT "$DIR_METAG"
for _os_project in ALLELE BRICS GWAS LE8; do
    case $_os_project in ALLELE) _os_leaf=allele3 ;; *) _os_leaf=${_os_project,,} ;; esac
    _os_default "${_os_project}_ANALYSIS_ROOT" "$ANALYSIS_ROOT/$_os_leaf"
done
_os_default GU_ANALYSIS_BASE "$ANALYSIS_ROOT/gu"
_os_default BRICS_OUTPUT_ROOT "$BRICS_ANALYSIS_ROOT"
_os_default ALLELE_ARCHAIC_ROOT "$DIR_GEN"
_os_default LD_ANALYSIS_ROOT "$ANALYSIS_ROOT/ld"
# Raw reads stay under DIR_BIG/metag/raw; generated state/results use analysis.
_os_default METAG_STATE_ROOT "$ANALYSIS_ROOT/metag"
_os_default METAG_REFERENCE_RAW "$DIR_ANNOT/metag/raw"
_os_default METAG_READS_RAW "$DIR_METAG/raw"
_os_default METAG_TOOLS_DIR "$DIR_SOFTWARE/metag_parallel"
# QiMing queue defaults are also available to LOCAL plan previews.
if true; then
    _os_default HPC_CPU_QUEUE 33
    _os_default HPC_GPU_QUEUE 4a100-40
    _os_default HPC_MEDIUM_QUEUE 38
    _os_default HPC_HIGHMEM_QUEUE 1t81c
    _os_default HPC_HUGEMEM_QUEUE v3-6t
    # Host RAM, not VRAM. Request one GPU unless a backend really uses more.
    # 4a100-40: at least 384 GiB host RAM in the supplied QiMing inventory.
    _os_default HPC_GPU_MEMORY_GIB 160
    _os_default HPC_WALLTIME 120:00
    _os_default ALLELE_JOB_QUEUE "$HPC_CPU_QUEUE"
    _os_default GU_QUEUE "$HPC_CPU_QUEUE"
    # GWAS stays on queue 33 by default; larger requests need an explicit override.
    _os_default GWAS_QUEUE "$HPC_CPU_QUEUE"
    _os_default LD_QUEUE "$HPC_CPU_QUEUE"
    _os_default LE8_QUEUE "$HPC_CPU_QUEUE"
    _os_default LE8_GPU_QUEUE "$HPC_GPU_QUEUE"
fi
if [[ $submit == hpc ]]; then
    _os_default ALLELE_PYTHON "$DIR_WORK/.conda/envs/allele3-evolution/bin/python"
    _os_default LE8_PYTHON "$DIR_WORK/.conda/envs/le8/bin/python3"
    # One HPC installation for shell, Python and nested R processes.
    export WORKFLOW_RSCRIPT="$SCRIPTS_ROOT/0f/0os.sh"
    export OS_R_BIN="$DIR_WORK/.conda/envs/R4.5.3/bin"
    export OS_RSCRIPT_HPC="$OS_R_BIN/Rscript" OS_R_HPC="$OS_R_BIN/R"
    if [[ ${WORKFLOW_NEEDS_R:-1} != 0 && ( ! -x $OS_RSCRIPT_HPC || ! -x $OS_R_HPC ) ]]; then
        echo "Missing HPC R or Rscript in $OS_R_BIN" >&2
        return 2 2>/dev/null || exit 2
    fi
    _os_default WORKFLOW_R_LIBS_USER "$DIR_WORK/.conda/envs/le8/lib/R/library:$DIR_WORK/.conda/envs/gu/lib/R/library"
    # Bare python/python3 calls (including R system2) must use the configured
    # runtime. A project may set PYTHON_BIN before re-sourcing the R launcher.
    _os_python=${PYTHON_BIN:-$SHARED_PYTHON}
    [[ $_os_python == /* && -x $_os_python ]] || {
        echo "HPC Python must be an executable absolute path: $_os_python" >&2
        return 2
    }
    _os_python_dir=$(dirname -- "$_os_python")
    [[ -x $_os_python_dir/python3 ]] || {
        echo "Missing python3 in configured HPC runtime: $_os_python_dir" >&2
        return 2
    }
    _os_python_path=()
    IFS=: read -r -a _os_python_parts <<< "$PATH"
    for _os_python_part in "${_os_python_parts[@]}"; do
        [[ $_os_python_part == "$OS_R_BIN" || $_os_python_part == "$SCRIPTS_ROOT/0f" || $_os_python_part == "$_os_python_dir" || ( -n ${_OS_PYTHON_PATH_DIR:-} && $_os_python_part == "$_OS_PYTHON_PATH_DIR" ) ]] || _os_python_path+=("$_os_python_part")
    done
    export PATH="$OS_R_BIN:$_os_python_dir:$(IFS=:; printf '%s' "${_os_python_path[*]}")"
    export _OS_PYTHON_PATH_DIR=$_os_python_dir
    unset _os_python _os_python_dir _os_python_path _os_python_parts _os_python_part
    unset R_HOME R_LIBS R_LIBS_SITE
    export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null R_LIBS_USER="$WORKFLOW_R_LIBS_USER"
    _os_default SAIGE_ENV_DIR "$DIR_WORK/.conda/envs/saige"
    _os_default GWAS_RUNTIME_ENV "$SCRIPTS_ROOT/gwas/f/runtime.env"
    _os_default BRICS_HPC_CONFIG "$SCRIPTS_ROOT/brics/config/hpc.yml"
    _os_default BRICS_CONDA_ENV "$DIR_WORK/.conda/envs/brics"
    _os_default BRICS_PYTHON "$BRICS_CONDA_ENV/bin/python"
    _os_default BRICS_PLANNER_PYTHON "$BRICS_PYTHON"
fi
if [[ $submit == hpc ]]; then
    for _os_r_name in R_BIN LE8_RSCRIPT DIET_RSCRIPT CKM_RSCRIPT YGB_RSCRIPT PFI_RSCRIPT_BIN EMS120_RSCRIPT RESULTS_RSCRIPT GU_RESULTS_RSCRIPT BRICS_RSCRIPT RSCRIPT_BIN; do
        printf -v "$_os_r_name" '%s' "$WORKFLOW_RSCRIPT"
        export "$_os_r_name"
    done
    unset _os_r_name
else
    # Do not carry an HPC launcher into an explicitly local invocation.
    for _os_r_name in WORKFLOW_RSCRIPT R_BIN LE8_RSCRIPT DIET_RSCRIPT CKM_RSCRIPT YGB_RSCRIPT PFI_RSCRIPT_BIN EMS120_RSCRIPT RESULTS_RSCRIPT GU_RESULTS_RSCRIPT BRICS_RSCRIPT RSCRIPT_BIN; do
        if [[ ${!_os_r_name:-} == */0f/0os.sh ]]; then unset "$_os_r_name"; fi
    done
    _os_r_path=()
    IFS=: read -r -a _os_r_parts <<< "$PATH"
    for _os_r_part in "${_os_r_parts[@]}"; do
        [[ $_os_r_part == */0f || $_os_r_part == "${OS_R_BIN:-}" || ( -n ${_OS_PYTHON_PATH_DIR:-} && $_os_r_part == "$_OS_PYTHON_PATH_DIR" ) ]] || _os_r_path+=("$_os_r_part")
    done
    export PATH=$(IFS=:; printf '%s' "${_os_r_path[*]}")
    unset _os_r_name _os_r_path _os_r_parts _os_r_part _OS_PYTHON_PATH_DIR
fi
if [[ $submit == hpc ]]; then OS_PATH_KEYS+=(WORKFLOW_RSCRIPT WORKFLOW_R_LIBS_USER OS_R_BIN OS_R_HPC OS_RSCRIPT_HPC); fi
OS_PATH_KEYS+=(HPC_CPU_QUEUE HPC_GPU_QUEUE HPC_MEDIUM_QUEUE HPC_HIGHMEM_QUEUE HPC_HUGEMEM_QUEUE JOB_HOURS LOCAL_ONLY_MARK HPC_HOST HPC_PORT HPC_USER HPC_ROOT)
os_zlib_setup "$SCRIPTS_ROOT" || { return 2 2>/dev/null || exit 2; }
export MEMORY_DEFAULT_GIB
export dir_work=$DIR_WORK dir_data=$DIR_DATA dir_scratch=$DIR_SCRATCH
export dir_dat=$DIR_DAT dir_big=$DIR_BIG dir_tmp=$DIR_TMP
export SUBMIT_WAIT=${SUBMIT_WAIT:-FALSE}
unset _os_project _os_leaf

# Called only by the R launcher (or an explicit R worker), never by path setup.
os_r_setup() {
    [[ -x $OS_RSCRIPT_HPC ]] || { echo "Missing HPC R: $OS_RSCRIPT_HPC" >&2; return 2; }
    # The login .Renviron points at SAIGE's R 4.4 library. Use the existing
    # R 4.5 libraries without modifying user profiles or installing packages.
    unset R_HOME R_LIBS R_LIBS_SITE
    export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null
    export R_LIBS_USER="$WORKFLOW_R_LIBS_USER"
    local os_r_lib
    os_r_lib=$(dirname -- "$(dirname -- "$OS_RSCRIPT_HPC")")/lib
    export LD_LIBRARY_PATH="$os_r_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
}

workflow_args() {
    WORKFLOW_ARGS=()
    while (($#)); do
        case "$1" in --*=*) set -- "${1%%=*}" "${1#*=}" "${@:2}" ;; esac
        case "$1" in
            --cores)
                [[ ${2:-} =~ ^[1-9][0-9]*$ ]] || { echo '--cores requires a positive integer' >&2; return 2; }
                export WORKFLOW_CORES=$2
                # Explicit values survive a simultaneous execution-mode change.
                unset _OS_DEFAULT_WORKFLOW_CORES
                WORKFLOW_ARGS+=("--cores" "$2")
                shift 2 ;;
            --dir-dat|--dir-big)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || { echo "$1 requires a directory" >&2; return 2; }
                [[ $2 == /* ]] || { echo "$1 requires an absolute path: $2" >&2; return 2; }
                case "$1" in
                    --dir-dat) export DIR_DAT=${2%/} ;;
                    --dir-big) export DIR_BIG=${2%/} DIR_DATA=${2%/} ;;
                esac
                shift 2 ;;
            --submit)
                if [[ ${2:-} == local || ${2:-} == hpc || ${2:-} == auto ]]; then
                    export submit=$2 SUBMIT=$2; shift 2
                else
                    echo '--submit requires hpc, local or auto' >&2; return 2
                fi ;;
            --jobs-N|--wait)
                [[ $# -ge 2 && -n $2 && $2 != --* ]] || { echo "$1 requires a value" >&2; return 2; }
                case "$1" in
                    --jobs-N) export jobs_N=$2 ;;
                    --wait) export SUBMIT_WAIT=${2^^} ;;
                esac
                shift 2 ;;
            --dir-tmp|--date-scratch|--jobs_N)
                echo "$1 is not part of the current interface; use --dir-dat, --dir-big or --jobs-N as appropriate" >&2
                return 2 ;;
            *) WORKFLOW_ARGS+=("$1"); shift ;;
        esac
    done
    [[ $SUBMIT_WAIT == TRUE || $SUBMIT_WAIT == FALSE ]] || { echo '--wait requires TRUE or FALSE' >&2; return 2; }
    source "$SCRIPTS_ROOT/0f/0os.sh"
}

# Sourcing only configures the caller. Execution accepts Rscript arguments.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    set -e
    if [[ $submit == hpc ]]; then
        os_r_setup
        if [[ -n ${FLT_R_LIBRARY:-} ]]; then
            export R_LIBS_USER="$FLT_R_LIBRARY:$R_LIBS_USER"
        fi
        if [[ ${1:-} == --R ]]; then shift; exec "$OS_R_HPC" "$@"; fi
        exec "$OS_RSCRIPT_HPC" "$@"
    fi
    if [[ ${1:-} == --R ]]; then shift; exec R "$@"; fi
    exec Rscript "$@"
fi
