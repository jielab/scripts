#!/usr/bin/env bash

# Display standalone help before loading runtimes or scheduling work.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'PUBLIC_ENTRY_HELP'
Initialize project paths and collect scientific arguments after shared options.

Usage (from scripts/):
  source 0f/workflow_env.sh

Functions:
  workflow_init, workflow_select_submit

Environment:
  BRICS_OUTPUT_ROOT, ANALYSIS_ROOT, BRICS_ANALYSIS_ROOT, BRICS_DATA_ROOT, DIR_WORK,
  BRICS_GWAS_DIR, DIR_GWAS, BRICS_TARGET_DIR, DIR_GEN, BRICS_IMP_DIR
PUBLIC_ENTRY_HELP
    exit 0
fi
# Lightweight path/resource initialization. Never imports numerical libraries,
# reads cohort matrices, activates Conda, or executes an analysis on a login node.
# Call workflow_init PROJECT "$@"; consume the returned WORKFLOW_ARGS array.

# Resolve an explicit --submit before 0os.sh chooses platform-specific paths.
# Keep the scientific CLI intact for launchers that also parse this option.
workflow_select_submit() {
    local mode=${submit:-${SUBMIT:-auto}}
    while (($#)); do
        case $1 in
            --submit) mode=${2:-}; (( $# >= 2 )) && shift ;;
            --submit=*) mode=${1#*=} ;;
        esac
        shift
    done
    case $mode in
        auto|local|hpc) export submit="$mode" SUBMIT="$mode" ;;
        *) echo '--submit requires auto, local or hpc' >&2; return 2 ;;
    esac
}

workflow_init() {
    local project=${1:?project required}
    shift
    local shared_root
    shared_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
    source "$shared_root/0os.sh" || return
    workflow_args "$@" || return
    export WORKFLOW_PROJECT=$project
    export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
    if [[ $project == brics ]]; then
        export BRICS_OUTPUT_ROOT=${BRICS_OUTPUT_ROOT:-$ANALYSIS_ROOT/brics}
        export BRICS_ANALYSIS_ROOT=${BRICS_ANALYSIS_ROOT:-$BRICS_OUTPUT_ROOT}
        export BRICS_DATA_ROOT=${BRICS_DATA_ROOT:-$DIR_WORK}
        export BRICS_GWAS_DIR=${BRICS_GWAS_DIR:-$DIR_GWAS/4brics/common}
        if [[ -z ${BRICS_TARGET_DIR:-} ]]; then
            BRICS_TARGET_DIR=$DIR_GEN/ygb/37/typ
            if [[ ! -s $BRICS_TARGET_DIR/chr1.pgen && ! -s $BRICS_TARGET_DIR/chr1.bed && -s $DIR_GEN/ygb/37/hap/chr1.pgen ]]; then
                BRICS_TARGET_DIR=$DIR_GEN/ygb/37/hap
            fi
            export BRICS_TARGET_DIR
        fi
        export BRICS_IMP_DIR=${BRICS_IMP_DIR:-$DIR_GEN/ygb/37/imp}
        export BRICS_PHE_FILE=${BRICS_PHE_FILE:-$DIR_YGB/Rdata/all.rds}
        export BRICS_SCORE_DIR=${BRICS_SCORE_DIR:-$DIR_GEN/ygb/pgs}
        export BRICS_CSX_REF_DIR=${BRICS_CSX_REF_DIR:-$DIR_LD/csx}
        export BRICS_REL_FILE=${BRICS_REL_FILE:-$DIR_YGB/rap/raw/ygb_rel.dat}
        export BRICS_MED_FILE=${BRICS_MED_FILE:-$OS_FILES_ROOT/DiscoDivas/med.g1000.4pop.tsv}
        export BRICS_PCA_WEIGHT=${BRICS_PCA_WEIGHT:-$OS_FILES_ROOT/DiscoDivas/g1k_hm3_maf5_woamb_wolr.pca.weight}
        export BRICS_PCA_FILE=${BRICS_PCA_FILE:-$DIR_GEN/ygb/38/pca_proj/ygb.discodivas.pca.tsv.gz}
        export BRICS_ARG_HAP_DIR=${BRICS_ARG_HAP_DIR:-$DIR_GEN/ygb/37/hap}
        export BRICS_PRSFORMER_UPSTREAM=${BRICS_PRSFORMER_UPSTREAM:-$DIR_SOFTWARE/PRSformer}
        export SCRIPT_LOG_DIR=${SCRIPT_LOG_DIR:-$BRICS_OUTPUT_ROOT/logs}
        if [[ $submit == hpc ]]; then
            export BRICS_CONDA_ENV=${BRICS_CONDA_ENV:-$DIR_WORK/.conda/envs/brics}
            export BRICS_MEMORY_CAP_GB=${BRICS_MEMORY_CAP_GB:-$MEMORY_DEFAULT_GIB}
        fi
    fi
    # Caller chooses its scientific runtime. Planning itself needs only python3.
    export WORKFLOW_PYTHON=${WORKFLOW_PYTHON:-${SHARED_PYTHON:-python3}}
}
