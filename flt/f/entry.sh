#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Initialize FLT paths and dispatch the requested study or reporting stage.

Usage (from scripts/):
  source flt/f/entry.sh

Environment:
  FLT_SHARED, FLT_PYTHON, PYTHON_BIN, LSF_ENVDIR, LSF_SERVERDIR, FLT_RSCRIPT, DIET_RSCRIPT,
  DIET_PYTHON, FLT_R_LIBRARY, DIR_SOFTWARE
SCRIPT_HELP
    exit 0
fi
# Shared FLT environment. Execute through flt.sh or flt.paper.sh.
entry=$(cd -- "$(dirname -- "$0")" && pwd -P)/$(basename -- "$0")
project_dir=$(dirname -- "$entry")
export FLT_CODE="$project_dir/f"
export FLT_SHARED="${FLT_SHARED:-$(dirname -- "$project_dir")/0f}"
flt_args=("$@")
flt_requested_cores=${WORKFLOW_CORES:-}
flt_requested_queue=${HPC_CPU_QUEUE:-}
if [[ $flt_requested_queue == "${_OS_DEFAULT_HPC_CPU_QUEUE:-}" ]]; then flt_requested_queue=; fi
if [[ $flt_requested_cores == "${_OS_DEFAULT_WORKFLOW_CORES:-}" ]]; then flt_requested_cores=; fi
for ((i=0; i<${#flt_args[@]}; i++)); do
    case ${flt_args[i]} in
        --cores|--cores=*) flt_requested_cores=explicit ;;
        --rscript|--r-bin|--python|--python-bin)
            if [[ -z ${flt_args[i+1]:-} || ${flt_args[i+1]} == --* ]]; then
                echo "Missing interpreter for ${flt_args[i]}" >&2
                exit 2
            fi
            case ${flt_args[i]} in
                --rscript|--r-bin) export FLT_RSCRIPT="${flt_args[i+1]}" ;;
                *) export FLT_PYTHON="${flt_args[i+1]}" ;;
            esac
            i=$((i+1)) ;;
        --rscript=*|--r-bin=*) export FLT_RSCRIPT="${flt_args[i]#*=}" ;;
        --python=*|--python-bin=*) export FLT_PYTHON="${flt_args[i]#*=}" ;;
    esac
done
unset flt_args i
if [[ -n ${FLT_PYTHON:-} ]]; then
    PYTHON_BIN=$(command -v "$FLT_PYTHON") || { echo "Python not found: $FLT_PYTHON" >&2; exit 2; }
    export PYTHON_BIN FLT_PYTHON="$PYTHON_BIN"
fi
source "$FLT_SHARED/workflow_env.sh"
workflow_select_submit "$@"
source "$FLT_SHARED/0os.sh"
workflow_args "$@"
if [[ ${entry##*/} == flt.sh && $submit == hpc ]]; then
    if [[ -z $flt_requested_cores ]]; then export WORKFLOW_CORES=20; fi
    if [[ -z $flt_requested_queue ]]; then export HPC_CPU_QUEUE=38; fi
fi
unset flt_requested_cores flt_requested_queue
if [[ $submit == local && ( -n ${LSF_ENVDIR:-}${LSF_SERVERDIR:-}${LSB_JOBID:-} || -x /usr/bin/bsub ) ]]; then
    echo "Use the HPC submission mode on this LSF host." >&2
    exit 2
fi
HELPERS=$FLT_SHARED
source "$project_dir/../diet/f/runtime_env.sh" "${WORKFLOW_ARGS[@]}"
export FLT_RSCRIPT="${FLT_RSCRIPT:-$DIET_RSCRIPT}" FLT_PYTHON="${FLT_PYTHON:-$DIET_PYTHON}"
if [[ $submit == hpc ]]; then
    export FLT_RSCRIPT="$WORKFLOW_RSCRIPT"
fi
if [[ $FLT_RSCRIPT == */* ]]; then
    FLT_RSCRIPT="$(cd "$(dirname "$FLT_RSCRIPT")" && pwd -P)/${FLT_RSCRIPT##*/}"
fi
export FLT_R_LIBRARY="${FLT_R_LIBRARY:-$DIR_SOFTWARE/flt/R-library}"
export FLT_BWMR="${FLT_BWMR:-$DIR_SOFTWARE/flt/sources/BWMR_updated.R}"
export FLT_SOFTWARE_DIR="${FLT_SOFTWARE_DIR:-$DIR_SOFTWARE/flt}"
# Fixed layout. Ignore any input paths exported by a previous FLT installation.
export FLT_RESOURCE_DIR="$DIR_FILES/flt"
export FLT_EQTL_ROOT="$DIR_FILES/eqtl"
export FLT_EQTLGEN="$FLT_EQTL_ROOT/cis-eQTL-SMR/cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense"
export FLT_GTEX="$FLT_EQTL_ROOT/gtex/gtex_v8_whole_blood/Whole_Blood/Whole_Blood"
export FLT_BRAINMETA="$FLT_EQTL_ROOT/cis-eQTL-brain"
if [[ -z ${FLT_MAGMA:-} ]]; then
    FLT_MAGMA="$FLT_SOFTWARE_DIR/bin/magma"
    # Share the GWAS executable instead of requiring a second FLT installation.
    for flt_magma_candidate in "$(command -v magma || true)" \
        "${GWAS_SOFTWARE_ROOT:-$DIR_SOFTWARE}/bin/magma" "$DIR_SOFTWARE/bin/magma"; do
        if [[ -n $flt_magma_candidate && -x $flt_magma_candidate ]]; then
            FLT_MAGMA=$flt_magma_candidate
            break
        fi
    done
    unset flt_magma_candidate
fi
export FLT_MAGMA
export FLT_PROJECT="${FLT_PROJECT:-$ANALYSIS_ROOT/flt}" FLT_YGB="${FLT_YGB:-$DIR_YGB}" FLT_GWAS="${FLT_GWAS:-$DIR_GWAS}"
export FLT_EXPOSURE_COMMON="${FLT_EXPOSURE_COMMON:-$FLT_GWAS/flt/common}"
export FLT_OUTCOME_COMMON="${FLT_OUTCOME_COMMON:-$FLT_GWAS/main/common}"
export FLT_COVARIATE_COMMON="${FLT_COVARIATE_COMMON:-$FLT_GWAS/covs/common}"
export FLT_DICTIONARY="${FLT_DICTIONARY:-$DIR_FILES/diet/flt.xlsx}"
export FLT_MRI_DICTIONARY="${FLT_MRI_DICTIONARY:-$DIR_FILES/diet/MRI_analysis_dictionary.csv}"
export FLT_MRI_TOOLS="${FLT_MRI_TOOLS:-${DOSE_TOOLS_DIR:-$DIR_SOFTWARE/diet/.tools}}"
if [[ -z ${FLT_LDREF:-} ]]; then
    FLT_LDREF=$DIR_LD
    if [[ ! -d $FLT_LDREF && -d $DIR_DATA/ldref ]]; then FLT_LDREF=$DIR_DATA/ldref; fi
fi
export FLT_LDREF
export FLT_MR_LD_PREFIX="${FLT_MR_LD_PREFIX:-${MR_LD_PREFIX:-$DIR_GEN/1kg/37/openGWAS/EUR}}"
export FLT_PLINK="${FLT_PLINK:-${PLINK_BIN:-$(command -v plink || echo "$DIR_SOFTWARE/bin/plink")}}"
if [[ -z ${FLT_SMR:-} ]]; then
    FLT_SMR="$FLT_SOFTWARE_DIR/bin/smr"
    for candidate in "$(command -v smr || true)" "$FLT_SMR" "$DIR_SOFTWARE/bin/smr" \
        "$FLT_SOFTWARE_DIR/resources/smr/smr" "$DIR_SOFTWARE/linux/smr/smr-1.3.1-linux-x86_64/smr"; do
        if [[ -x $candidate ]]; then
            FLT_SMR=$candidate
            break
        fi
    done
    unset candidate
fi
export FLT_SMR
if [[ ! -x "$FLT_PLINK" && $FLT_PLINK == "$DIR_SOFTWARE/bin/plink" && -x "$DIR_SOFTWARE/linux/plink/plink" ]]; then
    FLT_PLINK="$DIR_SOFTWARE/linux/plink/plink"
fi
if ! command -v "$FLT_PLINK" >/dev/null 2>&1; then export FLT_PLINK="$FLT_SOFTWARE_DIR/bin/plink"; fi
export MR_LD_PREFIX="$FLT_MR_LD_PREFIX"
export R_DATATABLE_NUM_THREADS="$WORKFLOW_CORES" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if ! command -v "$FLT_PYTHON" >/dev/null 2>&1; then
    export FLT_PYTHON; FLT_PYTHON=$(command -v python3)
fi
exec "$FLT_PYTHON" "$FLT_CODE/workflow.py" "$(basename -- "$entry")" "${WORKFLOW_ARGS[@]}"
