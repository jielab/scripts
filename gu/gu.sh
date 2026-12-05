#!/usr/bin/env bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../0f" && pwd)/output_dirs.sh"
script_output_directory_args "${BASH_SOURCE[0]}" "$@" || { return 2 2>/dev/null || exit 2; }
set -- "${SCRIPT_OUTPUT_DIRECTORY_ARGS[@]}"
case "${1:-}" in
    ""|-h|--help|help)
        cat <<'HELP'
GU: whole-genome archaic matching, ARG-based inference and locus phylogeny.

Usage:
  ./gu.sh ibdmix|trace|phyml|ygb|hpc [options]

Modules:
  ibdmix [check]                  IBDmix segment matching; CPU by default.
  trace [extract|infer|segments]  TRACE from existing certified ARG trees/maps.
  phyml [check|match]             GWAS lead-locus phylogeny; explicit build and COJO leads.
  ygb                             YGB preparation utilities.
  hpc plan|submit|status|retry    Explicit LSF orchestration; use hpc --help.

Permanent output directories (legacy options remain accepted):
  --dir-out-ygb_vcf DIR
                                  ygb: prepared VCF destination [YGB work directory/vcf].

Options:
  --grch 37|38                    Legacy 1KG PhyML COJO build.
  --grch-target 37|38             Phased PGEN genome build for locus trees.
  --grch-loci 37|38               COJO build [target build].
  --grch-archaic 37|38            Archaic VCF and ancestral 1KG panel build [37].
                                  Built-in IBDmix masks use build 37.
  --target NAME                   Modern target collection (PGEN locus trees: ygb or 1kg).
  --dir-target PREFIX             Target prefix [data/gen/<target>/<grch>/pfile/chr].
                                  YGB also uses imp/chr when pfile has no chr*.pgen.
  --dir-out DIR                   Analysis root; postfix outputs: DIR/<target>/batch/<target><postfix>.
                                  IBDmix default: ${GU_ANALYSIS_BASE}/ibdmix (${ANALYSIS_ROOT}/gu/ibdmix; OS-configured).
  --postfix ID                    Cohort identifier; quoted batch range '[001-049]'.
  --chr LIST                      Whole chromosomes, e.g. '1-22,X'.
  --loci FILE                     Interval BED; PhyML requires a COJO lead table.
  --loci-format cojo              Required PhyML lead-table format.
  --keep FILE                     PLINK sample list.
  --keep-psam FILE,SIZE,INDEX     Deterministic 1-based sample chunk; INDEX may be a range.
                                  Bare FILE resolves under target pfile directory.
  --keep-males                    Male subset (male non-PAR X remains experimental).
  --sample-panel FILE             Population/sex metadata.
  --archaic-path DIR              Archaic reference root.
  --archaic-gen LIST              Archaic references [Altai,Chagyr,Denisova3,Denisova25,Vindija].
  --dir-arg DIR                   TRACE ARG trees and matching sample maps (required inputs).
  --ibdmix-run cpu|gpu|auto       IBDmix processor [cpu].
  --trace-run cpu|gpu|auto        TRACE processor [cpu].
  --method phylip,fasttree         One or both locus-tree engines. phylip runs PhyML (100 bootstraps);
                                  fasttree runs VeryFastTree (1,000 local SH-like resamples).
                                  Explicit --method uses the phased PGEN workflow for ygb or 1kg.
                                  summary.tsv reports each locus, method, lineage, tip scope and support.
  --phyml-run cpu|gpu|auto        PhyML processor [cpu].
  --cores N --jobs N              Per-locus CPU budget and optional LSF concurrency cap.
                                  PGEN phyml submits one independent bsub per valid COJO lead by default,
                                  then a summary job. Job IDs: <COJO filename>/jobs/submitted.tsv.
                                  Results: phyml/<target>/<COJO filename>/summary.tsv.
                                  Unsorted lifted PVARs are supported; POS=-1 is outside every window.
  --memory-cap SIZE               Memory budget [shared local 32G / HPC 160G].
  --resource-guard MODE           auto|systemd|scheduler|ulimit.
  --submit auto|local|hpc         Select environment; see method-specific HPC rules below.
  --max-modern-tips N             Modern tip cap [PhyML: 3994, VeryFastTree: all recurrent].
                                  Above the limit, retain whole copy-count tiers and save the full alignment.
  --jobs-N N --wait TRUE|FALSE    Shared cohort scheduling controls.
  --queue NAME --slots N          HPC queue/CPU slots [33 / 40].
  --walltime HH:MM                HPC time limit [144:00].
  --foreground TRUE|FALSE         Foreground execution [TRUE].
  --replace TRUE|FALSE            Rebuild / reuse complete outputs [TRUE].
  --plan-only                     Preview IBDmix cohorts or YGB PhyML locus jobs without submission.
  -h, --help                      Show this help.

Additional options:
  --loci-collapse-size N           Loci collapse size.
  --loci-flank SIZE                Loci flank.
  --plot-phy VALUE                 Draw locus trees (TRUE or FALSE).
  --auto-final VALUE               Enable automatic final processing (TRUE or FALSE).
  --trace-loci-mode VALUE          Choose how TRACE uses the supplied loci.
  --phyml-window-bp N              Window around the lead SNP in base pairs.
  --phyml-ld-r2 VALUE              LD threshold for constructing the locus region.
  --phyml-region-mode VALUE        Rule for defining a lead-locus interval.
  --ygb-hap-root DIR               YGB haplotype input root.
  --ygb-typed-root DIR             Typed YGB genotype root.
  --ygb-work DIR                   Working directory for YGB preparation.
  --ygb-threads N                  Threads for YGB preparation.
  --ygb-ref-fasta FILE             Reference FASTA for YGB variant export.
  --ygb-keep FILE                  YGB sample inclusion list.
  --ygb-1kg-vcf-dir DIR            Directory containing 1000 Genomes reference VCFs.
  --ygb-vcf-out DIR                Output directory for YGB VCFs.
  --ygb-arg-vcf-out DIR            Output directory for ARG input VCFs.
  --ygb-batch-size N               Number of YGB samples in a batch.
  --ygb-anchors-per-group VALUE    Number of anchor samples per group.
  --ygb-anchor-list FILE           Anchor sample list.
  --ygb-panel-chr CHR              Chromosomes to include in the YGB panel.

Examples:
  ./gu.sh ibdmix --ibdmix-run cpu --grch 37 --target 1kg --archaic-gen Altai.2013,Denisova.2013
  ./gu.sh ibdmix --ibdmix-run cpu --grch 37 --target ygb --chr 1-22,X --postfix '[001-049]' --keep-psam 'chr1.psam,10000,[001-049]' # --keep-males
  ./gu.sh phyml --grch 37 --target 1kg --loci [LEADS].cojo --loci-format cojo
  ./gu.sh phyml --method phylip,fasttree --target ygb --dir-target data/gen/ygb/37/hap/chr --grch-target 37 --grch-archaic 37 --grch-loci 38 --loci data/gwas/brain/common/bald0/gwas/bald0.jma.cojo2 --loci-format cojo
  ./gu.sh trace --grch 37 --target 1kg --dir-arg [ARG_DIR]
  # --postfix automatically submits a final concatenation job into <target>/raw and <target>/samples.
HELP
        exit 0 ;;
    ibdmix|trace|phyml|ygb|hpc) ;;
    *) echo "Unknown GU method: $1. See ./gu.sh -h." >&2; exit 2 ;;
esac

if [[ ${1:-} == phyml && ( ${2:-} == -h || ${2:-} == --help ) ]]; then
    exec bash "${BASH_SOURCE[0]}" --help
fi
# Reject misspelled cohort names before dispatch, including on the login node.
for ((i=1; i<=$#; i++)); do
    arg=${!i}
    if [[ $arg == --target ]]; then
        j=$((i+1))
        arg="--target=${!j-}"
    fi
    if [[ ${1:-} == phyml && $arg == --target=* ]]; then
        case "${arg#--target=}" in
            ygb|1kg|ygb-?*|1kg-subset-?*) ;;
            *) echo "ERROR: invalid $arg. Choose ygb or 1kg." >&2; exit 2 ;;
        esac
    fi
    if [[ $arg == --target=ybg ]]; then
        echo "ERROR: invalid --target 'ybg'. Use 'ygb'." >&2
        exit 2
    fi
done

_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
source "$_paths_directory/0f/0os.sh"
unset _paths_directory


set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPYCACHEPREFIX=${DIR_RUNTIME_TMP}/gu-python-cache
export TMPDIR=${TMPDIR:-$DIR_RUNTIME_TMP} TMP=${TMPDIR:-$DIR_RUNTIME_TMP} TEMP=${TMPDIR:-$DIR_RUNTIME_TMP}
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$ROOT/f/scratch.sh"
F=$ROOT/f
GU_ORIGINAL_ARGS=("$@")
# shellcheck source=f/0.common.sh
source "$F/0.common.sh"
source "$F/trace_runtime.sh"
# Load f/runtime.env here so submission and help work without a manual source.
# HPC scheduling lives in the main entry point; workers enter the original
# scientific driver only after LSF has allocated a compute node.
if [[ ${1:-} == phyml ]]; then
    for arg in "$@"; do
        case "$arg" in
            --method|--method=*|--grch-target|--grch-target=*|--grch-archaic|--grch-archaic=*|--grch-loci|--grch-loci=*)
                shift
                workflow_args "$@"
                gu_load_config
                planner=$SHARED_PYTHON
                [[ ! -x $GU_ENV_PREFIX/bin/python3 ]] || planner="$GU_ENV_PREFIX/bin/python3"
                exec "${GU_SUBMIT_PYTHON:-$planner}" "$F/phyml_cohort.py" "${WORKFLOW_ARGS[@]}" ;;
        esac
    done
fi
gu_load_config
if [[ ${1:-} == hpc ]]; then
    shift
    exec "${GU_HPC_PYTHON:-$SHARED_PYTHON}" "$F/hpc.py" "$@"
fi
hpc_help=0
for hpc_arg in "$@"; do
    case "$hpc_arg" in -h|--help) hpc_help=1 ;; esac
done
if [[ ${1:-} == ibdmix && -z ${LSB_JOBID:-} && ${WORKFLOW_WORKER:-0} != 1 && ${GU_CMD_WORKER:-0} != 1 && $hpc_help == 0 && ( $# == 1 || ${2:-} == --* ) ]]; then
    exec "${GU_SUBMIT_PYTHON:-$SHARED_PYTHON}" "$F/hpc_batch.py" "$@"
fi
if [[ $submit == hpc && -z ${LSB_JOBID:-} && $hpc_help == 0 ]]; then
    case "${1:-}" in
        trace|phyml)
            echo "ERROR: $1 in HPC mode requires an allocated LSF job. Use bash gu.sh hpc plan $1 ... followed by bash gu.sh hpc submit RUN_DIR; --submit hpc alone does not submit this module." >&2
            exit 2 ;;
    esac
fi
unset hpc_help hpc_arg
export GU_RESULTS_R=${GU_RESULTS_R:-$ROOT/f/results.R}
export GU_PHYML_R=${GU_PHYML_R:-$F/phyml.R}
export RESULTS_PY=${RESULTS_PY:-$ROOT/f/results.py}
export RESULTS_RSCRIPT=${RESULTS_RSCRIPT:-Rscript}


# 🚩 PhyML environment-to-CLI adapter
gu_run_phyml() (
	set -euo pipefail
	ACTION=${1:-run}
	[[ ${GU_BUILD:-37} == 37 ]] || {
		echo 'ERROR: GWAS PhyML sequences must use GRCh37' >&2
		exit 2
	}
	args=(--lead-table "${GU_PHYML_LEAD_TABLE:?original COJO lead table required}"
		--loci "${GU_LOCI_CORE_FILE:?}" --vcf-dir "${GU_TARGET_VCF_DIR:?}"
		--archaic-root "${GU_ARCHAIC_ROOT:?}" --sample-file "${GU_SAMPLE_PANEL:?}"
		--out "${PHYML_OUT:?}" --dataset "${GU_TARGET:-1kg}" --action "$ACTION"
		--plot-phy "${PHYML_PLOT_PHY:-TRUE}" --timeout "${PHYML_TREE_TIMEOUT:-0}" --cpus "${PHYML_TREE_CPUS:-1}")
	[[ ${GU_CHRX_MALE_ONLY:-0} != 1 ]] || args+=(--x-male-only)
	[[ ${GU_CHRX_PAR_DIPLOID:-0} != 1 ]] || args+=(--x-par-diploid)
	exec python3 "$F/phyml.py" gwas "${args[@]}"
)


# 🚩 YGB PGEN preparation
# Preparation validates its own tools and does not restore analysis results.
case "${1:-}:${2:-}" in
	ygb:inspect-pgen | ygb:make-panel-pgen | ygb:pilot | ygb:pgen-vcf)
		# This early entry returns before the normal logging setup below.
		SCRIPT_CONSOLE_PASSTHROUGH=1 source "$ROOT/f/console.sh" "${GU_ORIGINAL_ARGS[@]}"
		if [[ ${CONDA_PREFIX:-} != "$GU_ENV_PREFIX" && ${GU_ENV_REEXEC:-0} != 1 ]]; then
			conda_owner=${GU_CONDA_EXE:-${GU_CONDA_BASE:-$HOME/anaconda3}/bin/conda}
			[[ -x $conda_owner ]] || { echo "ERROR: activate the GU conda environment before YGB preparation" >&2; exit 2; }
			export GU_ENV_REEXEC=1
			exec "$conda_owner" run --no-capture-output -p "$GU_ENV_PREFIX" bash "$ROOT/gu.sh" "${GU_ORIGINAL_ARGS[@]}"
		fi
		shift
		exec bash "$F/ygb_prepare.sh" ygb "$@"
		;;
esac


gu_run_ygb_preparation() (
	local work status stderr_file wait_mode=--exclusive
	work=$(realpath -m -- "$1") || return $?
	shift
	case "$1" in stage-qc | prepare-archaic) wait_mode=--shared ;; esac
	stderr_file=$(mktemp "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-ygb-prepare.XXXXXX") || return $?
	trap 'rm -f -- "$stderr_file"' EXIT
	while true; do
		# Run directly to keep periodic file-read PROGRESS reports off the console.
		if python3 "$F/ygb_prepare.py" "$@" 2>"$stderr_file"; then
			cat "$stderr_file" >&2
			return 0
		else
			status=$?
		fi
		# Fixed-cohort CPU/GPU workers share preparation. Only retry its exact
		# lock-conflict error; input/QC failures retain their original status.
		if [[ $status == 2 && $(<"$stderr_file") == "ERROR: another YGB preparation is using $work; use a separate work directory" ]]; then
			echo "[GU YGB] preparation busy; waiting for $work (action=$1)" >&2
			flock "$wait_mode" "$work/.prepare.lock" true || return $?
			# The producer can be replaced between the wait and this attempt.
			# Retry until Python acquires its own lock and validates the inputs.
		else
			cat "$stderr_file" >&2
			return "$status"
		fi
	done
)


# 🚩 Prepared YGB analysis identity
gu_ygb_prepared_context() {
	[[ ${GU_YGB_DIRECT:-0} != 1 ]] || return 0
	local target=${TARGET_INPUT:-${GU_TARGET:-}} panel=${SAMPLE_PANEL_INPUT:-${GU_SAMPLE_PANEL:-}} root value result_var protected
	if [[ ${GU_YGB_PGEN_PREPARED:-0} != 1 ]]; then
		if [[ $target == ygb-* && ${METHOD:-} != ygb ]]; then
			echo "ERROR: target=$target is reserved for the prepared YGB workflow; source its gu-target.env before inference" >&2
			return 2
		fi
		return 0
	fi
	[[ $target == ygb-* && -n ${GU_YGB_RESULTS_ROOT:-} ]] || {
		echo "ERROR: prepared YGB data require target=ygb-* and GU_YGB_RESULTS_ROOT; source the generated gu-target.env" >&2
		return 2
	}
	root=$(gu_require_result_path "$GU_YGB_RESULTS_ROOT") || return $?
	for protected in "$GU_ANALYSIS_BASE"; do
		protected=$(realpath -m -- "$protected") || return $?
		[[ $root != "$protected" ]] || {
			echo "ERROR: YGB results require a dataset subdirectory, e.g. $protected/ygb003" >&2
			return 2
		}
	done
	for result_var in GU_ANALYSIS_ROOT GU_PUBLISHED_ROOT; do
		value=${!result_var:-}
		[[ -n $value && $(realpath -m -- "$value") == "$root" ]] || {
			echo "ERROR: $result_var must equal GU_YGB_RESULTS_ROOT=$root for prepared YGB data" >&2
			return 2
		}
	done
	for result_var in PHYML_OUT IBDMIX_OUT TRACE_OUT GU_SQLITE GU_NORMALIZE_DIR GU_SHINY_DATA_DIR GU_RSHINY_DIR GU_PHYML_REPORT_DIR GU_DENSITY_DIR; do
		value=${!result_var:-}
		[[ -n $value ]] || continue
		value=$(realpath -m -- "$value") || return $?
		[[ $value == "$root/"* ]] || {
			echo "ERROR: prepared YGB output $result_var must remain under $root" >&2
			return 2
		}
	done
	for value in "$root"/{phyml,ibdmix,trace}/1kg; do
		[[ ! -d $value ]] || {
			echo "ERROR: the YGB results root already contains 1KG analysis data: $value" >&2
			return 2
		}
	done
	GU_ANALYSIS_ROOT=$root
	GU_PUBLISHED_ROOT=$root
	GU_SAMPLE_PANEL=$panel
	export GU_ANALYSIS_ROOT GU_PUBLISHED_ROOT GU_YGB_RESULTS_ROOT GU_SAMPLE_PANEL
	[[ -n ${GU_TARGET_NATIVE_VCF_PREFIX:-} && -n ${GU_TARGET_ROOT:-} && -s $panel ]] || {
		echo "ERROR: prepared YGB VCF prefix, preparation directory, or sample panel is missing; rerun pgen-vcf" >&2
		return 2
	}
	[[ $(basename -- "$GU_TARGET_NATIVE_VCF_PREFIX") == chr ]] || {
		echo "ERROR: prepared YGB VCF prefix must match the certified chrN exports" >&2
		return 2
	}
	[[ $(realpath -m -- "$panel") == "$(realpath -m -- "$GU_TARGET_ROOT/samples.txt")" ]] || {
		echo "ERROR: prepared YGB must use its verified $GU_TARGET_ROOT/samples.txt cohort metadata" >&2
		return 2
	}
	if [[ -n ${TARGET_DIR_INPUT:-} ]]; then
		[[ $(realpath -m -- "$TARGET_DIR_INPUT") == "$(realpath -m -- "$GU_TARGET_NATIVE_VCF_PREFIX")" ]] || {
			echo "ERROR: --dir-target differs from the verified YGB VCF prefix; source the matching gu-target.env" >&2
			return 2
		}
	fi
	GU_TARGET_GEN_PREFIX=$GU_TARGET_NATIVE_VCF_PREFIX
	GU_TARGET_DIR=$GU_TARGET_NATIVE_VCF_PREFIX
	GU_NORMALIZE_SAMPLE_PANEL=$panel
	export GU_TARGET_GEN_PREFIX GU_TARGET_DIR GU_NORMALIZE_SAMPLE_PANEL
	case "${METHOD:-}" in
		phyml | trace)
			[[ ${GU_YGB_PHASE_CHECKED:-0} == 1 ]] || {
				echo "ERROR: prepared YGB $METHOD requires phase-certified exports; rerun pgen-vcf --ygb-require-phase true. Each chromosome's full export receipt will be rechecked before inference" >&2
				return 2
			}
			;;
		ibdmix)
			[[ -z ${LOCI_INPUT:-} ]] || {
				echo "ERROR: prepared YGB IBDmix currently accepts whole-chromosome --chr requests; --loci would conflict with independent chrX nonPAR blocks" >&2
				return 2
			}
			;;
	esac
}


# 🚩 Shared functions
# Driver and CLI
# Parse the complete driver before starting any long-running child process.
# Keeping both the invocation and the final exit in one parsed command group
# prevents a live process from reading newly appended/rearranged script bytes
# if gu.sh is updated in place while an analysis is still running.
gu_main() {
	usage() {
		# Resolve example paths here; the caller's shell may not have GU_* exports.
		bash "${BASH_SOURCE[0]}" --help
	}

	case "${1:-help}" in help | -h | --help)
		usage
		exit 0
		;;
	esac
	METHOD=$1
	# Keep the public module name separate from the underlying algorithm.
	OUTPUT_MODULE=$METHOD
	shift
	IBDMIX_BACKEND=cpu
	PHYML_BACKEND=cpu
	TRACE_BACKEND=cpu
	GPU_METHOD=''
	RUN_INPUT=cpu
	RUN_METHOD=''
	RUN_SET=0
	RESOURCE_GUARD_INPUT=${GU_RESOURCE_GUARD:-auto}
	MEMORY_CAP_SET=0
	export GU_RESULT_MODULE=""
	export IBDMIX_BACKEND PHYML_BACKEND TRACE_BACKEND
	case "$METHOD" in
		phyml | ibdmix | trace | ygb) ;;
		*)
			echo "ERROR: unknown method: $METHOD" >&2
			usage >&2
			exit 2
			;;
	esac

	ACTION=""
	case "$METHOD" in
		phyml) valid_actions=' check match ' ;;
		ibdmix) valid_actions=' check ' ;;
		trace) valid_actions=' extract infer segments ' ;;
		ygb) valid_actions=' inspect-hap make-panel batches hap-vcf hap-arg-vcf inspect-typed ' ;;
	esac
	if [[ $# -gt 0 && $1 != --* ]]; then
		[[ $valid_actions == *" $1 "* ]] || {
			echo "ERROR: invalid $METHOD action: $1" >&2
			exit 2
		}
		ACTION=$1
		shift
	fi

	gu_bool() {
		case "${1,,}" in
			true | 1 | yes | y | on) printf 'TRUE\n' ;;
			false | 0 | no | n | off) printf 'FALSE\n' ;;
			*) return 2 ;;
		esac
	}

	LOCI_INPUT=""
	MEMORY_CAP_INPUT=${GU_MEMORY_CAP:-${MEMORY_DEFAULT_GIB}G}
	LOCI_FORMAT=bed
	LOCI_COLLAPSE_SIZE=1Mb
	LOCI_COLLAPSE_SET=0
	LOCI_FLANK_INPUT=${GU_LOCI_FLANK:-100kb}
	LOCI_FLANK_SET=0
	CHR_INPUT=""
	GRCH_INPUT=""
	TARGET_INPUT=""
	TARGET_DIR_INPUT=""
	DIR_OUT_INPUT=""
	POSTFIX_INPUT=""
	GU_KEEP=${GU_KEEP:-}
	GU_KEEP_PSAM=""
	KEEP_SET=0
	KEEP_PSAM_SET=0
	GU_MALE_ONLY=${GU_MALE_ONLY:-0}
	ARCHAIC_PATH_INPUT=""
	ARCHAIC_GEN_INPUT=""
	TARGET_INPUT_SET=0
	TARGET_DIR_INPUT_SET=0
	PLOT_PHY_INPUT=${PHYML_PLOT_PHY:-TRUE}
	PLOT_PHY_SET=0
	REPLACE_PHYML_INPUT=TRUE
	REPLACE_PHYML_SET=0
	REPLACE_IBDMIX_INPUT=TRUE
	REPLACE_IBDMIX_SET=0
	REPLACE_TRACE_INPUT=TRUE
	REPLACE_TRACE_SET=0
	TRACE_LOCI_MODE_INPUT=posthoc
	TRACE_LOCI_MODE_SET=0
	PHYML_WINDOW_BP_INPUT=500000
	PHYML_WINDOW_BP_SET=0
	PHYML_JOBS_INPUT=1
	PHYML_JOBS_SET=0
	PHYML_LD_R2_INPUT=${PHYML_LD_R2:-0.98}
	PHYML_LD_R2_SET=0
	PHYML_REGION_MODE_INPUT=${PHYML_REGION_MODE:-core}
	PHYML_REGION_MODE_SET=0
	RUN_CMD_INPUT=TRUE
	RUN_CMD_SET=0
	FOREGROUND_INPUT=TRUE
	FOREGROUND_SET=0
	UNIT_JOBS_INPUT=$WORKFLOW_CORES
	UNIT_JOBS_SET=0
	ARG_DIR_INPUT=""
	ARG_DIR_SET=0
	SAMPLE_PANEL_INPUT=""
	YGB_OPTION_SET=0
	YGB_HAP_ROOT_INPUT=""
	YGB_TYPED_ROOT_INPUT=""
	YGB_WORK_INPUT=""
	YGB_THREADS_INPUT=""
	YGB_REF_FASTA_INPUT=""
	YGB_KEEP_INPUT=""
	YGB_1KG_VCF_DIR_INPUT=""
	YGB_VCF_OUT_INPUT=""
	YGB_ARG_VCF_OUT_INPUT=""
	YGB_BATCH_SIZE_INPUT=""
	YGB_ANCHORS_PER_GROUP_INPUT=""
	YGB_ANCHOR_LIST_INPUT=""
	YGB_PANEL_CHR_INPUT=""
	EXTRA=()
	while (($#)); do
		case "$1" in
			-h | --help)
				usage; exit 0 ;;
			--ibdmix-run|--trace-run|--phyml-run)
				(( ! RUN_SET )) || { echo 'ERROR: select one method-specific processor option' >&2; exit 2; }
				case ${2:-} in cpu|gpu|auto) ;; *) echo "ERROR: $1 requires cpu, gpu or auto" >&2; exit 2 ;; esac
				RUN_METHOD=${1#--}; RUN_METHOD=${RUN_METHOD%-run}
				RUN_INPUT=$2; [[ $RUN_INPUT != auto ]] || RUN_INPUT=cpu
				RUN_SET=1; shift 2 ;;
			--GPU|--replace-ibdmix|--replace-trace|--replace-phyml)
				echo "ERROR: $1 is not a current option; use --METHOD-run cpu|gpu|auto and --replace TRUE|FALSE" >&2; exit 2 ;;
			--resource-guard)
				RESOURCE_GUARD_INPUT=${2:?--resource-guard requires MODE}; shift 2 ;;
			--memory-cap)
				MEMORY_CAP_SET=1
				MEMORY_CAP_INPUT=${2:?--memory-cap requires SIZE, e.g. 32G}
				shift 2
				;;
			--loci)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --loci requires FILE" >&2
					exit 2
				}
				LOCI_INPUT=$2
				shift 2
				;;
			--loci-format)
				LOCI_FORMAT=${2:?--loci-format requires bed or cojo}
				shift 2
				;;
			--loci-collapse-size)
				LOCI_COLLAPSE_SIZE=${2:?--loci-collapse-size requires SIZE}
				LOCI_COLLAPSE_SET=1
				shift 2
				;;
			--loci-flank)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --loci-flank requires SIZE" >&2
					exit 2
				}
				LOCI_FLANK_INPUT=$2
				LOCI_FLANK_SET=1
				shift 2
				;;
			--chr)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --chr requires LIST" >&2
					exit 2
				}
				CHR_INPUT=$2
				shift 2
				;;
			--grch)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --grch requires 37 or 38" >&2
					exit 2
				}
				GRCH_INPUT=$2
				shift 2
				;;
			--target)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --target requires a dataset name" >&2
					exit 2
				}
				TARGET_INPUT=$2
				TARGET_INPUT_SET=1
				shift 2
				;;
			--keep)
				[[ $# -ge 2 && -s $2 ]] || { echo "missing ${2:-<--keep FILE>} (nonempty PLINK sample list required)" >&2; exit 2; }
				GU_KEEP=$(realpath -- "$2"); KEEP_SET=1; shift 2 ;;
			--keep-psam)
				[[ $# -ge 2 && -n ${2:-} ]] || { echo "ERROR: --keep-psam requires FILE,CHUNK_SIZE,CHUNK_INDEX" >&2; exit 2; }
				GU_KEEP_PSAM=$2; KEEP_PSAM_SET=1; shift 2 ;;
			--keep-males)
				GU_MALE_ONLY=1; shift ;;
			--dir-target)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --dir-target requires a per-chromosome prefix" >&2
					exit 2
				}
				TARGET_DIR_INPUT=$2
				TARGET_DIR_INPUT_SET=1
				shift 2
				;;
			--dir-out | --postfix)
				[[ $# -ge 2 && -n ${2:-} && $2 != --* ]] || {
					echo "ERROR: $1 requires a value" >&2; exit 2;
				}
				case "$1" in
					--dir-out) DIR_OUT_INPUT=$2 ;;
					--postfix) POSTFIX_INPUT=$2 ;;
				esac
				shift 2
				;;
			--archaic-path)
				[[ $# -ge 2 && -n ${2:-} && $2 != --* ]] || {
					echo "ERROR: --archaic-path requires DIR" >&2
					exit 2
				}
				ARCHAIC_PATH_INPUT=$2
				shift 2
				;;
			--archaic-gen)
				[[ $# -ge 2 && -n ${2:-} && $2 != --* ]] || {
					echo "ERROR: --archaic-gen requires a comma-separated LIST" >&2
					exit 2
				}
				ARCHAIC_GEN_INPUT=$2
				shift 2
				;;
			--plot-phy)
				[[ $# -ge 2 && -n ${2:-} && $2 != --* ]] || {
					echo "ERROR: --plot-phy requires TRUE or FALSE" >&2
					exit 2
				}
				PLOT_PHY_INPUT=$2
				PLOT_PHY_SET=1
				shift 2
				;;
			--replace)
				case ${2:-} in TRUE|FALSE) ;; *) echo 'ERROR: --replace requires TRUE or FALSE' >&2; exit 2 ;; esac
				case "$METHOD" in
					phyml) REPLACE_PHYML_INPUT=$2; REPLACE_PHYML_SET=1 ;;
					ibdmix) REPLACE_IBDMIX_INPUT=$2; REPLACE_IBDMIX_SET=1 ;;
					trace) REPLACE_TRACE_INPUT=$2; REPLACE_TRACE_SET=1 ;;
					*) echo 'ERROR: --replace is an analysis option for ibdmix, trace or phyml' >&2; exit 2 ;;
				esac
				shift 2 ;;
			--auto-final)
				# Older generated worker commands include this no-op flag.
				if [[ ${2:-} != FALSE ]]; then
					echo "ERROR: generate the report after all workers with ./gu.paper.sh ibdmix" >&2
					return 2
				fi
				shift 2
				;;
			--trace-loci-mode)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --trace-loci-mode requires posthoc or extract" >&2
					exit 2
				}
				TRACE_LOCI_MODE_INPUT=$2
				TRACE_LOCI_MODE_SET=1
				shift 2
				;;
			--phyml-window-bp)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --phyml-window-bp requires a positive integer" >&2
					exit 2
				}
				PHYML_WINDOW_BP_INPUT=$2
				PHYML_WINDOW_BP_SET=1
				shift 2
				;;
			--phyml-jobs)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --phyml-jobs requires a positive integer" >&2
					exit 2
				}
				PHYML_JOBS_INPUT=$2
				PHYML_JOBS_SET=1
				shift 2
				;;
			--phyml-ld-r2)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --phyml-ld-r2 requires a value from 0 to 1" >&2
					exit 2
				}
				PHYML_LD_R2_INPUT=$2
				PHYML_LD_R2_SET=1
				shift 2
				;;
			--phyml-region-mode)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --phyml-region-mode requires core or ld" >&2
					exit 2
				}
				PHYML_REGION_MODE_INPUT=$2
				PHYML_REGION_MODE_SET=1
				shift 2
				;;
			--plan-only)
				RUN_CMD_INPUT=FALSE; RUN_CMD_SET=1; shift ;;
			--run-cmd)
				echo 'ERROR: --run-cmd was removed; use --plan-only to write commands' >&2; exit 2 ;;
			--foreground)
				[[ $# -ge 2 && -n ${2:-} && $2 != --* ]] || {
					echo "ERROR: --foreground requires TRUE or FALSE" >&2
					exit 2
				}
				FOREGROUND_INPUT=$2
				FOREGROUND_SET=1
				shift 2
				;;
			--jobs)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --jobs requires a positive integer" >&2
					exit 2
				}
				UNIT_JOBS_INPUT=$2
				UNIT_JOBS_SET=1
				shift 2
				;;
			--dir-arg)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --dir-arg requires DIR" >&2
					exit 2
				}
				ARG_DIR_INPUT=$2
				ARG_DIR_SET=1
				shift 2
				;;
			--sample-panel)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --sample-panel requires FILE" >&2
					exit 2
				}
				SAMPLE_PANEL_INPUT=$2
				shift 2
				;;
			--ygb-hap-root)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-hap-root requires DIR" >&2
					exit 2
				}
				YGB_HAP_ROOT_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-typed-root)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-typed-root requires DIR" >&2
					exit 2
				}
				YGB_TYPED_ROOT_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-work)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-work requires DIR" >&2
					exit 2
				}
				YGB_WORK_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-threads)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-threads requires a positive integer" >&2
					exit 2
				}
				YGB_THREADS_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-ref-fasta)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-ref-fasta requires FILE" >&2
					exit 2
				}
				YGB_REF_FASTA_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-keep)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-keep requires FILE" >&2
					exit 2
				}
				YGB_KEEP_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-1kg-vcf-dir)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-1kg-vcf-dir requires DIR" >&2
					exit 2
				}
				YGB_1KG_VCF_DIR_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-vcf-out)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-vcf-out requires DIR" >&2
					exit 2
				}
				YGB_VCF_OUT_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-arg-vcf-out)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-arg-vcf-out requires DIR" >&2
					exit 2
				}
				YGB_ARG_VCF_OUT_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-batch-size)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-batch-size requires a positive integer" >&2
					exit 2
				}
				YGB_BATCH_SIZE_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-anchors-per-group)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-anchors-per-group requires a non-negative integer" >&2
					exit 2
				}
				YGB_ANCHORS_PER_GROUP_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-anchor-list)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-anchor-list requires FILE" >&2
					exit 2
				}
				YGB_ANCHOR_LIST_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			--ygb-panel-chr)
				[[ $# -ge 2 && -n ${2:-} ]] || {
					echo "ERROR: --ygb-panel-chr requires CHR" >&2
					exit 2
				}
				YGB_PANEL_CHR_INPUT=$2
				YGB_OPTION_SET=1
				shift 2
				;;
			*)
				EXTRA+=("$1")
				shift
				;;
		esac
	done
	[[ $LOCI_FORMAT == bed || $LOCI_FORMAT == cojo ]] || {
		echo "ERROR: --loci-format must be bed or cojo" >&2
		exit 2
	}
	[[ $LOCI_COLLAPSE_SET == 0 || $LOCI_FORMAT == cojo ]] || {
		echo "ERROR: --loci-collapse-size requires --loci-format cojo" >&2
		exit 2
	}
	[[ $LOCI_FORMAT != cojo || ($METHOD == phyml && -n $LOCI_INPUT) ]] || {
		echo "ERROR: cojo format requires phyml --loci FILE" >&2
		exit 2
	}
	if [[ $METHOD == phyml ]]; then
		if [[ ${GU_CMD_WORKER:-0} != 1 || -z ${GU_PHYML_LEAD_TABLE:-} ]]; then
			[[ $LOCI_FORMAT == cojo && -n $LOCI_INPUT && -z $CHR_INPUT ]] || {
				echo "ERROR: PhyML requires original GWAS leads: --loci FILE.jma.cojo --loci-format cojo --grch 37|38. For BED-only scans use ibdmix." >&2
				exit 2
			}
		fi
		[[ -n $GRCH_INPUT ]] || {
			echo "ERROR: PhyML COJO input requires an explicit --grch 37 or --grch 38." >&2
			exit 2
		}
		[[ $PHYML_JOBS_INPUT == 1 ]] || {
			echo "ERROR: use --jobs for concurrent GWAS leads; --phyml-jobs is no longer used." >&2
			exit 2
		}
		[[ $LOCI_COLLAPSE_SET == 0 ]] || {
			echo "ERROR: PhyML preserves original COJO leads; distance collapse is no longer supported." >&2
			exit 2
		}
		[[ $PHYML_LD_R2_INPUT == 0.98 ]] || {
			echo "ERROR: GWAS core definition requires r² > 0.98." >&2
			exit 2
		}
		[[ $PHYML_REGION_MODE_SET == 0 || ${GU_CMD_WORKER:-0} == 1 ]] || {
			echo "ERROR: PhyML now always defines the LD core from the original GWAS lead." >&2
			exit 2
		}
		[[ $LOCI_FLANK_SET == 0 ]] && LOCI_FLANK_INPUT=0
		((UNIT_JOBS_SET)) || UNIT_JOBS_INPUT=1
	fi
	[[ -z $LOCI_INPUT || -z $CHR_INPUT ]] || {
		echo "ERROR: --loci and --chr are mutually exclusive" >&2
		exit 2
	}
	[[ $LOCI_FLANK_SET == 0 || -n $LOCI_INPUT ]] || {
		echo "ERROR: --loci-flank requires --loci" >&2
		exit 2
	}
	if ((PLOT_PHY_SET)) && [[ $METHOD != phyml || ${ACTION:-run} != run ]]; then
		echo "ERROR: --plot-phy is only valid with the default 'phyml' analysis" >&2
		exit 2
	fi
	if ((REPLACE_PHYML_SET)) && [[ $METHOD != phyml || ${ACTION:-run} != run ]]; then
		echo "ERROR: --replace is only valid with the default 'phyml' analysis" >&2
		exit 2
	fi
	if ((REPLACE_IBDMIX_SET)) && [[ $METHOD != ibdmix || ${ACTION:-run} != run ]]; then
		echo "ERROR: --replace is only valid with the default ibdmix analysis" >&2
		exit 2
	fi
	if ((REPLACE_TRACE_SET)) && [[ $METHOD != trace ]]; then
		echo "ERROR: --replace is only valid with trace" >&2
		exit 2
	fi
	if ((ARG_DIR_SET)) && [[ $METHOD != trace ]]; then
		echo "ERROR: --dir-arg is valid only with trace" >&2
		exit 2
	fi
	if ((YGB_OPTION_SET)) && [[ $METHOD != ygb ]]; then
		echo "ERROR: --ygb-* options are only valid with ygb" >&2
		exit 2
	fi
	if ((TRACE_LOCI_MODE_SET)) && [[ $METHOD != trace ]]; then
		echo "ERROR: --trace-loci-mode is only valid with trace" >&2
		exit 2
	fi
	if ((PHYML_WINDOW_BP_SET || PHYML_JOBS_SET || PHYML_LD_R2_SET || PHYML_REGION_MODE_SET)) && [[ $METHOD != phyml ]]; then
		echo "ERROR: --phyml-window-bp/--phyml-jobs/--phyml-ld-r2/--phyml-region-mode are only valid with phyml" >&2
		exit 2
	fi
	if ((RUN_CMD_SET || FOREGROUND_SET || UNIT_JOBS_SET)); then
		command_action=${ACTION:-run}
		case "$METHOD:$command_action" in
			phyml:run | ibdmix:run | trace:run | trace:extract | trace:infer | trace:segments) ;;
			*)
				echo "ERROR: --plan-only/--foreground/--jobs are valid only with phyml, ibdmix, trace analysis actions" >&2
				exit 2
				;;
		esac
	fi
	if ((KEEP_SET && KEEP_PSAM_SET)); then
		echo "ERROR: --keep and --keep-psam are mutually exclusive" >&2; exit 2
	fi
	if [[ -n $GU_KEEP || -n $GU_KEEP_PSAM || $GU_MALE_ONLY == 1 ]] && [[ $METHOD != phyml && $METHOD != ibdmix ]]; then
		echo "ERROR: --keep/--keep-psam/--keep-males are supported by phyml and ibdmix" >&2; exit 2
	fi
	# Resolve defaults before cohort selection can change the target identity.
	local target_pfile_subdir=pfile
	[[ ${TARGET_INPUT:-${GU_TARGET:-1kg}} != ygb ]] || target_pfile_subdir=imp
	local default_pfile_dir="$GU_REF_ROOT/${TARGET_INPUT:-${GU_TARGET:-1kg}}/${GRCH_INPUT:-${GU_BUILD:-37}}/$target_pfile_subdir"
	if ((TARGET_INPUT_SET && ! TARGET_DIR_INPUT_SET)); then
		TARGET_DIR_INPUT=$default_pfile_dir/chr
	fi
	if [[ -n $GU_KEEP_PSAM ]]; then
		local keep_psam_file=${GU_KEEP_PSAM%%,*}
		if [[ -n $keep_psam_file && $keep_psam_file != */* ]]; then
			GU_KEEP_PSAM=$default_pfile_dir/$GU_KEEP_PSAM
		fi
	fi
	if ((TARGET_DIR_INPUT_SET && ! TARGET_INPUT_SET)); then
		echo "ERROR: --dir-target requires --target" >&2
		exit 2
	fi
	if ((TARGET_INPUT_SET)); then
		case "$METHOD" in phyml | ibdmix | trace) ;; *)
			echo "ERROR: --target/--dir-target are only valid with phyml, ibdmix, trace" >&2
			exit 2
			;;
		esac
		[[ $TARGET_INPUT =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && $TARGET_INPUT != "." && $TARGET_INPUT != ".." ]] || {
			echo "ERROR: --target must contain only letters, numbers, '.', '_' or '-', and must not be '.' or '..'" >&2
			exit 2
		}
	fi
	export GU_BATCH_ID=${POSTFIX_INPUT:-${GU_BATCH_ID:-}}
	if [[ -n $DIR_OUT_INPUT || -n $POSTFIX_INPUT ]]; then
		[[ $METHOD != ygb ]] || { echo "ERROR: YGB preparation uses --ygb-results-root" >&2; exit 2; }
		gu_result_root "${TARGET_INPUT:-${GU_TARGET:-1kg}}" "$DIR_OUT_INPUT" "$POSTFIX_INPUT" >/dev/null || return $?
	fi

	PLOT_PHY_INPUT=$(gu_bool "$PLOT_PHY_INPUT") || {
		echo "ERROR: --plot-phy must be TRUE or FALSE" >&2
		exit 2
	}
	REPLACE_PHYML_INPUT=$(gu_bool "$REPLACE_PHYML_INPUT") || {
		echo "ERROR: --replace must be TRUE or FALSE" >&2
		exit 2
	}
	if [[ -n $ARCHAIC_PATH_INPUT || -n $ARCHAIC_GEN_INPUT ]]; then
		[[ $METHOD == ibdmix ]] || {
			echo "ERROR: --archaic-path/--archaic-gen are only valid with ibdmix" >&2
			exit 2
		}
		[[ -z $ARCHAIC_PATH_INPUT ]] || export GU_ARCHAIC_ROOT="$ARCHAIC_PATH_INPUT"
		[[ -z $ARCHAIC_GEN_INPUT ]] || IBDMIX_REFS=$(python3 "$F/ibdmix.py" normalize-refs "$ARCHAIC_GEN_INPUT") || exit $?
	fi
	REPLACE_IBDMIX_INPUT=$(gu_bool "$REPLACE_IBDMIX_INPUT") || {
		echo "ERROR: --replace must be TRUE or FALSE" >&2
		exit 2
	}
	REPLACE_TRACE_INPUT=$(gu_bool "$REPLACE_TRACE_INPUT") || {
		echo "ERROR: --replace must be TRUE or FALSE" >&2
		exit 2
	}
	RUN_CMD_INPUT=$(gu_bool "$RUN_CMD_INPUT") || {
		echo "ERROR: invalid internal command execution state" >&2
		exit 2
	}
	FOREGROUND_INPUT=$(gu_bool "$FOREGROUND_INPUT") || {
		echo "ERROR: --foreground must be TRUE or FALSE" >&2
		exit 2
	}
	[[ $TRACE_LOCI_MODE_INPUT == posthoc || $TRACE_LOCI_MODE_INPUT == extract ]] || {
		echo "ERROR: --trace-loci-mode must be posthoc or extract" >&2
		exit 2
	}
	[[ $PHYML_REGION_MODE_INPUT == core || $PHYML_REGION_MODE_INPUT == ld ]] || {
		echo "ERROR: --phyml-region-mode must be core or ld" >&2
		exit 2
	}
	[[ $PHYML_WINDOW_BP_INPUT =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: --phyml-window-bp must be a positive integer" >&2
		exit 2
	}
	[[ $PHYML_JOBS_INPUT =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: --phyml-jobs must be a positive integer" >&2
		exit 2
	}
	[[ $UNIT_JOBS_INPUT =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: --jobs must be a positive integer" >&2
		exit 2
	}
	awk -v x="$PHYML_LD_R2_INPUT" 'BEGIN{exit !(x ~ /^([0-9]+([.][0-9]*)?|[.][0-9]+)$/ && x >= 0 && x <= 1)}' || {
		echo "ERROR: --phyml-ld-r2 must be between 0 and 1" >&2
		exit 2
	}
	[[ -z $YGB_THREADS_INPUT || $YGB_THREADS_INPUT =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: --ygb-threads must be a positive integer" >&2
		exit 2
	}
	[[ -z $YGB_BATCH_SIZE_INPUT || $YGB_BATCH_SIZE_INPUT =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: --ygb-batch-size must be a positive integer" >&2
		exit 2
	}
	[[ -z $YGB_ANCHORS_PER_GROUP_INPUT || $YGB_ANCHORS_PER_GROUP_INPUT =~ ^[0-9]+$ ]] || {
		echo "ERROR: --ygb-anchors-per-group must be a non-negative integer" >&2
		exit 2
	}

	if ((RUN_SET)) && [[ $RUN_METHOD != "$METHOD" ]]; then
		echo "ERROR: --$RUN_METHOD-run is not valid for $METHOD" >&2; return 2
	fi
	if [[ $RUN_INPUT == gpu ]]; then
		GPU_METHOD=${RUN_METHOD:-$METHOD}
		case "$GPU_METHOD" in
			ibdmix) IBDMIX_BACKEND=cuda ;;
			trace) TRACE_BACKEND=cuda; GU_RESULT_MODULE=trace/gpu ;;
			phyml) PHYML_BACKEND=cuda; GU_RESULT_MODULE=phyml/gpu ;;
		esac
	fi
	export IBDMIX_BACKEND TRACE_BACKEND PHYML_BACKEND GU_RESULT_MODULE
	OUTPUT_DIR_MODULE=$(gu_method_directory "$METHOD")
	if [[ $RUN_INPUT == cpu ]] ||
	   { [[ $METHOD == trace ]] && ! gu_trace_needs_gpu "$TRACE_BACKEND" "${ACTION:-run}"; }; then
		export CUDA_VISIBLE_DEVICES='' WORKFLOW_DEVICE=cpu
	else
		export WORKFLOW_DEVICE=gpu
	fi
	export GU_RESOURCE_GUARD=$RESOURCE_GUARD_INPUT
	IBDMIX_REPLACE=0
	[[ $REPLACE_IBDMIX_INPUT == FALSE ]] || IBDMIX_REPLACE=1
	TRACE_REPLACE=0
	[[ $REPLACE_TRACE_INPUT == FALSE ]] || TRACE_REPLACE=1
	TRACE_LOCI_MODE=$TRACE_LOCI_MODE_INPUT
	PHYML_CHR_WINDOW_BP=$PHYML_WINDOW_BP_INPUT
		PHYML_LD_R2=$PHYML_LD_R2_INPUT
	PHYML_REGION_MODE=$PHYML_REGION_MODE_INPUT
	GU_RUN_CMD=$RUN_CMD_INPUT
	GU_FOREGROUND=$FOREGROUND_INPUT
	GU_UNIT_JOBS=$UNIT_JOBS_INPUT
	((GU_UNIT_JOBS <= WORKFLOW_CORES)) || { echo '--jobs exceeds --cores' >&2; return 2; }
	# Independent regions share one budget; native MPI threads stay bounded.
	if [[ $METHOD != phyml ]] && (( ! PHYML_JOBS_SET )); then
		PHYML_JOBS_INPUT=$((WORKFLOW_CORES / ${PHYML_TREE_CPUS:-1}))
		((PHYML_JOBS_INPUT > 0)) || PHYML_JOBS_INPUT=1
	fi
	PHYML_JOBS=$PHYML_JOBS_INPUT
	export GU_PREP_THREADS=${GU_PREP_THREADS:-$((WORKFLOW_CORES / GU_UNIT_JOBS))}
	if [[ $METHOD == ibdmix && $IBDMIX_BACKEND == cuda && $GU_RUN_CMD == TRUE ]]; then
		IBDMIX_GPU_BIN=${IBDMIX_GPU_BIN:-$GU_SOFT/ibdmix-gpu/ibdmix-gpu}
		export IBDMIX_GPU_BIN
		[[ -x $IBDMIX_GPU_BIN ]] || { echo "ERROR: build the CUDA caller with bash $F/ibdmix.sh build-gpu" >&2; return 2; }
		"$IBDMIX_GPU_BIN" --gpu-check --gpu-device "${IBDMIX_GPU_DEVICE:-0}" || return $?
		echo "[GU GPU] experimental CUDA segment caller; requested chromosome workers=$GU_UNIT_JOBS; GPU calls serialized per device; CPU genotype preparation and frequency/LOD calculation"
	fi
	if [[ $WORKFLOW_DEVICE == gpu && -n $GPU_METHOD && $GPU_METHOD != ibdmix ]]; then
		GU_UNIT_JOBS=1
	fi
	if [[ $METHOD == phyml && $PHYML_BACKEND == cuda && $GU_RUN_CMD == TRUE ]]; then
		PHYML_GPU_BIN=${PHYML_GPU_BIN:-$GU_SOFT/phyml-gpu/phyml-gpu}
		PHYML_TREE_CPUS=1
		export PHYML_GPU_BIN PHYML_TREE_CPUS
		[[ -x $PHYML_GPU_BIN ]] || { echo "ERROR: build with bash $ROOT/phyml_gpu/build.sh" >&2; return 2; }
		"$PHYML_GPU_BIN" --gpu-check || return $?
	fi
	export IBDMIX_REPLACE TRACE_REPLACE
	export TRACE_LOCI_MODE PHYML_CHR_WINDOW_BP PHYML_JOBS PHYML_LD_R2 PHYML_REGION_MODE GU_RUN_CMD GU_FOREGROUND GU_UNIT_JOBS
	if [[ $METHOD == phyml ]]; then
		PHYML_PLOT_PHY=$PLOT_PHY_INPUT
		PHYML_REPLACE=$REPLACE_PHYML_INPUT
		export PHYML_PLOT_PHY PHYML_REPLACE
	fi
	if ((${#EXTRA[@]})); then
		echo "ERROR: unknown $METHOD option: ${EXTRA[*]}" >&2
		exit 2
	fi

	GU_MEMORY_CAP=$MEMORY_CAP_INPUT
	export GU_MEMORY_CAP
	source "$F/resource_guard.sh"
	gu_resource_guard "$ROOT/gu.sh" "${GU_ORIGINAL_ARGS[@]}"

	# Runtime environment
	# Re-enter the general GU environment before creating request-scoped temporary
	# files.  Re-exec does not run EXIT traps, so doing this later would strand the
	# first process's region workspace.
	ENV_NAME=${GU_ENV_NAME:-gu}
	if [[ ${CONDA_PREFIX:-} != "$GU_ENV_PREFIX" && ${GU_ENV_REEXEC:-0} != 1 ]]; then
		conda_owner=""
		for conda_exe in "${GU_CONDA_EXE:-}" "$HOME/anaconda3/bin/conda" "$HOME/miniconda3/bin/conda" /opt/conda/bin/conda "$(command -v conda 2>/dev/null || true)"; do
			[[ -n $conda_exe && -x $conda_exe ]] || continue
			if "$conda_exe" run -p "$GU_ENV_PREFIX" true >/dev/null 2>&1; then
				conda_owner=$conda_exe
				break
			fi
		done
		[[ -n $conda_owner ]] || {
			echo "ERROR: missing Conda environment $GU_ENV_PREFIX; run ./install.sh" >&2
			exit 1
		}
		export GU_ENV_REEXEC=1
		exec "$conda_owner" run --no-capture-output -p "$GU_ENV_PREFIX" bash "$ROOT/gu.sh" "${GU_ORIGINAL_ARGS[@]}"
	fi

	if [[ $METHOD == ibdmix || $METHOD == phyml || $METHOD == trace ]]; then gu_check_publication || return $?; fi
	GU_DATA_ROOT=${GU_DATA_ROOT:?runtime configuration required}
	GU_REF_ROOT=${GU_REF_ROOT:?runtime configuration required}
	if [[ $METHOD == trace && $TRACE_BACKEND == cuda && $WORKFLOW_DEVICE == gpu && $GU_RUN_CMD == TRUE ]]; then
		TRACE_BACKEND=cuda python3 "$F/trace.py" infer --gpu-check || return $?
	fi
	# Resolve the public directory before selection replaces TARGET_INPUT with
	# a cohort identity. Workers inherit a resolved
	# root; fresh analysis requests use the CLI, not a stale GU_ANALYSIS_ROOT.
	if [[ $METHOD != ygb ]]; then
		local output_base=$DIR_OUT_INPUT output_root
		# IBDmix --dir-out is a parent directory. Leaf workers without CLI
		# output options inherit an already resolved cohort root unchanged.
		if [[ $METHOD == ibdmix ]] && [[ -n $DIR_OUT_INPUT || ( ${GU_CMD_WORKER:-0} != 1 && ${GU_YGB_PGEN_PREPARED:-0} != 1 ) ]]; then
			output_base=${DIR_OUT_INPUT:-$GU_ANALYSIS_BASE/ibdmix}
			if [[ -n $POSTFIX_INPUT ]]; then
                output_base=${output_base%/}/${TARGET_INPUT:-${GU_TARGET:-1kg}}/batch
            fi
            output_base=${output_base%/}/${TARGET_INPUT:-${GU_TARGET:-1kg}}
		fi
		if [[ -z $output_base && -z $POSTFIX_INPUT ]]; then
			if [[ ${GU_CMD_WORKER:-0} == 1 || ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
				output_base=${GU_YGB_RESULTS_ROOT:-${GU_PUBLISHED_ROOT:-${GU_ANALYSIS_ROOT:-}}}
			fi
		fi
		if [[ -z $output_base ]]; then
			case "$METHOD" in
				ibdmix | phyml | trace)
					output_base=$GU_ANALYSIS_BASE/$METHOD/${TARGET_INPUT:-${GU_TARGET:-1kg}}
					;;
			esac
		fi
		output_root=$(gu_result_root "${TARGET_INPUT:-${GU_TARGET:-1kg}}" "$output_base" "$POSTFIX_INPUT") || return $?
		GU_ANALYSIS_ROOT=$output_root
		GU_PUBLISHED_ROOT=$output_root
		# Preparation must receive exactly the same root as the caller.
		GU_YGB_RESULTS_ROOT=$output_root
		export GU_ANALYSIS_ROOT GU_PUBLISHED_ROOT GU_YGB_RESULTS_ROOT
	fi
	# Start console capture only after resolving the destination. A stale global
	# SCRIPT_LOG_DIR must not send this batch's log into another dataset.
	export SCRIPT_LOG_DIR=${GU_ANALYSIS_ROOT:-$GU_ANALYSIS_BASE/ygb}/logs
	# shellcheck source=f/console.sh
	source "$ROOT/f/console.sh" "${GU_ORIGINAL_ARGS[@]}"
	if [[ -n $GU_KEEP_PSAM ]]; then
		local chunk_context
		chunk_context=$(python3 "$F/ygb_prepare.py" target --chunk-only --keep-psam "$GU_KEEP_PSAM") || return $?
		eval "$chunk_context"
	else
		unset GU_KEEP_PSAM_INFO GU_KEEP_PSAM_SHA256
	fi
	# Explicit YGB PGEN prefixes identify YGB even when an old command says target=1kg.
	if [[ ${GU_YGB_DIRECT:-0} != 1 && ${GU_YGB_PGEN_PREPARED:-0} != 1 && -n $TARGET_DIR_INPUT && ( $TARGET_DIR_INPUT == */ygb/* || $TARGET_INPUT == ygb* ) ]]; then
		local -a cohort_args=(--prefix "$TARGET_DIR_INPUT")
		[[ -z $GU_KEEP ]] || cohort_args+=(--keep "$GU_KEEP")
		[[ $GU_MALE_ONLY != 1 ]] || cohort_args+=(--keep-males)
		[[ -z $SAMPLE_PANEL_INPUT ]] || cohort_args+=(--sample-panel "$SAMPLE_PANEL_INPUT")
		local cohort_context
		cohort_context=$(python3 "$F/ygb_prepare.py" target "${cohort_args[@]}") || return $?
		eval "$cohort_context"
	fi
	if [[ ${GU_YGB_DIRECT:-0} != 1 && ${GU_YGB_PGEN_PREPARED:-0} != 1 && ${GU_FILTERED_TARGET:-0} != 1 && ( -n $GU_KEEP || $GU_MALE_ONLY == 1 ) ]]; then
		local cohort_context
		local -a cohort_args=(--prefix "$TARGET_DIR_INPUT" --dataset "$TARGET_INPUT")
		[[ -z $GU_KEEP ]] || cohort_args+=(--keep "$GU_KEEP")
		[[ $GU_MALE_ONLY != 1 ]] || cohort_args+=(--keep-males)
		cohort_args+=(--sample-panel "${SAMPLE_PANEL_INPUT:-$GU_REF_ROOT/1kg/38/samples.txt}")
		cohort_context=$(python3 "$F/ygb_prepare.py" target "${cohort_args[@]}") || return $?
		eval "$cohort_context"
	fi
	if [[ ${GU_FILTERED_TARGET:-0} == 1 ]]; then
		GU_TARGET=${TARGET_INPUT:-$GU_TARGET}
		GU_ANALYSIS_ROOT=${GU_ANALYSIS_ROOT:-$GU_ANALYSIS_BASE/$GU_TARGET}
		GU_PUBLISHED_ROOT=$GU_ANALYSIS_ROOT
		GU_TARGET_NATIVE_VCF_PREFIX=""
		export GU_FILTERED_TARGET GU_TARGET_NATIVE_VCF_PREFIX GU_KEEP GU_MALE_ONLY GU_SAMPLE_PANEL
	fi
	if [[ ${GU_YGB_DIRECT:-0} == 1 ]]; then
		GU_TARGET=$TARGET_INPUT
		GU_YGB_RESULTS_ROOT=${GU_YGB_RESULTS_ROOT:-${GU_ANALYSIS_ROOT:-$GU_ANALYSIS_BASE/ygb}}
		GU_YGB_RESULTS_ROOT=$(python3 - "$F" "$GU_YGB_RESULTS_ROOT" <<'PYROOT'
import importlib.util,sys
from pathlib import Path
s=importlib.util.spec_from_file_location('gu_ygb',Path(sys.argv[1])/'ygb_prepare.py');m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
print(m.permanent_path(sys.argv[2]))
PYROOT
) || return $?
		GU_ANALYSIS_ROOT=$GU_YGB_RESULTS_ROOT
		GU_PUBLISHED_ROOT=$GU_YGB_RESULTS_ROOT
		export GU_YGB_RESULTS_ROOT GU_YGB_DIRECT GU_YGB_PGEN_PREFIX GU_YGB_SOURCE GU_KEEP GU_MALE_ONLY GU_TARGET GU_SAMPLE_PANEL
		echo "[GU YGB] dataset=$GU_TARGET results=$GU_YGB_RESULTS_ROOT; keep=$GU_KEEP male_only=$GU_MALE_ONLY"
	fi
	gu_ygb_prepared_context || return $?
	if [[ ($METHOD == ibdmix || $METHOD == phyml) && (${GU_YGB_DIRECT:-0} == 1 || ${GU_YGB_PGEN_PREPARED:-0} == 1) ]]; then
		gu_plan_ygb_resources "$MEMORY_CAP_INPUT" "$GU_UNIT_JOBS" || return $?
	fi
	GU_PUBLISHED_ROOT=${GU_PUBLISHED_ROOT:-${GU_ANALYSIS_ROOT:-$GU_ANALYSIS_BASE/1kg}}
	export GU_PUBLISHED_ROOT
	if [[ $METHOD == ibdmix && ${GU_YGB_DIRECT:-0} == 1 && ${GU_CMD_WORKER:-0} == 1 && $REPLACE_IBDMIX_INPUT == FALSE ]]; then
		GU_ANALYSIS_ROOT=$(python3 "$F/0.common.py" results work-root --published "$GU_PUBLISHED_ROOT")
	elif [[ ${GU_CMD_WORKER:-0} == 1 ]]; then
		local -a restore_run_args=()
		case "$METHOD" in phyml) restore_run=${PHYML_OUT:-} ;; ibdmix) restore_run=${IBDMIX_OUT:-} ;; trace) restore_run=${TRACE_OUT:-} ;; *) restore_run= ;; esac
		[[ -z $restore_run ]] || restore_run_args=(--run "$restore_run")
		GU_ANALYSIS_ROOT=$(python3 "$F/0.common.py" results restore --published "$GU_PUBLISHED_ROOT" --method "$METHOD" ${restore_run_args[@]+"${restore_run_args[@]}"})
	else
		GU_ANALYSIS_ROOT=$(python3 "$F/0.common.py" results restore --published "$GU_PUBLISHED_ROOT" --method "$METHOD")
	fi
	GU_PUBLISHED_ROOT=$GU_ANALYSIS_ROOT
	export GU_ANALYSIS_ROOT GU_PUBLISHED_ROOT
	GU_RUN_TMP_ROOT=${GU_RUN_TMP_ROOT:-${TMPDIR:-$DIR_RUNTIME_TMP}/gu-runs}
	# Explicit overrides must not silently send primary outputs back to /tmp.
	for result_var in PHYML_OUT IBDMIX_OUT TRACE_OUT GU_SQLITE GU_NORMALIZE_DIR GU_SHINY_DATA_DIR GU_RSHINY_DIR GU_PHYML_REPORT_DIR GU_DENSITY_DIR YGB_WORK YGB_VCF_OUT YGB_ARG_VCF_OUT; do
		if [[ -n ${!result_var:-} ]]; then
			result_path=$(gu_require_result_path "${!result_var}") || return $?
			[[ $result_path == "$GU_ANALYSIS_ROOT/"* ]] || {
				echo "ERROR: $result_var must be under the selected output directory $GU_ANALYSIS_ROOT" >&2
				return 2
			}
		fi
	done
	GU_SOFT=${GU_SOFT:-$HOME/.local/share/gu}
	default_build=37
	GU_BUILD=${GRCH_INPUT:-${GU_BUILD:-$default_build}}
	case "${GU_BUILD,,}" in
		37 | b37 | grch37 | hg19) GU_BUILD=37 ;;
		38 | b38 | grch38 | hg38) GU_BUILD=38 ;;
		*)
			echo "ERROR: --grch must be 37 or 38" >&2
			exit 2
			;;
	esac
	GU_TARGET=${TARGET_INPUT:-${GU_TARGET:-1kg}}
	[[ $GU_TARGET =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && $GU_TARGET != "." && $GU_TARGET != ".." ]] || {
		echo "ERROR: target name must contain only letters, numbers, '.', '_' or '-', and must not be '.' or '..'" >&2
		exit 2
	}
	if [[ $METHOD == phyml || $METHOD == ibdmix || $METHOD == trace ]]; then
		mkdir -p "$GU_ANALYSIS_ROOT/jobs"
		local result_env=$GU_ANALYSIS_ROOT/jobs/gu-target.env result_env_part saved_env
		saved_env=$result_env
		[[ -s $saved_env ]] || saved_env=$GU_ANALYSIS_ROOT/gu-target.env
		if [[ -s $saved_env ]]; then
			local saved_target
			saved_target=$(sed -n 's/^export GU_TARGET=//p' "$saved_env")
			[[ -z $saved_target || $saved_target == "$GU_TARGET" ]] || {
				echo "ERROR: $GU_ANALYSIS_ROOT belongs to target=$saved_target; use a separate --dir-out for target=$GU_TARGET" >&2
				return 2
			}
		fi
		result_env_part=$(mktemp "$GU_ANALYSIS_ROOT/jobs/.gu-target.XXXXXX")
		{
			printf '# Saved cohort context after temporary inputs are cleaned.\n'
			printf 'export GU_TARGET=%q\nexport GU_BUILD=%q\n' "$GU_TARGET" "$([[ $METHOD == phyml ]] && printf 37 || printf '%s' "$GU_BUILD")"
			printf 'export GU_ANALYSIS_ROOT=%q\nexport GU_PUBLISHED_ROOT=%q\n' "$GU_ANALYSIS_ROOT" "$GU_PUBLISHED_ROOT"
			if [[ ${GU_YGB_DIRECT:-0} == 1 || ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
				printf 'export GU_YGB_PGEN_PREPARED=1\nexport GU_YGB_RESULTS_ROOT=%q\n' "$GU_YGB_RESULTS_ROOT"
			elif [[ ${GU_FILTERED_TARGET:-0} == 1 ]]; then
				printf 'export GU_FILTERED_TARGET=1\n'
			fi
		} >"$result_env_part"
		mv -f "$result_env_part" "$result_env"
	fi
	# GWAS build describes the original leads; all sequences and LD use GRCh37.
	if [[ $LOCI_FORMAT == cojo ]]; then
		COJO_SOURCE_BUILD=$GU_BUILD
		cojo_key=$(
			python3 - "$LOCI_INPUT" "$COJO_SOURCE_BUILD" "$PHYML_WINDOW_BP_INPUT" <<'PYKEY'
import hashlib,sys
from pathlib import Path
p=Path(sys.argv[1]); print(p.name+'.'+hashlib.sha256(p.read_bytes()+('gwas-lead-v1|'+'|'.join(sys.argv[2:])).encode()).hexdigest()[:12])
PYKEY
		)
		cojo_out="$GU_ANALYSIS_ROOT/$OUTPUT_MODULE/inputs/$cojo_key"
		python3 "$F/phyml.py" input --input "$LOCI_INPUT" --output "$cojo_out" --build "$COJO_SOURCE_BUILD" --window "$PHYML_WINDOW_BP_INPUT" --chain "${GU_COJO_CHAIN:?runtime configuration required}"
		export GU_PHYML_LEAD_TABLE="$cojo_out/gwas_leads.GRCh37.tsv"
		LOCI_INPUT="$cojo_out/search_windows.GRCh37.bed"
		LOCI_FORMAT=bed
		GU_BUILD=37
	fi
	if [[ -n $TARGET_DIR_INPUT ]]; then
		GU_TARGET_GEN_PREFIX=$TARGET_DIR_INPUT
		GU_TARGET_ROOT=${GU_TARGET_ROOT:-$(dirname -- "$(dirname -- "$GU_TARGET_GEN_PREFIX")")}
	else
		GU_TARGET_ROOT=${GU_TARGET_ROOT:-$GU_REF_ROOT/$GU_TARGET/$GU_BUILD}
		local resolved_pfile_subdir=pfile
		[[ $GU_TARGET != ygb ]] || resolved_pfile_subdir=imp
		GU_TARGET_GEN_PREFIX=${GU_TARGET_DIR:-${GU_TARGET_GEN_PREFIX:-$GU_TARGET_ROOT/$resolved_pfile_subdir/chr}}
	fi

	# Target inputs
	# PFILE is the primary target format. Methods which require VCF receive a
	# single-run VCF under the analysis temporary directory. Indexed VCFs are reused
	# directly where supported.  The explicit chrX.male.vcf.gz sibling remains available as a
	# validated VCF input when a chrX.male pfile is absent.
	GU_TARGET_NATIVE_VCF_PREFIX=${GU_TARGET_NATIVE_VCF_PREFIX-$GU_TARGET_ROOT/vcf/chr}
	GU_TARGET_DIR=$GU_TARGET_GEN_PREFIX
	archaic_build_root_var=GU_ARCHAIC${GU_BUILD}_ROOT
	GU_ARCHAIC_ROOT=${GU_ARCHAIC_ROOT:-${!archaic_build_root_var:-$GU_REF_ROOT/archaic/$GU_BUILD/vcf}}
	GU_SAMPLE_PANEL=${SAMPLE_PANEL_INPUT:-${GU_SAMPLE_PANEL:-}}
	GU_ARG_DIR=${ARG_DIR_INPUT:-${GU_ARG_DIR:-$GU_TARGET_ROOT/arg.tsinfer}}
	if [[ $METHOD == phyml && -z $LOCI_INPUT && -z $CHR_INPUT ]]; then
		LOCI_INPUT=${GU_DEFAULT_LOCI:-$GU_FILES_ROOT/gu.$GU_BUILD.bed}
	fi

	GU_LOCI_FILE=""
	GU_LOCI_CORE_FILE=""
	GU_LOCI_MAP_FILE=""
	GU_LOCI_FLANK_BP=0
	GU_REGION_TMP_ROOT=""
	GU_TARGET_TMP_DIR=""
	gu_cleanup_region_tmp() {
		[[ -n ${GU_REGION_TMP_ROOT:-} && -d $GU_REGION_TMP_ROOT ]] || return 0
		case "$GU_REGION_TMP_ROOT" in
			"${TMPDIR:-$DIR_RUNTIME_TMP}"/gu-regions.*) rm -rf -- "$GU_REGION_TMP_ROOT" ;;
			*) echo "WARNING: refusing to remove unexpected GU region temp path: $GU_REGION_TMP_ROOT" >&2 ;;
		esac
	}
	gu_cleanup_target_tmp() {
		[[ -n ${GU_TARGET_TMP_DIR:-} && -d $GU_TARGET_TMP_DIR ]] || return 0
		local tmp_base=$GU_RUN_TMP_ROOT parent
		case "$GU_TARGET_TMP_DIR" in
			"$tmp_base"/*/*/run.*)
				parent=$(dirname -- "$GU_TARGET_TMP_DIR")
				rm -rf -- "$GU_TARGET_TMP_DIR"
				while [[ $parent == "$tmp_base"/* ]]; do
					rmdir -- "$parent" 2>/dev/null || break
					parent=$(dirname -- "$parent")
				done
				rmdir -- "$tmp_base" 2>/dev/null || true
				;;
			*) echo "WARNING: refusing to remove unexpected GU target temp path: $GU_TARGET_TMP_DIR" >&2 ;;
		esac
	}
	gu_cleanup_all_tmp() {
		gu_cleanup_region_tmp
		gu_cleanup_target_tmp
	}
	gu_cleanup_on_signal() {
		local signal=${1:?} code=1
		case "$signal" in HUP) code=129 ;; INT) code=130 ;; TERM) code=143 ;; esac
		trap - EXIT HUP INT TERM
		# MPI and TRACE can create new process groups. Stop the invocation's
		# dedicated scope, including those workers, without touching other jobs.
		if [[ ${GU_MEMORY_CGROUP:-} == */gu-memory-*.scope ]]; then
			systemctl --user stop --no-block "${GU_MEMORY_CGROUP##*/}" 2>/dev/null || true
		fi
		gu_cleanup_all_tmp
		exit "$code"
	}
	trap gu_cleanup_all_tmp EXIT
	trap 'gu_cleanup_on_signal HUP' HUP
	trap 'gu_cleanup_on_signal INT' INT
	trap 'gu_cleanup_on_signal TERM' TERM
	if [[ -n $LOCI_INPUT ]]; then
		GU_REGION_TMP_ROOT=$(mktemp -d "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-regions.XXXXXX")
		tmp_core="$GU_REGION_TMP_ROOT/.core.bed"
		tmp_loci="$GU_REGION_TMP_ROOT/.analysis.bed"
		tmp_map="$GU_REGION_TMP_ROOT/.map.tsv"
		gu_normalize_loci "$LOCI_INPUT" "$tmp_core"
		GU_LOCI_FLANK_BP=$(python3 "$F/0.common.py" expand-loci --input "$tmp_core" --output "$tmp_loci" --map "$tmp_map" --flank "$LOCI_FLANK_INPUT" --build "$GU_BUILD")
		scope_key=$(gu_scope_id "$tmp_loci" "" "$LOCI_INPUT")
		scope_label=$(gu_scope_label "$tmp_loci" "" "$LOCI_INPUT")
		GU_LOCI_FILE="$GU_REGION_TMP_ROOT/$scope_key.bed"
		GU_LOCI_CORE_FILE="$GU_REGION_TMP_ROOT/$scope_key.core.bed"
		GU_LOCI_MAP_FILE="$GU_REGION_TMP_ROOT/$scope_key.map.tsv"
		mv -f "$tmp_loci" "$GU_LOCI_FILE"
		mv -f "$tmp_core" "$GU_LOCI_CORE_FILE"
		mv -f "$tmp_map" "$GU_LOCI_MAP_FILE"
		GU_CHRS=$(gu_loci_chrs "$GU_LOCI_FILE")
	elif [[ -n $CHR_INPUT ]]; then
		GU_CHRS=$(gu_normalize_chrs "$CHR_INPUT")
		[[ -n $GU_CHRS ]] || {
			echo "ERROR: --chr produced an empty chromosome list" >&2
			exit 2
		}
		scope_key=$(gu_scope_id "" "$GU_CHRS")
		scope_label=$(gu_scope_label "" "$GU_CHRS")
	else
		GU_CHRS=${GU_CHRS:-}
		[[ -n $GU_CHRS ]] && GU_CHRS=$(gu_normalize_chrs "$GU_CHRS")
		scope_key=$(gu_scope_id "" "$GU_CHRS")
		scope_label=$(gu_scope_label "" "$GU_CHRS")
	fi
	if [[ $METHOD == ibdmix ]]; then
		if [[ ${GU_YGB_PGEN_PREPARED:-0} == 1 || ${GU_YGB_DIRECT:-0} == 1 ]]; then
			IBDMIX_PROFILE=${IBDMIX_PROFILE:-multi_reference}
			IBDMIX_REFS=${IBDMIX_REFS:-Altai Chagyr Denisova3 Denisova25 Vindija}
			IBDMIX_AFR_DENISOVAN_FILTER=0
			[[ $IBDMIX_PROFILE == multi_reference && $IBDMIX_AFR_DENISOVAN_FILTER == 0 && $GU_BUILD == 37 ]] || {
				echo "ERROR: prepared YGB IBDmix requires GRCh37, profile=multi_reference and IBDMIX_AFR_DENISOVAN_FILTER=0; no AFR5 control cohort is supplied" >&2
				return 2
			}
			IBDMIX_REFS=$(python3 "$F/ibdmix.py" normalize-refs "$IBDMIX_REFS") || return $?
			for ygb_reference in $IBDMIX_REFS; do
				case "$ygb_reference" in Altai | Altai.2013 | Chagyr | Vindija | Denisova3 | Denisova.2013 | Denisova25) ;;
					*)
						echo "ERROR: unsupported IBDmix reference; see --archaic-gen in README" >&2
						return 2
						;;
				esac
			done
			export IBDMIX_AFR_DENISOVAN_FILTER
			echo "[GU YGB] Exploratory archaic reference matches, not confirmed lineage assignments; African Denisova3 subtraction is OFF. Keep a fixed cohort across chromosomes and references; separate sample batches change IBDmix frequencies."
		fi
		IBDMIX_PROFILE=${IBDMIX_PROFILE:-multi_reference}
		IBDMIX_REFS=${IBDMIX_REFS:-Altai Chagyr Denisova3 Denisova25 Vindija}
		IBDMIX_REFS=$(python3 "$F/ibdmix.py" normalize-refs "$IBDMIX_REFS") || exit $?
		export IBDMIX_PROFILE IBDMIX_REFS
		if [[ $IBDMIX_PROFILE != custom ]]; then
			[[ $GU_BUILD == 37 ]] || {
				echo "ERROR: built-in IBDmix reference masks require GRCh37; other builds need IBDMIX_PROFILE=custom and excluded-site masks" >&2
				exit 2
			}
		fi
		if [[ $IBDMIX_PROFILE == custom && -z ${IBDMIX_MASK_DIR:-} ]]; then
			echo "ERROR: custom IBDmix requires IBDMIX_MASK_DIR" >&2
			exit 2
		fi
		read -r -a ibdmix_precheck_chrs <<<"${GU_CHRS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X}"
		read -r -a ibdmix_precheck_refs <<<"$IBDMIX_REFS"
		ibdmix_mask_args=(--root "${IBDMIX_MASK_ROOT:-$(dirname -- "$GU_ARCHAIC_ROOT")/mask}"
		--archaic-root "$GU_ARCHAIC_ROOT" --chroms "${ibdmix_precheck_chrs[@]}" --refs "${ibdmix_precheck_refs[@]}")
		[[ -z ${IBDMIX_MASK_DIR:-} ]] || ibdmix_mask_args+=(--custom-masks "$IBDMIX_MASK_DIR")
		# Check the whole request before spawning chromosome workers or exporting VCFs.
		python3 "$F/ibdmix.py" check-masks "${ibdmix_mask_args[@]}" || exit $?
	fi
	if [[ $METHOD == trace ]]; then
		trace_precheck_chrs=${GU_CHRS:-"1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X"}
		[[ -d $GU_ARG_DIR ]] || {
			echo "ERROR: TRACE ARG directory is missing: $GU_ARG_DIR; build it with 1.arg.sh build" >&2
			exit 2
		}
		if [[ " $trace_precheck_chrs " == *" X "* && -s ${GU_TARGET_GEN_PREFIX}X.male.psam && -s $GU_ARG_DIR/chrX.sample_map.tsv ]]; then
			python3 "$F/arg.py" input --psam "${GU_TARGET_GEN_PREFIX}X.male.psam" --sample-map "$GU_ARG_DIR/chrX.sample_map.tsv"
		fi
		trace_refgen_method='' trace_refgen_format=native trace_refgen_root=$GU_ARG_DIR
		if [[ -s $GU_ARG_DIR/ARG_TRACE_BUILD.tsv ]]; then
			trace_refgen_method=$(awk -F'\t' '$1=="method"{print $2;exit}' "$GU_ARG_DIR/ARG_TRACE_BUILD.tsv")
			trace_refgen_format=trace
			trace_refgen_root=$(cd -- "$GU_ARG_DIR/../.." && pwd -P)
		elif [[ -s $GU_ARG_DIR/ARG_TSINFER_BUILD.txt ]]; then
			trace_refgen_method=tsinfer
		fi
		if [[ -n $trace_refgen_method && ${GU_ARG_CHECKED:-0} != 1 ]]; then
			echo "[GU CHECK] ARG check first: method=$trace_refgen_method format=$trace_refgen_format root=$trace_refgen_root"
			env GU_ARG_DIR="$trace_refgen_root" GU_ARG_METHOD="$trace_refgen_method" GU_ARG_FORMAT="$trace_refgen_format" \
				GU_TARGET_ROOT="$GU_TARGET_ROOT" GU_TARGET_VCF_DIR="$GU_TARGET_ROOT/vcf" \
				GU_TARGET_GEN_PREFIX="$GU_TARGET_GEN_PREFIX" GU_SAMPLE_PANEL="$GU_SAMPLE_PANEL" \
				GU_BUILD="$GU_BUILD" GU_CHRS="$trace_precheck_chrs" bash "$F/arg.sh" trace_check check
			export GU_ARG_CHECKED=1
		fi
		for c in $trace_precheck_chrs; do
			if ! find -L "$GU_ARG_DIR" -maxdepth 1 -type f \( -name '*.trees' -o -name '*.tsz' \) -print 2>/dev/null |
				awk -v c="$c" 'BEGIN{IGNORECASE=1;found=0}{b=$0;gsub(/.*\//,"",b);if(b~("(^|[^A-Za-z0-9])chr"c"([^A-Za-z0-9]|$)")||b~("(^|[^A-Za-z0-9])"c"([^A-Za-z0-9]|$)"))found=1}END{exit !found}'; then
				echo "ERROR: TRACE requires a TRACE-format full-chromosome ARG for chr$c under $GU_ARG_DIR; build it with 1.arg.sh build (add --format trace for needle)" >&2
				exit 2
			fi
		done
	fi

	GU_SCOPE_KEY=$scope_key
	GU_SCOPE_ID=$scope_label
	GU_SCOPE_LABEL=$scope_label
	GU_CHRX_TARGET_MODE=none
	GU_CHRXY_EXTRACT_BED=""
	if [[ " $GU_CHRS " == *" X "* ]]; then
		if [[ -n $GU_LOCI_FILE ]]; then
			GU_CHRX_TARGET_MODE=$(gu_classify_chrx_loci "$GU_LOCI_FILE" "$GU_BUILD") || exit 2
		else
			GU_CHRX_TARGET_MODE=male
		fi
	fi
	GU_CHRX_MALE_ONLY=0
	GU_CHRX_PAR_DIPLOID=0
	[[ $GU_CHRX_TARGET_MODE != male ]] || GU_CHRX_MALE_ONLY=1
	[[ $GU_CHRX_TARGET_MODE != par ]] || GU_CHRX_PAR_DIPLOID=1
	if ((GU_CHRX_PAR_DIPLOID)); then
		[[ -n $GU_REGION_TMP_ROOT && -n $GU_LOCI_FILE ]] || {
			echo "ERROR: chrXY routing is valid only for a PAR-scoped --loci request" >&2
			exit 2
		}
		GU_CHRXY_EXTRACT_BED=$GU_REGION_TMP_ROOT/${scope_key}.chrxy-extract.bed
		gu_make_chrxy_extract_bed "$GU_LOCI_FILE" "$GU_CHRXY_EXTRACT_BED" "$GU_BUILD" || exit 2
	fi
	GU_TARGET_NAMESPACE=$GU_TARGET

	# Command orchestration
	# Command orchestration deliberately sits outside every method implementation.
	# Each worker re-enters gu.sh with exactly one native analysis unit, so the
	# method scripts and their scientific/output contracts remain unchanged.
	gu_command_action() {
		printf '%s\n' "${ACTION:-run}"
	}

	gu_command_orchestration_enabled() {
		local action
		action=$(gu_command_action)
		case "$METHOD:$action" in
			phyml:run | ibdmix:run | trace:run | trace:extract | trace:infer | trace:segments) return 0 ;;
			*) return 1 ;;
		esac
	}

	gu_command_output() {
		local unit_label=$1 request_units=$2 override=""
		case "$METHOD" in
			phyml) override=${PHYML_OUT:-} ;;
			ibdmix) override=${IBDMIX_OUT:-} ;;
			trace) override=${TRACE_OUT:-} ;;
		esac
		local result
		result=$(gu_chr_result_dir "$GU_ANALYSIS_ROOT" "$METHOD" "$unit_label" "$override" "$request_units")
		printf '%s\n' "$result"
	}

	gu_write_analysis_unit_cmd() {
		local request_units=$1 unit_label=$2 kind=$3 chr=$4 core_start=${5:-} core_end=${6:-} locus=${7:-}
		local out cmd cmd_tmp unit_bed bed_tmp worker_action output_var=""
		local -a cmd_args
		out=$(gu_command_output "$unit_label" "$request_units")
		mkdir -p "$out"

		worker_action=$(gu_command_action)
		cmd_args=("$ROOT/gu.sh" "$OUTPUT_MODULE")
		if [[ -n $ACTION ]]; then cmd_args+=("$worker_action"); fi
		case "$kind" in
			locus)
				unit_bed=$out/$unit_label.bed
				bed_tmp=$unit_bed.tmp.$$
				printf '%s\t%s\t%s\t%s\n' "$chr" "$core_start" "$core_end" "$locus" >"$bed_tmp"
				;;
			loci_chr)
				unit_bed=$out/${scope_label}.bed
				bed_tmp=$unit_bed.tmp.$$
				awk -F'\t' -v c="$chr" 'BEGIN{OFS="\t"}$1==c{print}' "$GU_LOCI_CORE_FILE" >"$bed_tmp"
				[[ -s $bed_tmp ]] || {
					rm -f "$bed_tmp"
					echo "ERROR: no loci available for chr$chr" >&2
					return 2
				}
				;;
			request_loci)
				unit_bed=$out/${scope_label}.bed
				bed_tmp=$unit_bed.tmp.$$
				cp "$GU_LOCI_CORE_FILE" "$bed_tmp"
				;;
			chromosome | request) unit_bed="" ;;
			*)
				echo "ERROR: internal command unit kind is invalid: $kind" >&2
				return 2
				;;
		esac
		if [[ -n $unit_bed ]]; then
			if [[ -s $unit_bed ]] && cmp -s "$bed_tmp" "$unit_bed"; then rm -f "$bed_tmp"; else mv -f "$bed_tmp" "$unit_bed"; fi
			cmd_args+=(--loci "$unit_bed" --loci-format bed --loci-flank "$LOCI_FLANK_INPUT")
		else
			cmd_args+=(--chr "$chr")
		fi
		cmd_args+=(--grch "$GU_BUILD")
		cmd_args+=(--memory-cap "$MEMORY_CAP_INPUT" --resource-guard "$GU_RESOURCE_GUARD")
		# Save the canonical CLI. The resolved output root is exported below.
		cmd_args+=(--target "$GU_TARGET" --dir-target "$GU_TARGET_GEN_PREFIX")
		if [[ -n $GU_KEEP_PSAM ]]; then
			cmd_args+=(--keep-psam "$GU_KEEP_PSAM")
		else
			[[ -z $GU_KEEP ]] || cmd_args+=(--keep "$GU_KEEP")
		fi
		[[ $GU_MALE_ONLY != 1 ]] || cmd_args+=(--keep-males)
		case "$METHOD" in
			phyml)
				cmd_args+=(--phyml-run "$RUN_INPUT" --plot-phy "$PLOT_PHY_INPUT" --replace "$REPLACE_PHYML_INPUT"
					--phyml-ld-r2 "$PHYML_LD_R2_INPUT" --phyml-window-bp "$PHYML_WINDOW_BP_INPUT"
					--phyml-jobs "$PHYML_JOBS_INPUT" --phyml-region-mode "$PHYML_REGION_MODE_INPUT")
				output_var=PHYML_OUT
				;;
			ibdmix)
				cmd_args+=(--ibdmix-run "$RUN_INPUT" --replace "$REPLACE_IBDMIX_INPUT" --archaic-path "$GU_ARCHAIC_ROOT" --archaic-gen "${IBDMIX_REFS// /,}")
				output_var=IBDMIX_OUT
				;;
			trace)
				cmd_args+=(--trace-run "$RUN_INPUT" --replace "$REPLACE_TRACE_INPUT" --trace-loci-mode "$TRACE_LOCI_MODE_INPUT" --dir-arg "$GU_ARG_DIR")
				output_var=TRACE_OUT
				;;
		esac
		# A unit command is already the leaf worker. Keep it attached to the local
		# scheduler (or an HPC scheduler) instead of recursively launching itself.
		cmd_args+=(--foreground TRUE)
		[[ -z ${GU_SAMPLE_PANEL:-} ]] || cmd_args+=(--sample-panel "$GU_SAMPLE_PANEL")

		cmd=$out/$unit_label.cmd
		cmd_tmp=$cmd.tmp.$$
		{
			printf '#!/usr/bin/env bash\nset -euo pipefail\n'
			printf 'export GU_CMD_WORKER=1\n'
			[[ -z ${GU_YGB_EFFECTIVE_JOBS:-} ]] || printf 'export GU_PREP_MEMORY_MB=%q\n' "$GU_PREP_MEMORY_MB"
			[[ -z $GU_KEEP_PSAM ]] || printf 'export GU_KEEP_PSAM_SHA256=%q\n' "$GU_KEEP_PSAM_SHA256"
			[[ -z ${PHYML_ANCESTRAL_VCF_DIR:-} ]] || printf 'export PHYML_ANCESTRAL_VCF_DIR=%q\n' "$PHYML_ANCESTRAL_VCF_DIR"
			[[ ${GU_FILTERED_TARGET:-0} != 1 ]] || printf 'export GU_FILTERED_TARGET=1\n'
			if [[ ${GU_YGB_DIRECT:-0} == 1 ]]; then
				printf 'export GU_YGB_DIRECT=1\nexport GU_YGB_PGEN_PREFIX=%q\nexport GU_YGB_SOURCE=%q\nexport GU_YGB_RESULTS_ROOT=%q\n' "$GU_YGB_PGEN_PREFIX" "$GU_YGB_SOURCE" "$GU_YGB_RESULTS_ROOT"
			fi
			if [[ $METHOD == phyml ]]; then
				printf 'export GU_PHYML_LEAD_TABLE=%q\n' "${GU_PHYML_LEAD_TABLE:?}"
				printf 'export PHYML_TREE_TIMEOUT=%q\nexport PHYML_TREE_CPUS=%q\n' "${PHYML_TREE_TIMEOUT:-0}" "${PHYML_TREE_CPUS:-1}"
				for gpu_option in PHYML_TREE_SEED PHYML_GPU_BIN PHYML_GPU_DEVICE; do
					[[ -z ${!gpu_option:-} ]] || printf 'export %s=%q\n' "$gpu_option" "${!gpu_option}"
				done
			fi
			if [[ $METHOD == trace ]]; then
				for gpu_option in TRACE_GPU_HOME TRACE_GPU_DEVICE TRACE_JOB_EXTRACT TRACE_JOB_INFER TRACE_JOB_SUMMARIZE TRACE_GROUP_SIZE TRACE_SEED; do
					[[ -z ${!gpu_option:-} ]] || printf 'export %s=%q\n' "$gpu_option" "${!gpu_option}"
				done
			fi
			if [[ $METHOD == ibdmix ]]; then
				for gpu_option in IBDMIX_PREPARE_BIN IBDMIX_PREPARE_THREADS IBDMIX_HTSLIB_PREFIX; do
					[[ -z ${!gpu_option:-} ]] || printf 'export %s=%q\n' "$gpu_option" "${!gpu_option}"
				done
				if [[ $IBDMIX_BACKEND == cuda ]]; then
					printf 'export IBDMIX_GPU_BIN=%q\n' "${IBDMIX_GPU_BIN:-$GU_SOFT/ibdmix-gpu/ibdmix-gpu}"
					for gpu_option in IBDMIX_GPU_DEVICE IBDMIX_GPU_NODES IBDMIX_GPU_MAX_NODES IBDMIX_GPU_BATCH_SITES IBDMIX_GPU_EVENTS; do
						[[ -z ${!gpu_option:-} ]] || printf 'export %s=%q\n' "$gpu_option" "${!gpu_option}"
					done
				fi
				printf 'export IBDMIX_X_PROFILE=%q\nexport IBDMIX_X_MINOR_ALLELE_COUNT=%q\n' "${IBDMIX_X_PROFILE:-nonpar-v2}" "${IBDMIX_X_MINOR_ALLELE_COUNT:-1}"
				printf 'export IBDMIX_PROFILE=%q\nexport IBDMIX_REFS=%q\n' "$IBDMIX_PROFILE" "$IBDMIX_REFS"
				printf 'export GU_BATCH_ID=%q\n' "$GU_BATCH_ID"
				printf 'export IBDMIX_AFR_DENISOVAN_FILTER=%q\nexport IBDMIX_MASK_DIR=%q\n' "0" "${IBDMIX_MASK_DIR:-}"
			fi
			printf 'export GU_ANALYSIS_ROOT=%q\n' "$GU_ANALYSIS_ROOT"
			printf 'export GU_PUBLISHED_ROOT=%q\n' "$GU_PUBLISHED_ROOT"
			if [[ ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
				printf 'export GU_YGB_PGEN_PREPARED=1\nexport GU_YGB_RESULTS_ROOT=%q\n' "$GU_YGB_RESULTS_ROOT"
				printf 'export GU_YGB_PHASE_CHECKED=%q\n' "${GU_YGB_PHASE_CHECKED:-0}"
				printf 'export GU_TARGET_ROOT=%q\nexport GU_TARGET_NATIVE_VCF_PREFIX=%q\n' "$GU_TARGET_ROOT" "$GU_TARGET_NATIVE_VCF_PREFIX"
				printf 'export GU_BUILD_CHECK_INPUT=%q\nexport GU_NORMALIZE_SAMPLE_PANEL=%q\n' "${GU_BUILD_CHECK_INPUT:-}" "${GU_NORMALIZE_SAMPLE_PANEL:-$GU_SAMPLE_PANEL}"
				printf 'export GU_YGB_SCORED_SAMPLE_PANEL=%q\n' "${GU_YGB_SCORED_SAMPLE_PANEL:-}"
				[[ $METHOD != ibdmix ]] || printf 'export IBDMIX_MASK_ROOT=%q\n' "${IBDMIX_MASK_ROOT:-$(dirname -- "$GU_ARCHAIC_ROOT")/mask}"
			fi
			[[ -z $output_var ]] || printf 'export %s=%q\n' "$output_var" "$out"
			printf 'exec'
			printf ' %q' "${cmd_args[@]}"
			printf '\n'
		} >"$cmd_tmp"
		chmod +x "$cmd_tmp"
		if [[ -s $cmd ]] && cmp -s "$cmd_tmp" "$cmd"; then rm -f "$cmd_tmp"; else mv -f "$cmd_tmp" "$cmd"; fi
		printf '%s\n' "$cmd"
	}

	gu_completed_analysis_cmd_output() {
		local out=$1 cmd=${2:-} final
		case "$METHOD" in
			phyml)
				[[ $REPLACE_PHYML_INPUT == FALSE ]] || return 1
				python3 "$F/phyml.py" cache check "$cmd" --archaic-root "$GU_ARCHAIC_ROOT" || return 1
				printf '%s\n' "$out/final/gwas_loci.tsv"
				;;
			ibdmix)
				[[ $REPLACE_IBDMIX_INPUT == FALSE ]] || return 1
				# Validate original inputs and content-based cohort identity before
				# rebuilding disposable YGB exports. Exit 2 refuses incompatible
				# calls with a different contract before spending hours on preparation.
				python3 "$F/ibdmix.py" resume check "$cmd"
				;;
			*) return 1 ;;
		esac
	}

	gu_run_one_analysis_cmd() {
		local cmd=$1 out base log err rc completed_output="" defer=${GU_PUBLICATION_DEFERRED:-0}
		out=$(dirname -- "$cmd")
		base=$(basename -- "$cmd" .cmd)
		log=$out/$base.log
		err=$out/$base.err
		if [[ $METHOD == ibdmix ]]; then
			mkdir -p "$GU_ANALYSIS_ROOT/logs"
			log=$GU_ANALYSIS_ROOT/logs/${out##*/}.log
			err=$GU_ANALYSIS_ROOT/logs/${out##*/}.err
		fi
		if completed_output=$(gu_completed_analysis_cmd_output "$out" "$cmd"); then
			rm -f "$err"
			printf '[GU CMD] SKIP unit=%s reason=output_complete final=%s\n' "$base" "$completed_output" >&2
			return 0
		else
			rc=$?
			if ((rc > 1)); then
				printf 'ERROR: %s resume validation failed; see console for the changed input or parameter\n' "$base" >"$err"
				printf '[GU CMD] FAIL unit=%s exit=%s reason=resume_validation detail=%s\n' "$base" "$rc" "$err" >&2
				return "$rc"
			fi
		fi
		rm -f "$err"
		[[ $METHOD != phyml ]] || rm -f "$out/.phyml.locus.complete.json"
		printf '[GU CMD] START unit=%s cmd=%s\n' "$base" "$cmd" >&2
		[[ $METHOD != phyml ]] || defer=1
		if SCRIPT_CONSOLE_ACTIVE=1 GU_PUBLICATION_DEFERRED=$defer bash "$cmd" 2>&1 | tee "$log"; then
			if [[ $METHOD == phyml ]]; then
				# tee has closed the worker log. Seal intact outputs before publication
				# removes materialized files, and archive the receipt with the results.
				if python3 "$F/phyml.py" cache seal "$cmd" --archaic-root "$GU_ARCHAIC_ROOT" &&
					python3 "$F/0.common.py" results publish --published "$GU_PUBLISHED_ROOT" --work "$GU_ANALYSIS_ROOT" --method "$METHOD" --run "$out" &&
					python3 "$F/0.common.py" results compact --published "$GU_PUBLISHED_ROOT" --method "$METHOD" --run "$out"; then
					:
				else
					rc=$?
					printf 'ERROR: phyml completion/publication failed for %s\n' "$base" >"$err"
					printf '[GU CMD] FAIL unit=%s exit=%s detail=%s\n' "$base" "$rc" "$err" >&2
					return "$rc"
				fi
			fi
			printf '[GU CMD] DONE unit=%s log=%s\n' "$base" "$log" >&2
			return 0
		else
			rc=$?
		fi
		printf 'ERROR: %s unit %s failed with exit=%s\nERROR: log=%s\n' "$METHOD" "$base" "$rc" "$log" >"$err"
		printf '[GU CMD] FAIL unit=%s exit=%s detail=%s\n' "$base" "$rc" "$err" >&2
		return "$rc"
	}

	gu_run_analysis_cmds_local() {
		local list=$1 jobs=$2 cmd pid status=0
		local -a pids=() active=()
		local pending_list=""
		if [[ $METHOD == phyml && $REPLACE_PHYML_INPUT == FALSE ]]; then
			pending_list=$(mktemp)
			echo "[GU CMD] CHECK scanning completed loci before scheduling"
			if ! python3 "$F/phyml.py" cache partition "$list" --pending "$pending_list" --archaic-root "$GU_ARCHAIC_ROOT"; then
				rm -f "$pending_list"
				return 1
			fi
			list=$pending_list
		elif [[ $METHOD == phyml ]]; then
			echo '[GU CMD] RESUME reused=0 skipped=0'
		fi
		while IFS= read -r cmd; do
			[[ -s $cmd ]] || continue
			gu_run_one_analysis_cmd "$cmd" &
			pids+=("$!")
			while ((${#pids[@]} >= jobs)); do
				active=()
				for pid in ${pids[@]+"${pids[@]}"}; do
					if kill -0 "$pid" 2>/dev/null; then
						active+=("$pid")
					else
						# wait -n can lose already-finished siblings and return 127
						# when several cached/short units complete together.
						if ! wait "$pid"; then status=1; fi
					fi
				done
				pids=(${active[@]+"${active[@]}"})
				if ((${#pids[@]} >= jobs)); then sleep 0.2; fi
			done
		done <"$list"
		for pid in ${pids[@]+"${pids[@]}"}; do
			if ! wait "$pid"; then status=1; fi
		done
		[[ -z $pending_list ]] || rm -f "$pending_list"
		((status == 0)) || {
			echo "ERROR: one or more $METHOD command files failed; see per-unit .err/.log files" >&2
			return 1
		}
	}

	gu_orchestrate_analysis_cmds() {
		local request_units cmd_root list list_tmp chr core_start core_end analysis_start analysis_end locus flank unit_label unit_kind
		local command_chrs=$GU_CHRS effective_jobs=$GU_UNIT_JOBS
		[[ -z ${GU_YGB_EFFECTIVE_JOBS:-} ]] || effective_jobs=$GU_YGB_EFFECTIVE_JOBS
		if [[ -z $GU_LOCI_MAP_FILE && -z $command_chrs ]]; then
			case "$METHOD" in
				ibdmix) command_chrs="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X" ;;
				trace) command_chrs="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X" ;;
			esac
		fi
		if [[ -n $GU_LOCI_MAP_FILE ]]; then
			case "$METHOD" in
				phyml | ibdmix)
					request_units=$(awk 'END{print (NR > 0 ? NR - 1 : 0)}' "$GU_LOCI_MAP_FILE")
					unit_kind=locus
					;;
				phyml | trace)
					request_units=$(awk -F'\t' 'NR>1&&!seen[$1]++{n++}END{print n+0}' "$GU_LOCI_MAP_FILE")
					unit_kind=loci_chr
					;;
			esac
		else
			request_units=$(awk '{print NF}' <<<"$command_chrs")
			unit_kind=chromosome
		fi
		if [[ $METHOD == trace ]]; then
			request_units=1; effective_jobs=1
			if [[ -n $GU_LOCI_MAP_FILE ]]; then unit_kind=request_loci; else unit_kind=request; fi
		fi
		((request_units > 0)) || {
			echo "ERROR: no $METHOD analysis units selected" >&2
			return 2
		}
		((effective_jobs <= request_units)) || effective_jobs=$request_units
		cmd_root=$GU_ANALYSIS_ROOT/jobs/$OUTPUT_DIR_MODULE
		mkdir -p "$cmd_root"
		list=$cmd_root/${scope_label}.cmd.list
		if [[ $METHOD == ibdmix ]]; then
			list=$cmd_root/cmd.list
			local cmd_list_lock
			exec {cmd_list_lock}>"$cmd_root/.cmd.list.lock"
			flock -n "$cmd_list_lock" || { echo "ERROR: another IBDmix request owns $list" >&2; return 2; }
		fi
		list_tmp=$list.tmp.$$
		: >"$list_tmp"
		echo "[GU CMD] CHECK preparing $request_units units and checking completion receipts"
		if [[ $unit_kind == request || $unit_kind == request_loci ]]; then
			gu_write_analysis_unit_cmd 1 "$scope_label" "$unit_kind" "$command_chrs" >>"$list_tmp"
		elif [[ $unit_kind == locus ]]; then
			while IFS=$'\t' read -r chr core_start core_end analysis_start analysis_end locus flank; do
				unit_label=$(gu_locus_unit_label "$GU_LOCI_MAP_FILE" "$chr" "$core_start" "$core_end" "$locus")
				gu_write_analysis_unit_cmd "$request_units" "$unit_label" locus "$chr" "$core_start" "$core_end" "$locus" >>"$list_tmp"
			done < <(awk 'NR>1' "$GU_LOCI_MAP_FILE")
		elif [[ $unit_kind == loci_chr ]]; then
			while IFS= read -r chr; do
				unit_label=chr${chr}_${scope_label}
				gu_write_analysis_unit_cmd "$request_units" "$unit_label" loci_chr "$chr" >>"$list_tmp"
			done < <(awk -F'\t' 'NR>1&&!seen[$1]++{print $1}' "$GU_LOCI_MAP_FILE")
		else
			for chr in $command_chrs; do
				unit_label=chr$chr
				gu_write_analysis_unit_cmd "$request_units" "$unit_label" chromosome "$chr" >>"$list_tmp"
			done
		fi
		mv -f "$list_tmp" "$list"
		echo "[GU CMD] created=$request_units list=$list"
		if [[ $GU_RUN_CMD == FALSE ]]; then
			echo "[GU CMD] run_cmd=FALSE; generated command files only"
			[[ -z ${cmd_list_lock:-} ]] || exec {cmd_list_lock}>&-
			return 0
		fi
		echo "[GU CMD] run_cmd=TRUE mode=local jobs=$effective_jobs"
		local result=0
		gu_run_analysis_cmds_local "$list" "$effective_jobs" || result=$?
		[[ -z ${cmd_list_lock:-} ]] || exec {cmd_list_lock}>&-
		((result == 0)) || return "$result"
	}

	gu_launch_analysis_request_background() {
		GU_PUBLICATION_DEFERRED=1
		local log_root stamp base log pid_file status_file pid cmd_list job_pattern
		local runner
		log_root=$GU_ANALYSIS_ROOT/logs/$OUTPUT_DIR_MODULE
		[[ $METHOD != ibdmix ]] || log_root=$GU_ANALYSIS_ROOT/logs
		cmd_list=$GU_ANALYSIS_ROOT/jobs/$OUTPUT_DIR_MODULE/${scope_label}.cmd.list
		[[ $METHOD != ibdmix ]] || cmd_list=$GU_ANALYSIS_ROOT/jobs/$OUTPUT_DIR_MODULE/cmd.list
		mkdir -p "$log_root"
		stamp=$(date '+%Y%m%d-%H%M%S')
		# METHOD-specific roots allow different modules to run concurrently.  The
		# launcher PID suffix also prevents collisions between two identical requests
		# submitted during the same second.
		base=$log_root/${OUTPUT_MODULE}.${scope_label}.${stamp}.$$.background
		log=$base.log
		pid_file=$base.pid
		status_file=$base.status
		runner='status_file=$1; group_kill=$2; shift 2
write_status(){
  tmp_status=${status_file}.tmp.$$
  printf "%s" "$1" > "$tmp_status"
  mv -f -- "$tmp_status" "$status_file"
}
cancel_run(){
  signal=$1; code=$2
  write_status "state\tcancelled\nsignal\t${signal}\nexit_code\t${code}\nfinished_at\t$(date -Is)\n"
  trap - HUP INT TERM
  if [[ $group_kill == 1 ]]; then
    kill -"$signal" -- "-$$" 2>/dev/null || true
  elif [[ -n ${child_pid:-} ]]; then
    kill -"$signal" "$child_pid" 2>/dev/null || true
  fi
  exit "$code"
}
trap "cancel_run HUP 129" HUP
trap "cancel_run INT 130" INT
trap "cancel_run TERM 143" TERM
tmp_status=${status_file}.tmp.$$
printf "state\trunning\npid\t%s\nstarted_at\t%s\n" "$$" "$(date -Is)" > "$tmp_status"
mv -f -- "$tmp_status" "$status_file"
"$@" &
child_pid=$!
wait "$child_pid"; rc=$?
tmp_status=${status_file}.tmp.$$
printf "state\tfinished\nexit_code\t%s\nfinished_at\t%s\n" "$rc" "$(date -Is)" > "$tmp_status"
mv -f -- "$tmp_status" "$status_file"
exit "$rc"'
		if command -v setsid >/dev/null 2>&1; then
			nohup setsid bash -c "$runner" gu-background "$status_file" 1 \
				bash "$ROOT/gu.sh" "${GU_ORIGINAL_ARGS[@]}" --foreground TRUE \
				</dev/null >"$log" 2>&1 &
		else
			nohup bash -c "$runner" gu-background "$status_file" 0 \
				bash "$ROOT/gu.sh" "${GU_ORIGINAL_ARGS[@]}" --foreground TRUE \
				</dev/null >"$log" 2>&1 &
		fi
		pid=$!
		printf '%s\n' "$pid" >"$pid_file"
		disown "$pid" 2>/dev/null || true
		job_pattern="gu.sh $METHOD"
		echo "Starting background GU $METHOD ($scope_label). Log: $log"
		echo "PID: $pid"
		[[ $METHOD == ibdmix ]] || printf 'Command list: %q\n' "$cmd_list"
		printf "Job: pgrep -af '%s'\n" "$job_pattern"
		if command -v setsid >/dev/null 2>&1; then
			printf 'Kill PID %s and all workers: kill -- -%s\n' "$pid" "$pid"
		else
			printf 'Kill PID %s: kill %s\n' "$pid" "$pid"
		fi
		printf 'PID file: %q\n' "$pid_file"
		printf 'Status: %q\n' "$status_file"
	}

	if gu_command_orchestration_enabled && [[ ${GU_CMD_WORKER:-0} != 1 && $GU_RUN_CMD == TRUE && $GU_FOREGROUND == FALSE ]]; then
		gu_launch_analysis_request_background
		exit $?
	fi

	if gu_command_orchestration_enabled && [[ ${GU_CMD_WORKER:-0} != 1 ]]; then
		gu_orchestrate_analysis_cmds
		if [[ $GU_RUN_CMD == TRUE && ${ACTION:-run} == run && ${GU_KEEP_SCRATCH:-0} != 1 ]]; then
			python3 "$F/cleanup.py" --analysis-root "$(dirname -- "$GU_PUBLISHED_ROOT")" --work "$GU_PUBLISHED_ROOT" --apply --quiet ||
				echo 'WARNING: GU scratch cleanup deferred; results are complete.' >&2
		fi
		exit $?
	fi
	# Saved .cmd files and scheduler workers must share the same early check.
	# Rebuild the request from this invocation, never trust a stale command's flags.
	if [[ $METHOD == ibdmix && ${ACTION:-run} == run && ${GU_CMD_WORKER:-0} == 1 && ${GU_YGB_DIRECT:-0} == 1 && -z $GU_LOCI_FILE && $GU_CHRS =~ ^([1-9]|1[0-9]|2[0-2]|X)$ ]]; then
		worker_resume_cmd=$(gu_write_analysis_unit_cmd 1 "chr$GU_CHRS" chromosome "$GU_CHRS")
		worker_resume_dir=$(dirname -- "$worker_resume_cmd")
		if completed_output=$(gu_completed_analysis_cmd_output "$worker_resume_dir" "$worker_resume_cmd"); then
			printf '[GU CMD] SKIP unit=chr%s reason=output_complete final=%s\n' "$GU_CHRS" "$completed_output"
			exit 0
		else
			resume_status=$?
			((resume_status == 1)) || exit "$resume_status"
		fi
	fi

	USES_TARGET=0
	case "$METHOD" in
		phyml | ibdmix | trace) USES_TARGET=1 ;;
	esac

	declare -A GU_TARGET_SOURCE=() GU_TARGET_INDEX=() GU_TARGET_PVAR=() GU_TARGET_PSAM=() GU_TARGET_FORMAT=()
	GU_TARGET_GEN_FORMAT=""
	GU_TARGET_BUILD_SOURCE=""
	GU_TARGET_BUILD_FORMAT=""
	GU_CHECK_LOG=""

	# Target validation
	gu_check_log() { printf '[GU CHECK] %s\n' "$*" | tee -a "$GU_CHECK_LOG"; }
	gu_check_fail() {
		gu_check_log "ERROR: $*" >&2
		exit 2
	}
	gu_detect_target_chr() {
		local c=$1 base native_base native_provenance_ok=0 pvar=""
		base=$(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" "$c")
		if [[ ${GU_YGB_DIRECT:-0} == 1 ]]; then
			base=$GU_YGB_PGEN_PREFIX$c
			[[ -s $base.pgen && -s $base.psam ]] || return 4
			for pvar in "$base.pvar" "$base.pvar.zst"; do [[ -s $pvar ]] && break; done
			[[ -s $pvar ]] || return 4
			GU_DETECT_FORMAT=pfile GU_DETECT_SOURCE=$base GU_DETECT_INDEX="" GU_DETECT_PVAR=$pvar GU_DETECT_PSAM=$base.psam
			return 0
		fi
		if [[ ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
			# The preparation receipt certifies this exact export. A neighbouring
			# pfile must not silently replace it, including for male chrX.
			native_base=$GU_TARGET_NATIVE_VCF_PREFIX$c
			[[ $c != X ]] || native_base+=.male
			[[ -s $native_base.vcf.gz ]] || return 3
			[[ -s $native_base.vcf.gz.tbi ]] || return 3
			GU_DETECT_FORMAT=vcf
			GU_DETECT_SOURCE=$native_base.vcf.gz
			GU_DETECT_INDEX=$native_base.vcf.gz.tbi
			GU_DETECT_PVAR=""
			GU_DETECT_PSAM=""
			return 0
		fi
		# IBDmix autosomes prefer the target directory's native VCF below,
		# avoiding a whole-chromosome pfile export. Preserve chrX routing.
		if [[ ($METHOD != ibdmix || $c == X || ${GU_FILTERED_TARGET:-0} == 1) && -s $base.pgen && -s $base.psam ]]; then
			for pvar in "$base.pvar" "$base.pvar.zst"; do [[ -s $pvar ]] && break; done
			[[ -s $pvar ]] || return 4
			GU_DETECT_FORMAT=pfile
			GU_DETECT_SOURCE=$base
			GU_DETECT_INDEX=""
			GU_DETECT_PVAR=$pvar
			GU_DETECT_PSAM=$base.psam
			return 0
		fi
		if [[ $c == X && ${GU_CHRX_TARGET_MODE:-male} == male && -n ${GU_TARGET_NATIVE_VCF_PREFIX:-} ]]; then
			native_base=${GU_TARGET_NATIVE_VCF_PREFIX}X.male
			if [[ -s $native_base.vcf.gz ]]; then
				if [[ -s $native_base.vcf.gz.tbi ]]; then
					GU_DETECT_INDEX=$native_base.vcf.gz.tbi
				elif [[ -s $native_base.vcf.gz.csi ]]; then
					GU_DETECT_INDEX=$native_base.vcf.gz.csi
				else
					return 3
				fi
				GU_DETECT_FORMAT=vcf
				GU_DETECT_SOURCE=$native_base.vcf.gz
				GU_DETECT_PVAR=""
				GU_DETECT_PSAM=""
				return 0
			fi
		fi
		if [[ $c != X && -n ${GU_TARGET_NATIVE_VCF_PREFIX:-} ]]; then
			native_base=$GU_TARGET_NATIVE_VCF_PREFIX$c
			if [[ -s $native_base.vcf.gz ]]; then
				if [[ -s $native_base.vcf.gz.tbi ]]; then
					GU_DETECT_INDEX=$native_base.vcf.gz.tbi
				elif [[ -s $native_base.vcf.gz.csi ]]; then
					GU_DETECT_INDEX=$native_base.vcf.gz.csi
				else
					native_base=""
				fi
				# IBDmix consumes the target native VCF directly. Other methods require
				# a matching import record when a pfile is also present.
				if [[ -n $native_base ]]; then
					if [[ $METHOD == ibdmix || ! -s $base.pgen ]]; then
						native_provenance_ok=1
					elif [[ -s $base.log ]] && grep -Fqx "  --vcf $native_base.vcf.gz" "$base.log"; then
						native_provenance_ok=1
						for pvar in "$base.pvar" "$base.pvar.zst"; do [[ -s $pvar ]] && break; done
						[[ -s $pvar ]] || pvar=""
					elif [[ ${GU_TRUST_NATIVE_TARGET_VCF:-0} == 1 ]]; then
						native_provenance_ok=1
					fi
				fi
				if ((native_provenance_ok)); then
					GU_DETECT_FORMAT=vcf
					GU_DETECT_SOURCE=$native_base.vcf.gz
					GU_DETECT_PVAR=$pvar
					[[ -z $pvar ]] && GU_DETECT_PSAM="" || GU_DETECT_PSAM=$base.psam
					return 0
				fi
			fi
		fi
		if [[ $c == X && ${GU_CHRX_TARGET_MODE:-male} == par && -s $base.pgen && -s $base.psam ]]; then
			for pvar in "$base.pvar" "$base.pvar.zst"; do [[ -s $pvar ]] && break; done
			[[ -s $pvar ]] || return 4
			GU_DETECT_FORMAT=pfile
			GU_DETECT_SOURCE=$base
			GU_DETECT_INDEX=""
			GU_DETECT_PVAR=$pvar
			GU_DETECT_PSAM=$base.psam
			return 0
		fi
		if [[ -s $base.vcf.gz ]]; then
			if [[ -s $base.vcf.gz.tbi ]]; then
				GU_DETECT_INDEX=$base.vcf.gz.tbi
			elif [[ -s $base.vcf.gz.csi ]]; then
				GU_DETECT_INDEX=$base.vcf.gz.csi
			else
				return 3
			fi
			GU_DETECT_FORMAT=vcf
			GU_DETECT_SOURCE=$base.vcf.gz
			GU_DETECT_PVAR=""
			GU_DETECT_PSAM=""
			return 0
		fi
		if [[ -s $base.pgen && -s $base.psam ]]; then
			for pvar in "$base.pvar" "$base.pvar.zst"; do [[ -s $pvar ]] && break; done
			[[ -s $pvar ]] || return 4
			GU_DETECT_FORMAT=pfile
			GU_DETECT_SOURCE=$base
			GU_DETECT_INDEX=""
			GU_DETECT_PVAR=$pvar
			GU_DETECT_PSAM=$base.psam
			return 0
		fi
		return 1
	}

	if ((USES_TARGET)); then
		target_tmp_parent=$GU_RUN_TMP_ROOT/$GU_TARGET_NAMESPACE/$GU_BUILD
		mkdir -p "$target_tmp_parent"
		GU_TARGET_TMP_DIR=$(mktemp -d "$target_tmp_parent/run.XXXXXX")
		GU_TARGET_VCF_DIR="$GU_TARGET_TMP_DIR/vcf"
		GU_METHOD_LOG_DIR=$GU_ANALYSIS_ROOT/logs/$OUTPUT_DIR_MODULE
		[[ $METHOD != ibdmix ]] || GU_METHOD_LOG_DIR=$GU_ANALYSIS_ROOT/logs
		mkdir -p "$GU_METHOD_LOG_DIR" "$GU_TARGET_VCF_DIR"
		GU_CHECK_LOG="$GU_METHOD_LOG_DIR/${OUTPUT_MODULE}.${GU_SCOPE_ID}.log"
		: >"$GU_CHECK_LOG"
		gu_check_log "method=$METHOD action=${ACTION:-run}"
		gu_check_log "GRCH=$GU_BUILD"
		[[ -z $GU_LOCI_FILE ]] || gu_check_log "loci core=$GU_LOCI_CORE_FILE analysis=$GU_LOCI_FILE flank_bp=$GU_LOCI_FLANK_BP"
		gu_check_log "target=$GU_TARGET_NAMESPACE"
		gu_check_log "target genotype prefix=$GU_TARGET_GEN_PREFIX"
		[[ -z ${GU_TARGET_NATIVE_VCF_PREFIX:-} ]] || gu_check_log "native target VCF prefix=$GU_TARGET_NATIVE_VCF_PREFIX (autosomes chrN; male X chrX.male; run temp uses symlinks)"
		((GU_CHRX_MALE_ONLY == 0)) || gu_check_log "chrX default=male-only haploid non-PAR; PFILE preferred=$(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" X)"
		((GU_CHRX_PAR_DIPLOID == 0)) || gu_check_log "chrX locus contract=PAR diploid; source=$(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" X); PLINK PAR1/PAR2 export=internal chrX.vcf.gz"
		[[ $METHOD == trace || -d $GU_ARCHAIC_ROOT ]] || gu_check_fail "archaic reference root is missing: $GU_ARCHAIC_ROOT"
		gu_check_log "archaic reference root=$GU_ARCHAIC_ROOT$([[ $METHOD == trace ]] && printf ' (not used by %s)' "${METHOD^^}")"

		if [[ -n $GU_CHRS ]]; then
			TARGET_CHECK_CHRS=$GU_CHRS
		else
			TARGET_CHECK_CHRS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X"
		fi
		mapfile -t target_check_array < <(tr ' ' '\n' <<<"$TARGET_CHECK_CHRS" | awk 'NF&&!seen[$1]++')
		((${#target_check_array[@]})) || gu_check_fail "target chromosome list is empty"
		if [[ " $TARGET_CHECK_CHRS " == *" X "* && $GU_CHRX_TARGET_MODE == none ]]; then
			GU_CHRX_TARGET_MODE=male
			GU_CHRX_MALE_ONLY=1
			gu_check_log "chrX default=male-only haploid non-PAR; PFILE preferred=$(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" X)"
		fi
		GU_BUILD_CHECK_CHR=${GU_BUILD_CHECK_CHR:-1}
		for c in "${target_check_array[@]}"; do
			if gu_detect_target_chr "$c"; then :; else
				rc=$?
				case "$rc" in
					3) gu_check_fail "VCF .tbi/.csi index missing for $(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" "$c").vcf.gz" ;;
					4) gu_check_fail "incomplete pfile trio for $(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" "$c")" ;;
					*) gu_check_fail "target chr$c not found; expected $(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" "$c").vcf.gz or $(gu_target_genotype_base "$GU_TARGET_GEN_PREFIX" "$c").{pgen,pvar,psam}" ;;
				esac
			fi
			if [[ ${GU_FILTERED_TARGET:-0} == 1 && $GU_DETECT_FORMAT != pfile ]]; then gu_check_fail "--keep/--keep-males require PGEN/PSAM inputs"; fi
			GU_TARGET_SOURCE[$c]=$GU_DETECT_SOURCE
			GU_TARGET_INDEX[$c]=${GU_DETECT_INDEX:-}
			GU_TARGET_PVAR[$c]=$GU_DETECT_PVAR
			GU_TARGET_PSAM[$c]=$GU_DETECT_PSAM
			GU_TARGET_FORMAT[$c]=$GU_DETECT_FORMAT
			if [[ $c == X && $GU_DETECT_FORMAT == pfile && ${GU_YGB_DIRECT:-0} != 1 ]]; then
				if ((GU_CHRX_PAR_DIPLOID)); then
					gu_validate_chrxy_pfile "$GU_DETECT_SOURCE" "$GU_BUILD" | tee -a "$GU_CHECK_LOG" || gu_check_fail "invalid chrXY target pfile: $GU_DETECT_SOURCE"
				else
					gu_validate_chrx_male_pfile "$GU_DETECT_SOURCE" "$GU_BUILD" | tee -a "$GU_CHECK_LOG" || gu_check_fail "invalid chrX.male target pfile: $GU_DETECT_SOURCE"
				fi
			fi
			if [[ $c == "$GU_BUILD_CHECK_CHR" ]]; then
				if [[ -n $GU_DETECT_PVAR ]]; then
					GU_TARGET_BUILD_SOURCE=$GU_DETECT_PVAR
					GU_TARGET_BUILD_FORMAT=pfile
				else
					GU_TARGET_BUILD_SOURCE=$GU_DETECT_SOURCE
					GU_TARGET_BUILD_FORMAT=$GU_DETECT_FORMAT
				fi
			fi
			gu_check_log "modern genome file chr$c=$GU_DETECT_SOURCE format=$GU_DETECT_FORMAT"
		done
		if [[ -z ${GU_TARGET_SOURCE[$GU_BUILD_CHECK_CHR]:-} ]]; then
			if gu_detect_target_chr "$GU_BUILD_CHECK_CHR"; then
				GU_TARGET_SOURCE[$GU_BUILD_CHECK_CHR]=$GU_DETECT_SOURCE
				GU_TARGET_INDEX[$GU_BUILD_CHECK_CHR]=${GU_DETECT_INDEX:-}
				GU_TARGET_PVAR[$GU_BUILD_CHECK_CHR]=$GU_DETECT_PVAR
				GU_TARGET_PSAM[$GU_BUILD_CHECK_CHR]=$GU_DETECT_PSAM
				GU_TARGET_FORMAT[$GU_BUILD_CHECK_CHR]=$GU_DETECT_FORMAT
				if [[ -n $GU_DETECT_PVAR ]]; then
					GU_TARGET_BUILD_SOURCE=$GU_DETECT_PVAR
					GU_TARGET_BUILD_FORMAT=pfile
				else
					GU_TARGET_BUILD_SOURCE=$GU_DETECT_SOURCE
					GU_TARGET_BUILD_FORMAT=$GU_DETECT_FORMAT
				fi
				gu_check_log "build-check genome file chr$GU_BUILD_CHECK_CHR=$GU_DETECT_SOURCE format=$GU_DETECT_FORMAT"
			else
				GU_BUILD_CHECK_CHR=${target_check_array[0]}
				if [[ -n ${GU_TARGET_PVAR[$GU_BUILD_CHECK_CHR]:-} ]]; then
					GU_TARGET_BUILD_SOURCE=${GU_TARGET_PVAR[$GU_BUILD_CHECK_CHR]}
					GU_TARGET_BUILD_FORMAT=pfile
				else
					GU_TARGET_BUILD_SOURCE=${GU_TARGET_SOURCE[$GU_BUILD_CHECK_CHR]}
					GU_TARGET_BUILD_FORMAT=${GU_TARGET_FORMAT[$GU_BUILD_CHECK_CHR]}
				fi
				gu_check_log "WARNING: chr1 is unavailable; build check will use requested chr$GU_BUILD_CHECK_CHR"
			fi
		fi
		target_formats=$(for c in "${target_check_array[@]}"; do printf '%s\n' "${GU_TARGET_FORMAT[$c]}"; done | sort -u | paste -sd+ -)
		GU_TARGET_GEN_FORMAT=$target_formats
		gu_check_log "target genotype format=${GU_TARGET_GEN_FORMAT^^}; build-check format=${GU_TARGET_BUILD_FORMAT^^}"

		if [[ -z $GU_SAMPLE_PANEL ]]; then
			target_parent=$(dirname -- "$GU_TARGET_GEN_PREFIX")
			for candidate in "$target_parent/samples.txt" "$(dirname -- "$target_parent")/samples.txt"; do
				if [[ -s $candidate ]]; then
					GU_SAMPLE_PANEL=$candidate
					break
				fi
			done
		fi
		GU_SAMPLE_PANEL_SOURCE_CHR=$GU_BUILD_CHECK_CHR
		if [[ ${GU_TARGET_FORMAT[$GU_SAMPLE_PANEL_SOURCE_CHR]:-} != pfile ]]; then
			for c in "${target_check_array[@]}"; do
				if [[ ${GU_TARGET_FORMAT[$c]} == pfile ]]; then
					GU_SAMPLE_PANEL_SOURCE_CHR=$c
					break
				fi
			done
		fi
		if [[ -z $GU_SAMPLE_PANEL && ${GU_TARGET_FORMAT[$GU_SAMPLE_PANEL_SOURCE_CHR]:-} == pfile ]]; then
			GU_SAMPLE_PANEL="$GU_TARGET_TMP_DIR/samples.txt"
			awk 'BEGIN{FS="[[:space:]]+";OFS="\t"}
      NR==1{for(i=1;i<=NF;i++){x=toupper($i);sub(/^#/,"",x);if(x=="IID"||x=="SAMPLE")id=i;if(x=="SEX")sex=i}if(!id||!sex){print "ERROR: pfile PSAM needs IID and SEX columns" > "/dev/stderr";exit 2};print "sample","sex";next}
      NF{print $id,$sex}' "${GU_TARGET_PSAM[$GU_SAMPLE_PANEL_SOURCE_CHR]}" >"$GU_SAMPLE_PANEL" || gu_check_fail "could not derive sample/sex metadata from ${GU_TARGET_PSAM[$GU_SAMPLE_PANEL_SOURCE_CHR]}"
		fi
		if [[ -n $GU_SAMPLE_PANEL ]]; then
			gu_check_log "sample metadata=$GU_SAMPLE_PANEL"
		elif [[ $METHOD == phyml ]]; then
			gu_check_log "WARNING: sample metadata was not found; phyml will infer chrX haploidy from GT width when possible"
		elif [[ $METHOD == trace ]]; then
			gu_check_log "sample metadata was not found; TRACE will use VCF/tree sample identities"
		else
			gu_check_fail "$METHOD requires sample metadata; use --sample-panel FILE or place samples.txt beside the target files"
		fi
		if ((GU_CHRX_MALE_ONLY)) && [[ ${GU_TARGET_FORMAT[X]:-} == vcf ]]; then
			[[ -n $GU_SAMPLE_PANEL && -s $GU_SAMPLE_PANEL ]] || gu_check_fail "native chrX.male.vcf.gz input requires --sample-panel with sample and sex columns"
			gu_validate_chrx_male_vcf "${GU_TARGET_SOURCE[X]}" "$GU_BUILD" "${GU_YGB_SCORED_SAMPLE_PANEL:-$GU_SAMPLE_PANEL}" | tee -a "$GU_CHECK_LOG" || gu_check_fail "invalid chrX.male target VCF: ${GU_TARGET_SOURCE[X]}"
			gu_check_log "native chrX.male VCF contract=PASS: ${GU_TARGET_SOURCE[X]}"
		fi
		if ((GU_CHRX_PAR_DIPLOID)) && [[ ${GU_TARGET_FORMAT[X]:-} != pfile ]]; then
			gu_check_fail "PAR-scoped chrX loci require the PLINK2 chrXY pfile so PAR1/PAR2 and sex-aware ploidy are preserved"
		fi
		gu_check_log "preflight file check=PASS; log=$GU_CHECK_LOG"
	else
		GU_TARGET_VCF_DIR=${GU_TARGET_VCF_DIR:-$GU_TARGET_ROOT/vcf}
		if [[ $METHOD != ygb && -z $GU_SAMPLE_PANEL ]]; then
			GU_SAMPLE_PANEL=$GU_TARGET_ROOT/samples.txt
		fi
	fi

	[[ -z $YGB_HAP_ROOT_INPUT ]] || export YGB_HAP_ROOT=$YGB_HAP_ROOT_INPUT
	[[ -z $YGB_TYPED_ROOT_INPUT ]] || export YGB_TYPED_ROOT=$YGB_TYPED_ROOT_INPUT
	[[ -z $YGB_WORK_INPUT ]] || export YGB_WORK=$YGB_WORK_INPUT
	[[ -z $YGB_THREADS_INPUT ]] || export YGB_THREADS=$YGB_THREADS_INPUT
	[[ -z $YGB_REF_FASTA_INPUT ]] || export YGB_REF_FASTA=$YGB_REF_FASTA_INPUT
	[[ -z $YGB_KEEP_INPUT ]] || export YGB_KEEP=$YGB_KEEP_INPUT
	[[ -z $YGB_1KG_VCF_DIR_INPUT ]] || export YGB_1KG_VCF_DIR=$YGB_1KG_VCF_DIR_INPUT
	[[ -z $YGB_VCF_OUT_INPUT ]] || export YGB_VCF_OUT=$YGB_VCF_OUT_INPUT
	[[ -z $YGB_ARG_VCF_OUT_INPUT ]] || export YGB_ARG_VCF_OUT=$YGB_ARG_VCF_OUT_INPUT
	[[ -z $YGB_BATCH_SIZE_INPUT ]] || export GU_BATCH_SIZE=$YGB_BATCH_SIZE_INPUT
	[[ -z $YGB_ANCHORS_PER_GROUP_INPUT ]] || export GU_ANCHORS_PER_GROUP=$YGB_ANCHORS_PER_GROUP_INPUT
	[[ -z $YGB_ANCHOR_LIST_INPUT ]] || export GU_ANCHOR_LIST=$YGB_ANCHOR_LIST_INPUT
	[[ -z $YGB_PANEL_CHR_INPUT ]] || export YGB_PANEL_CHR=$YGB_PANEL_CHR_INPUT

	export GU_DATA_ROOT GU_REF_ROOT GU_ANALYSIS_ROOT GU_SOFT GU_BUILD GU_TARGET GU_TARGET_NAMESPACE GU_TARGET_DIR GU_TARGET_ROOT GU_TARGET_VCF_DIR GU_TARGET_GEN_PREFIX GU_TARGET_NATIVE_VCF_PREFIX GU_TARGET_GEN_FORMAT GU_CHRX_MALE_ONLY GU_CHRX_PAR_DIPLOID GU_CHRX_TARGET_MODE GU_CHRXY_EXTRACT_BED
	export GU_TARGET_TMP_DIR
	export GU_ARCHAIC_ROOT GU_SAMPLE_PANEL GU_ARG_DIR GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE GU_LOCI_FLANK_BP GU_CHRS GU_SCOPE_ID GU_SCOPE_KEY GU_SCOPE_LABEL GU_CHECK_LOG GU_BUILD_CHECK_CHR
	export dir0="$GU_DATA_ROOT" dir_ref="$GU_REF_ROOT" dir_archaic="$GU_ARCHAIC_ROOT" dir_1kg="$GU_REF_ROOT/1kg/$GU_BUILD" GRCH="$GU_BUILD"

	export GU_RESULTS_R=${GU_RESULTS_R:-$ROOT/f/results.R}
	export GU_PHYML_R=${GU_PHYML_R:-$F/phyml.R}
	export RESULTS_RSCRIPT=${RESULTS_RSCRIPT:-$(command -v Rscript || printf Rscript)}
	unset R_LIBS R_LIBS_USER
	export BCFTOOLS_PLUGINS="${CONDA_PREFIX:-$GU_ENV_PREFIX}/libexec/bcftools"
	export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null

	PHE_F=${PHE_F:-$ROOT/f/phenotype.sh}
	[[ -s $PHE_F ]] || {
		echo "ERROR: missing shared helper: $PHE_F" >&2
		exit 2
	}
	# shellcheck source=f/phenotype.sh
	source "$PHE_F"

	# Genome-build validation
	# Use coordinate sentinels when pvars do not contain rsIDs.
	gu_check_grch_pvar_positions() {
		local src=$1 expected=$2 gold=${CHECK_GRCH_SNP_LIST:?runtime configuration required}
		local n37 n38 inferred expected_n
		[[ -s $src && -s $gold ]] || {
			echo "ERROR: positional GRCh check input is missing: pvar=$src gold=$gold" >&2
			return 2
		}
		read -r n37 n38 < <(awk 'BEGIN{FS="[[:space:]]+"}
    NR==FNR{if(FNR>1){c=$3;sub(/^chr/,"",c);b37[c SUBSEP $4]=1;b38[c SUBSEP $5]=1}next}
    /^#/||NF<2{next}
    {c=$1;sub(/^chr/,"",c);k=c SUBSEP $2
     if((k in b37)&&!s37[k]++)n37++
     if((k in b38)&&!s38[k]++)n38++}
    END{print n37+0,n38+0}' "$gold" <(phe_zcat "$src"))
		if ((n37 > n38)); then inferred=37; else inferred=38; fi
		if (((n37 < 2 && n38 < 2) || n37 == n38 || (n37 > n38 ? n37 - n38 : n38 - n37) < 2)); then
			echo "ERROR: positional GRCh check is inconclusive for $src (GRCh37 sentinels=$n37, GRCh38 sentinels=$n38)" >&2
			return 3
		fi
		expected_n=$(printf '%s' "$expected" | tr '[:upper:]' '[:lower:]')
		case "$expected_n" in 37 | b37 | grch37 | hg19) expected_n=37 ;; 38 | b38 | grch38 | hg38) expected_n=38 ;; *)
			echo "ERROR: invalid expected GRCh: $expected" >&2
			return 2
			;;
		esac
		[[ $inferred == "$expected_n" ]] || {
			echo "ERROR: configured GRCH=$expected_n but positional check inferred GRCH=$inferred from $src" >&2
			return 4
		}
		echo "POSITION CHECK: GRCh37 sentinels=$n37, GRCh38 sentinels=$n38; inferred GRCh$inferred from coordinate-ID pvar"
	}

	gu_target_vcf_conversion_record() {
		local c=$1 pbase=$2 pvar=$3 psam=$4
		local x_mode=diploid
		if [[ $c == X ]]; then
			if ((GU_CHRX_PAR_DIPLOID)); then
				x_mode=par_diploid_chrxy
			else
				x_mode=male_haploid_nonpar
			fi
		fi
		printf 'schema\t4\nformat\tpfile\nchromosome\t%s\nx_mode\t%s\n' "$c" "$x_mode"
		if [[ ${GU_FILTERED_TARGET:-0} == 1 ]]; then
			printf 'keep_sha256\t%s\nmale_only\t%s\n' "$(sha256sum "$GU_KEEP" | cut -d' ' -f1)" "$GU_MALE_ONLY"
		fi
		stat -c 'pgen\t%n:%s:%Y' "${pbase}.pgen"
		stat -c 'pvar\t%n:%s:%Y' "$pvar"
		stat -c 'psam\t%n:%s:%Y' "$psam"
		if [[ -n $GU_LOCI_FILE ]]; then
			printf 'loci_content\t%s\n' "$(cksum <"$GU_LOCI_FILE")"
		else
			printf 'loci\twhole_chromosome\n'
		fi
	}

	gu_target_native_vcf_record() {
		local c=$1 source=$2 index=$3
		if [[ ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
			python3 - "$GU_TARGET_ROOT" "$c" <<'PYCONTRACT'
import hashlib,json,sys
from pathlib import Path
name='.chr'+sys.argv[2]+('.male' if sys.argv[2]=='X' else '')+'.complete.json'
saved=json.loads((Path(sys.argv[1])/name).read_text())
print('schema\tygb-pgen-v1')
print('format\tvcf')
print('chromosome\t'+sys.argv[2])
print('preparation_contract_sha256\t'+hashlib.sha256(json.dumps(saved['contract'],sort_keys=True).encode()).hexdigest())
PYCONTRACT
			return
		fi
		printf 'schema\t4\nformat\tvcf\nchromosome\t%s\n' "$c"
		stat -Lc 'vcf\t%n:%s:%Y' "$source"
		stat -Lc 'index\t%n:%s:%Y' "$index"
	}

	gu_prepare_target_vcfs() {
		local c chr_tmp source prepared prepared_index dest src_index dest_index part_prefix info pbase pvar psam info_prefix meta meta_part need_pfile=0 extract_bed
		command -v bcftools >/dev/null 2>&1 || gu_check_fail "bcftools is required"
		if [[ ${GU_YGB_DIRECT:-0} == 1 ]]; then
			export GU_BUILD_CHECK_INPUT=${GU_BUILD_CHECK_INPUT:-$GU_TARGET_BUILD_SOURCE}
			local ygb_work=${DIR_RUNTIME_TMP}/gu-ygb-prepared/$GU_TARGET/$GU_YGB_SOURCE/$METHOD/$GU_SCOPE_KEY
			mkdir -p "$ygb_work"
			local -a ygb_args=(pgen-vcf --existing-pgen --ygb-pgen-root "$(dirname -- "$GU_YGB_PGEN_PREFIX")" --ygb-source "$GU_YGB_SOURCE"
				--chr "$GU_CHRS" --grch "$GU_BUILD" --keep "$GU_KEEP" --sample-panel "$GU_SAMPLE_PANEL" --dataset "$GU_TARGET"
				--ygb-work "$ygb_work" --ygb-results-root "$GU_YGB_RESULTS_ROOT" --ygb-max-export-samples "${YGB_MAX_EXPORT_SAMPLES:-2147483647}"
				--ygb-ref-fasta "${YGB_REF_FASTA:-$GU_REF_ROOT/1hgp/$GU_BUILD/GRCH$GU_BUILD.fasta.gz}" --ygb-threads "${GU_PREP_THREADS:-2}"
				--ygb-memory-mb "$GU_PREP_MEMORY_MB")
			[[ $GU_MALE_ONLY != 1 ]] || ygb_args+=(--keep-males)
			[[ $METHOD != phyml ]] || ygb_args+=(--ygb-require-phase true)
			if [[ -n $GU_LOCI_FILE ]]; then
				if [[ ! -f $ygb_work/request.bed ]] || ! cmp -s "$GU_LOCI_FILE" "$ygb_work/request.bed"; then cp "$GU_LOCI_FILE" "$ygb_work/request.bed"; fi
				ygb_args+=(--regions "$ygb_work/request.bed")
			fi
			if ! gu_run_ygb_preparation "$ygb_work" "${ygb_args[@]}" 2>&1 | tee -a "$GU_CHECK_LOG"; then
				tail -20 "$GU_CHECK_LOG" >&2
				gu_check_fail "YGB PGEN preparation failed"
			fi
			source "$ygb_work/gu-target.env"
			for c in "${target_check_array[@]}"; do
				source=$GU_TARGET_NATIVE_VCF_PREFIX$c
				[[ $c != X ]] || source+=.male
				GU_TARGET_FORMAT[$c]=vcf GU_TARGET_SOURCE[$c]=$source.vcf.gz GU_TARGET_INDEX[$c]=$source.vcf.gz.tbi
				GU_TARGET_PVAR[$c]="" GU_TARGET_PSAM[$c]=""
			done
		fi
		for c in "${target_check_array[@]}"; do [[ ${GU_TARGET_FORMAT[$c]} != pfile ]] || need_pfile=1; done
		if ((need_pfile)); then
			command -v plink2 >/dev/null 2>&1 || gu_check_fail "plink2 is required for pfile input"
			command -v tabix >/dev/null 2>&1 || gu_check_fail "tabix is required for pfile input"
		fi
		for c in "${target_check_array[@]}"; do
			chr_tmp=$GU_TARGET_TMP_DIR/chr$c
			mkdir -p "$chr_tmp"
			prepared=$chr_tmp/chr$c.vcf.gz
			dest=$GU_TARGET_VCF_DIR/chr$c.vcf.gz
			if [[ ${GU_TARGET_FORMAT[$c]} == vcf ]]; then
				source=${GU_TARGET_SOURCE[$c]}
				src_index=${GU_TARGET_INDEX[$c]}
				[[ -s $src_index ]] || gu_check_fail "VCF index disappeared: $src_index"
				if [[ $src_index == *.tbi ]]; then
					prepared_index=$prepared.tbi
					dest_index=$dest.tbi
				else
					prepared_index=$prepared.csi
					dest_index=$dest.csi
				fi
				gu_check_log "link native target VCF chr$c=$source -> $prepared (no data copy)"
				gu_link_if_needed "$source" "$prepared" || gu_check_fail "could not link target VCF $source -> $prepared"
				if [[ $prepared_index == "$prepared.tbi" ]]; then rm -f "$prepared.csi" "$dest.csi"; else rm -f "$prepared.tbi" "$dest.tbi"; fi
				gu_link_if_needed "$src_index" "$prepared_index" || gu_check_fail "could not link target VCF index $src_index -> $prepared_index"
				gu_link_if_needed "$prepared" "$dest" || gu_check_fail "could not link prepared target VCF $prepared -> $dest"
				if [[ $dest_index == "$dest.tbi" ]]; then rm -f "$dest.csi"; else rm -f "$dest.tbi"; fi
				gu_link_if_needed "$prepared_index" "$dest_index" || gu_check_fail "could not link prepared target VCF index $prepared_index -> $dest_index"
				meta=$chr_tmp/source.tsv
				meta_part=$chr_tmp/.source.$$
				gu_target_native_vcf_record "$c" "$source" "$src_index" >"$meta_part"
				mv -f "$meta_part" "$meta"
			else
				pbase=${GU_TARGET_SOURCE[$c]}
				pvar=${GU_TARGET_PVAR[$c]}
				psam=${GU_TARGET_PSAM[$c]}
				local -a pfile_args=(--pfile "$pbase")
				[[ $pvar != *.zst ]] || pfile_args+=(vzs)
				if [[ $c == X && $GU_CHRX_MALE_ONLY == 1 ]]; then
					gu_check_log "chrX PFILE is already haploid; each male contributes one non-PAR X haplotype"
				elif [[ $METHOD == phyml || $METHOD == trace ]]; then
					info_prefix=$chr_tmp/.pgen-info
					info=$(plink2 "${pfile_args[@]}" --pgen-info --out "$info_prefix" 2>&1) || {
						printf '%s\n' "$info" | tee -a "$GU_CHECK_LOG"
						gu_check_fail "plink2 --pgen-info failed for $pbase"
					}
					rm -f "$info_prefix.log"
					printf '%s\n' "$info" >>"$GU_CHECK_LOG"
					if printf '%s\n' "$info" | grep -Eqi 'no (hardcalls are explicitly phased|phased hardcalls)|phased hardcalls.*(no|absent)'; then
						gu_check_fail "$METHOD requires phased haplotypes, but $pbase has no phased hardcalls"
					fi
					printf '%s\n' "$info" | grep -Eqi 'explicitly phased hardcalls present|phased hardcalls.*present|phased hardcalls.*yes' || gu_check_fail "could not verify phased hardcalls in $pbase with plink2 --pgen-info"
				fi
				meta=$chr_tmp/source.tsv
				meta_part=$chr_tmp/.source.$$
				gu_target_vcf_conversion_record "$c" "$pbase" "$pvar" "$psam" >"$meta_part"
				part_prefix=$chr_tmp/.chr${c}.part.$$
				local -a extract_args=() sample_args=()
				[[ -z $GU_KEEP ]] || sample_args+=(--keep "$GU_KEEP")
				[[ $GU_MALE_ONLY != 1 ]] || sample_args+=(--keep-males)
				if [[ -n $GU_LOCI_FILE ]]; then
					extract_bed=$GU_LOCI_FILE
					[[ $c != X || $GU_CHRX_PAR_DIPLOID != 1 ]] || extract_bed=$GU_CHRXY_EXTRACT_BED
					extract_args=(--extract bed0 "$extract_bed")
					gu_check_log "convert loci from pfile chr$c=$pbase -> $prepared (single-run temporary VCF)"
				else
					gu_check_log "convert whole chromosome pfile chr$c=$pbase -> $prepared (single-run temporary VCF)"
				fi
				plink2 "${pfile_args[@]}" ${sample_args[@]+"${sample_args[@]}"} ${extract_args[@]+"${extract_args[@]}"} --threads "${GU_PREP_THREADS:-2}" --memory "${GU_PREP_MEMORY_MB:-2048}" --export vcf bgz id-paste=iid --out "$part_prefix" >>"$GU_CHECK_LOG" 2>&1 || gu_check_fail "pfile-to-VCF conversion failed for $pbase"
				tabix -f -p vcf "$part_prefix.vcf.gz" >>"$GU_CHECK_LOG" 2>&1 || gu_check_fail "VCF indexing failed for $part_prefix.vcf.gz"
				mv -f "$part_prefix.vcf.gz" "$prepared"
				mv -f "$part_prefix.vcf.gz.tbi" "$prepared.tbi"
				gu_link_if_needed "$prepared" "$dest" || gu_check_fail "could not link prepared target VCF $prepared -> $dest"
				gu_link_if_needed "$prepared.tbi" "$dest.tbi" || gu_check_fail "could not link prepared target VCF index $prepared.tbi -> $dest.tbi"
				mv -f "$meta_part" "$meta"
				rm -f "$part_prefix.log"
			fi
			bcftools view -h "$prepared" >/dev/null 2>&1 || gu_check_fail "unreadable prepared target VCF: $prepared"
			if [[ $c == X && $GU_CHRX_MALE_ONLY == 1 && ${GU_TARGET_FORMAT[$c]} == pfile ]]; then
				gu_validate_chrx_male_vcf "$prepared" "$GU_BUILD" "${GU_YGB_SCORED_SAMPLE_PANEL:-$GU_SAMPLE_PANEL}" | tee -a "$GU_CHECK_LOG" ||
					gu_check_fail "PLINK2 export did not preserve pure male haploid X: ${GU_TARGET_SOURCE[$c]}"
				gu_check_log "prepared chrX VCF contract=PASS: $prepared"
			fi
			gu_check_log "prepared modern genome chr$c=$prepared samples=$(bcftools query -l "$prepared" | awk 'NF{n++}END{print n+0}')"
		done
	}

	if ((USES_TARGET)); then
		gu_prepare_target_vcfs
		GU_BUILD_CHECK_INPUT=${GU_BUILD_CHECK_INPUT:-$GU_TARGET_BUILD_SOURCE}
		gu_check_log "verify modern genome build from $GU_BUILD_CHECK_INPUT"
		build_check_ok=0
		build_check_detail=$(mktemp "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-build-check.XXXXXX")
		if gu_check_build_cached "$GU_BUILD_CHECK_INPUT" "$GU_BUILD" "$GU_TARGET_BUILD_FORMAT" >"$build_check_detail" 2>&1; then
			cat "$build_check_detail" | tee -a "$GU_CHECK_LOG"
			build_check_ok=1
		else
			cat "$build_check_detail" | tee -a "$GU_CHECK_LOG" >&2
		fi
		rm -f "$build_check_detail"
		if ((! build_check_ok)); then
			gu_check_fail "modern target build check failed; see $GU_CHECK_LOG"
		fi
		gu_check_log "GRCH check=PASS; configured=$GU_BUILD; source=${GU_TARGET_SOURCE[$GU_BUILD_CHECK_CHR]}"
		gu_check_log "GRCH $GU_BUILD; modern genome prefix=$GU_TARGET_GEN_PREFIX (${GU_TARGET_GEN_FORMAT^^}); prepared=$GU_TARGET_VCF_DIR/chr*.vcf.gz"
	fi

	if [[ -z ${IBDMIX_RUNTIME:-} ]]; then IBDMIX_RUNTIME=$GU_SOFT/ibdmix; fi
		GU_REQUEST_CHRS=${GU_CHRS:-}
	if [[ -z $GU_REQUEST_CHRS ]]; then
		case "$METHOD" in
			ibdmix) GU_REQUEST_CHRS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X" ;;
			trace) GU_REQUEST_CHRS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X" ;;
		esac
	fi
	GU_REQUEST_SCOPE_KEY=$GU_SCOPE_KEY
	GU_REQUEST_SCOPE_LABEL=$scope_label
	GU_REQUEST_LOCI_FILE=$GU_LOCI_FILE
	GU_REQUEST_LOCI_CORE_FILE=$GU_LOCI_CORE_FILE
	GU_REQUEST_LOCI_MAP_FILE=$GU_LOCI_MAP_FILE
	if [[ -n $GU_REQUEST_LOCI_MAP_FILE ]]; then
		# Parentheses avoid awk parsing `print NR > ...` as output redirection.
		GU_REQUEST_UNIT_COUNT=$(awk 'END{print (NR > 0 ? NR - 1 : 0)}' "$GU_REQUEST_LOCI_MAP_FILE")
	else
		GU_REQUEST_UNIT_COUNT=$(awk '{print NF}' <<<"$GU_REQUEST_CHRS")
	fi
	PHYML_OUT_OVERRIDE=${PHYML_OUT:-}
	IBDMIX_OUT_OVERRIDE=${IBDMIX_OUT:-}
	TRACE_OUT_OVERRIDE=${TRACE_OUT:-}

	stage_loci_metadata() {
		local out=$1 tmp
		if [[ ${GU_FILTERED_TARGET:-0} == 1 ]]; then
			mkdir -p "$out/inputs"
			cp "$GU_SAMPLE_PANEL" "$out/inputs/sample.panel.tsv"
		fi
		[[ -n $GU_LOCI_FILE ]] || return 0
		mkdir -p "$out"
		tmp=$out/.request.loci.analysis.$$.bed
		cp "$GU_LOCI_FILE" "$tmp"
		gu_replace_if_changed "$tmp" "$out/request.loci.analysis.bed"
		tmp=$out/.request.loci.core.$$.bed
		cp "$GU_LOCI_CORE_FILE" "$tmp"
		gu_replace_if_changed "$tmp" "$out/request.loci.core.bed"
		tmp=$out/.request.loci.map.$$.tsv
		cp "$GU_LOCI_MAP_FILE" "$tmp"
		gu_replace_if_changed "$tmp" "$out/request.loci.map.tsv"
	}

	gu_replace_if_changed() {
		local tmp=$1 dest=$2
		if [[ ! -s $dest ]] || ! cmp -s "$tmp" "$dest"; then mv -f "$tmp" "$dest"; else rm -f "$tmp"; fi
	}

	use_staged_loci_metadata() {
		local out=$1
		[[ -n $GU_LOCI_FILE ]] || return 0
		GU_LOCI_FILE=$out/request.loci.analysis.bed
		GU_LOCI_CORE_FILE=$out/request.loci.core.bed
		GU_LOCI_MAP_FILE=$out/request.loci.map.tsv
		export GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE
	}

	gu_activate_chr() {
		local chr=$1
		GU_CHRS=$chr
		GU_SCOPE_KEY="${GU_REQUEST_SCOPE_KEY}.chr${chr}"
		GU_SCOPE_ID="chr${chr}"
		GU_UNIT_LABEL="chr${chr}"
		GU_OUTPUT_LAYOUT=per_chromosome
		GU_LOCUS_ID=""
		GU_LOCI_FILE=""
		GU_LOCI_CORE_FILE=""
		GU_LOCI_MAP_FILE=""
		export GU_CHRS GU_SCOPE_KEY GU_SCOPE_ID GU_UNIT_LABEL GU_OUTPUT_LAYOUT GU_LOCUS_ID GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE
	}

	gu_activate_locus() {
		local chr=$1 core_start=$2 core_end=$3 analysis_start=$4 analysis_end=$5 locus=$6 flank=$7 unit_label=$8
		local unit_key base tmp
		unit_key=$(printf '%s\n' "$chr|$core_start|$core_end|$locus" | cksum | awk '{print $1}')
		[[ -n ${GU_REGION_TMP_ROOT:-} ]] || {
			echo "ERROR: GU region temporary workspace is unavailable" >&2
			return 2
		}
		base=$GU_REGION_TMP_ROOT/${GU_REQUEST_SCOPE_KEY}.unit-${unit_key}
		mkdir -p "$(dirname -- "$base")"
		tmp=$base.analysis.tmp.$$
		printf '%s\t%s\t%s\t%s\n' "$chr" "$analysis_start" "$analysis_end" "$locus" >"$tmp"
		gu_replace_if_changed "$tmp" "$base.bed"
		tmp=$base.core.tmp.$$
		printf '%s\t%s\t%s\t%s\n' "$chr" "$core_start" "$core_end" "$locus" >"$tmp"
		gu_replace_if_changed "$tmp" "$base.core.bed"
		tmp=$base.map.tmp.$$
		printf 'chr\tcore_start\tcore_end\tanalysis_start\tanalysis_end\tlocus_id\tflank_bp\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
			"$chr" "$core_start" "$core_end" "$analysis_start" "$analysis_end" "$locus" "$flank" >"$tmp"
		gu_replace_if_changed "$tmp" "$base.map.tsv"
		GU_CHRS=$chr
		GU_SCOPE_KEY="${GU_REQUEST_SCOPE_KEY}.unit-${unit_key}"
		GU_SCOPE_ID=$unit_label
		GU_UNIT_LABEL=$unit_label
		GU_OUTPUT_LAYOUT=per_locus
		GU_LOCUS_ID=$locus
		GU_LOCI_FILE=$base.bed
		GU_LOCI_CORE_FILE=$base.core.bed
		GU_LOCI_MAP_FILE=$base.map.tsv
		export GU_CHRS GU_SCOPE_KEY GU_SCOPE_ID GU_UNIT_LABEL GU_OUTPUT_LAYOUT GU_LOCUS_ID GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE
	}

	# Analysis units
	# Group loci into one task per chromosome where requested.
	gu_activate_loci_chr() {
		local chr=$1 base tmp label
		[[ -n ${GU_REGION_TMP_ROOT:-} ]] || {
			echo "ERROR: GU region temporary workspace is unavailable" >&2
			return 2
		}
		base=$GU_REGION_TMP_ROOT/${GU_REQUEST_SCOPE_KEY}.group-chr${chr}
		mkdir -p "$(dirname -- "$base")"
		tmp=$base.analysis.tmp.$$
		awk -F'\t' -v c="$chr" 'BEGIN{OFS="\t"}$1==c{print}' "$GU_REQUEST_LOCI_FILE" >"$tmp"
		[[ -s $tmp ]] || {
			rm -f "$tmp"
			echo "ERROR: no loci for chr$chr" >&2
			return 2
		}
		gu_replace_if_changed "$tmp" "$base.bed"
		tmp=$base.core.tmp.$$
		awk -F'\t' -v c="$chr" 'BEGIN{OFS="\t"}$1==c{print}' "$GU_REQUEST_LOCI_CORE_FILE" >"$tmp"
		gu_replace_if_changed "$tmp" "$base.core.bed"
		tmp=$base.map.tmp.$$
		awk -F'\t' -v c="$chr" 'NR==1||$1==c' "$GU_REQUEST_LOCI_MAP_FILE" >"$tmp"
		gu_replace_if_changed "$tmp" "$base.map.tsv"
		label="chr${chr}_${GU_REQUEST_SCOPE_LABEL}"
		GU_CHRS=$chr
		GU_SCOPE_KEY="${GU_REQUEST_SCOPE_KEY}.group-chr${chr}"
		GU_SCOPE_ID=$label
		GU_UNIT_LABEL=$label
		GU_OUTPUT_LAYOUT=per_chromosome_loci
		GU_LOCUS_ID=""
		GU_LOCI_FILE=$base.bed
		GU_LOCI_CORE_FILE=$base.core.bed
		GU_LOCI_MAP_FILE=$base.map.tsv
		export GU_CHRS GU_SCOPE_KEY GU_SCOPE_ID GU_UNIT_LABEL GU_OUTPUT_LAYOUT GU_LOCUS_ID GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE
	}

	gu_output_for_unit() {
		local method=$1 override=${2:-}
		local result
		result=$(gu_chr_result_dir "$GU_ANALYSIS_ROOT" "$method" "$GU_UNIT_LABEL" "$override" "$GU_REQUEST_UNIT_COUNT")
		printf '%s\n' "$result"
	}

	run_per_analysis_unit() {
		local runner=$1 chr core_start core_end analysis_start analysis_end locus flank unit_label status=0
		local -a failed=()
		((GU_REQUEST_UNIT_COUNT > 0)) || {
			echo "ERROR: no analysis units selected for $METHOD" >&2
			return 2
		}
		if [[ -n $GU_REQUEST_LOCI_MAP_FILE ]]; then
			while IFS=$'\t' read -r chr core_start core_end analysis_start analysis_end locus flank; do
				unit_label=$(gu_locus_unit_label "$GU_REQUEST_LOCI_MAP_FILE" "$chr" "$core_start" "$core_end" "$locus")
				if (
					gu_activate_locus "$chr" "$core_start" "$core_end" "$analysis_start" "$analysis_end" "$locus" "$flank" "$unit_label"
					echo "[GU RUN] method=$METHOD analysis_unit=$GU_UNIT_LABEL chromosome=chr$chr locus=$locus layout=per-locus"
					"$runner"
				); then
					echo "[GU RUN] method=$METHOD analysis_unit=$unit_label status=complete"
				else
					status=1
					failed+=("$unit_label")
					echo "[GU RUN] method=$METHOD analysis_unit=$unit_label status=failed" >&2
				fi
			done < <(awk 'NR>1' "$GU_REQUEST_LOCI_MAP_FILE")
		else
			[[ -n $GU_REQUEST_CHRS ]] || {
				echo "ERROR: no chromosomes selected for $METHOD" >&2
				return 2
			}
			for chr in $GU_REQUEST_CHRS; do
				if (
					gu_activate_chr "$chr"
					echo "[GU RUN] method=$METHOD analysis_unit=$GU_UNIT_LABEL chromosome=chr$chr layout=per-chromosome"
					"$runner"
				); then
					echo "[GU RUN] method=$METHOD analysis_unit=chr$chr status=complete"
				else
					status=1
					failed+=("chr$chr")
					echo "[GU RUN] method=$METHOD analysis_unit=chr$chr status=failed" >&2
				fi
			done
		fi
		if ((status)); then
			echo "ERROR: $METHOD failed analysis units: ${failed[*]}; completed unit directories were retained" >&2
			return 1
		fi
	}

	run_loci_grouped_by_chr() {
		local runner=$1 chr status=0
		local -a failed=()
		for chr in $GU_REQUEST_CHRS; do
			if (
				gu_activate_loci_chr "$chr"
				echo "[GU RUN] method=$METHOD analysis_unit=$GU_UNIT_LABEL chromosome=chr$chr layout=per-chromosome-loci"
				"$runner"
			); then
				echo "[GU RUN] method=$METHOD analysis_unit=chr$chr status=complete"
			else
				status=1
				failed+=("chr$chr")
			fi
		done
		if ((status)); then
			echo "ERROR: $METHOD failed chromosome groups: ${failed[*]}" >&2
			return 1
		fi
	}

	run_phyml_one() {
		export PHYML_OUT
		PHYML_OUT=$(gu_output_for_unit phyml "$PHYML_OUT_OVERRIDE")
		echo "[GU RUN] output=$PHYML_OUT"
		stage_loci_metadata "$PHYML_OUT"
		use_staged_loci_metadata "$PHYML_OUT"
		gu_stage_ygb_qc "$PHYML_OUT" true || return $?
		gu_run_phyml "${ACTION:-run}"
	}

	gu_stage_ygb_qc() {
		[[ ${GU_YGB_PGEN_PREPARED:-0} == 1 ]] || return 0
		gu_run_ygb_preparation "$GU_TARGET_ROOT" stage-qc --chr "$GU_CHRS" --grch "$GU_BUILD" \
			--ygb-work "$GU_TARGET_ROOT" --ygb-vcf-out "$(dirname -- "$GU_TARGET_NATIVE_VCF_PREFIX")" \
			--ygb-results-root "$GU_YGB_RESULTS_ROOT" --ygb-run-dir "$1" --ygb-require-phase "${2:-false}"
	}

	run_ibdmix_one() {
		local a=${ACTION:-run} ga
		case "$a" in run) ga=ibdmix_run ;; check) ga=ibdmix_check ;; esac
		local IBDMIX_OUT call_archaic=$GU_ARCHAIC_ROOT call_loci scoring_receipt scoring_values
		local -a scoring_fields=() ygb_env=()
		IBDMIX_OUT=$(gu_output_for_unit ibdmix "$IBDMIX_OUT_OVERRIDE")
		echo "[GU RUN] output=$IBDMIX_OUT"
		gu_stage_ygb_qc "$IBDMIX_OUT" || return $?
		stage_loci_metadata "$IBDMIX_OUT"
		use_staged_loci_metadata "$IBDMIX_OUT"
		call_loci=$GU_LOCI_FILE
		if [[ ${GU_YGB_PGEN_PREPARED:-0} == 1 ]]; then
			[[ $GU_CHRS =~ ^([1-9]|1[0-9]|2[0-2]|X)$ ]] || {
				echo "ERROR: prepared YGB IBDmix requires one chromosome per worker" >&2
				return 2
			}
			gu_run_ygb_preparation "$GU_TARGET_ROOT" prepare-archaic --chr "$GU_CHRS" --grch "$GU_BUILD" \
				--ygb-work "$GU_TARGET_ROOT" --ygb-vcf-out "$(dirname -- "$GU_TARGET_NATIVE_VCF_PREFIX")" \
				--ygb-archaic-root "$GU_ARCHAIC_ROOT" --ygb-archaic-refs "$IBDMIX_REFS" \
				--ygb-mask-root "${IBDMIX_MASK_ROOT:-$(dirname -- "$GU_ARCHAIC_ROOT")/mask}" || return $?
			scoring_receipt=$GU_TARGET_ROOT/scoring/chr$GU_CHRS/target.json
			# Preserve the small scientific receipt and nonPAR geometry with the
			# native run. Large exchange VCFs remain in the temporary work area.
			scoring_values=$(python3 - "$scoring_receipt" "$IBDMIX_OUT" "$GU_CHRS" <<'PYYGBSCORING'
import json
from pathlib import Path
import shutil
import sys

receipt, run, chrom = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
data = json.loads(receipt.read_text())
archaic, mask = Path(data["archaic_root"]), Path(data["mask_root"])
if not archaic.is_dir() or not mask.is_dir():
	raise SystemExit("ERROR: YGB scoring reference or original mask directory is missing")
bed = Path(data["nonpar_bed"]) if data.get("nonpar_bed") else None
if chrom == "X" and (bed is None or not bed.is_file() or not bed.stat().st_size):
	raise SystemExit("ERROR: YGB chrX has no informative independent nonPAR blocks")
destination = run / "inputs" / "ygb-scoring" / ("chr" + chrom)
destination.mkdir(parents=True, exist_ok=True)
shutil.copy2(receipt, destination / "target.json")
if bed is not None:
	shutil.copy2(bed, destination / "nonpar.bed")
sites = archaic.parent / "modern.sites.tsv"
if sites.is_file():
	shutil.copy2(sites, destination / sites.name)
print(archaic)
print(mask)
print(destination / "nonpar.bed" if bed is not None else "-")
PYYGBSCORING
) || return $?
			mapfile -t scoring_fields <<<"$scoring_values"
			call_archaic=${scoring_fields[0]}
			ygb_env+=("IBDMIX_MASK_ROOT=${scoring_fields[1]}")
			if [[ $GU_CHRS == X ]]; then
				call_loci=${scoring_fields[2]}
				ygb_env+=("GU_LOCI_FILE=$call_loci")
			fi
		fi
		env ${ygb_env[@]+"${ygb_env[@]}"} GU_ACTION="$ga" IBDMIX_LOCUS_FLANK_BP=0 dir0="$GU_DATA_ROOT" dir_ref="$GU_REF_ROOT" dir_archaic="$call_archaic" dirarch="$call_archaic" dirmod="$GU_TARGET_ROOT" sample_file="$GU_SAMPLE_PANEL" dirscript="$F" dirsoft="$IBDMIX_RUNTIME" GRCH="$GU_BUILD" genome_build="b$GU_BUILD" dirout="$IBDMIX_OUT" selected_loci="$call_loci" chrs="$GU_CHRS" refs="${IBDMIX_REFS:-}" lod_cut="${IBDMIX_LOD:-4}" len_cut="${IBDMIX_MIN_BP:-50000}" job_of_chr="${IBDMIX_JOB_OF_CHR:-1}" job_in_chr="${IBDMIX_JOB_IN_CHR:-1}" bash "$F/ibdmix.sh"
	}

	run_trace_request() {
		GU_CHRS=$GU_REQUEST_CHRS
		GU_SCOPE_KEY=$GU_REQUEST_SCOPE_KEY
		GU_SCOPE_ID=$GU_REQUEST_SCOPE_LABEL
		GU_UNIT_LABEL=$GU_REQUEST_SCOPE_LABEL
		GU_OUTPUT_LAYOUT=request
		GU_LOCUS_ID=""
		GU_LOCI_FILE=$GU_REQUEST_LOCI_FILE
		GU_LOCI_CORE_FILE=$GU_REQUEST_LOCI_CORE_FILE
		GU_LOCI_MAP_FILE=$GU_REQUEST_LOCI_MAP_FILE
		export GU_CHRS GU_SCOPE_KEY GU_SCOPE_ID GU_UNIT_LABEL GU_OUTPUT_LAYOUT GU_LOCUS_ID
		export GU_LOCI_FILE GU_LOCI_CORE_FILE GU_LOCI_MAP_FILE
		export TRACE_CHRS=$GU_CHRS TRACE_OUT
		TRACE_OUT=$(gu_chr_result_dir "$GU_ANALYSIS_ROOT" trace "$GU_UNIT_LABEL" "$TRACE_OUT_OVERRIDE" 1)
		echo "[GU RUN] method=trace analysis_request=$GU_UNIT_LABEL chromosomes=$GU_CHRS layout=request output=$TRACE_OUT"
		gu_stage_ygb_qc "$TRACE_OUT" true || return $?
		stage_loci_metadata "$TRACE_OUT"
		use_staged_loci_metadata "$TRACE_OUT"
		export TRACE_LOCI_FILE=$GU_LOCI_FILE
		bash "$F/trace.sh" "${ACTION:-run}"
	}

	run_trace_one() {
		export TRACE_CHRS=$GU_CHRS TRACE_OUT
		TRACE_OUT=$(gu_output_for_unit trace "$TRACE_OUT_OVERRIDE")
		echo "[GU RUN] method=trace analysis_unit=$GU_UNIT_LABEL chromosomes=$GU_CHRS layout=$GU_OUTPUT_LAYOUT output=$TRACE_OUT"
		gu_stage_ygb_qc "$TRACE_OUT" true || return $?
		stage_loci_metadata "$TRACE_OUT"
		use_staged_loci_metadata "$TRACE_OUT"
		export TRACE_LOCI_FILE=$GU_LOCI_FILE
		bash "$F/trace.sh" "${ACTION:-run}"
	}

	# Method dispatch
	case "$METHOD" in
		phyml)
			run_per_analysis_unit run_phyml_one
			;;
		ibdmix)
			run_per_analysis_unit run_ibdmix_one
			;;
		trace)
			run_trace_request
			;;
		ygb) exec bash "$F/ygb_prepare.sh" ygb "$ACTION" ;;
	esac
}

{
	gu_main "$@"
	case "${METHOD:-}" in
		phyml | ibdmix | trace)
			if [[ ${ACTION:-run} != check && ${GU_PUBLICATION_DEFERRED:-0} != 1 && -n ${GU_PUBLISHED_ROOT:-} ]]; then
				publication_args=()
				if [[ ${GU_CMD_WORKER:-0} == 1 ]]; then
					case "$METHOD" in phyml) publication_run=$PHYML_OUT ;; ibdmix) publication_run=$IBDMIX_OUT ;; trace) publication_run=$TRACE_OUT ;; esac
					publication_args+=(--run "$publication_run")
				fi
				python3 "$F/0.common.py" results publish --published "$GU_PUBLISHED_ROOT" --work "$GU_ANALYSIS_ROOT" --method "$METHOD" ${publication_args[@]+"${publication_args[@]}"}
				python3 "$F/0.common.py" results compact --published "$GU_PUBLISHED_ROOT" --method "$METHOD" ${publication_args[@]+"${publication_args[@]}"}
			fi
			;;
	esac
	exit 0
}
