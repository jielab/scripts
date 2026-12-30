#!/usr/bin/env bash

# Public help returns before runtime setup, input access or job submission.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    case "${1:-}" in
        ""|-h|--help|help)
            cat <<'PUBLIC_ENTRY_HELP'
GWAS: genotype preparation and REGENIE association analysis.

Usage:
  ./gwas.sh run|MODULE [options]

Modules:
  run | regenie                    Run REGENIE Step 1 and Step 2 on existing inputs.
  run_plink2                       Run the PLINK association analysis.
  run_saige                        Fit and test the SAIGE association model.
  sparseGRM                        Prepare the pruned typed panel and optional sparse GRM.
  acount                           Prepare shared allele counts and variant lists.

Options:
  --submit auto|local|hpc          Execution mode [auto]
  --grch 37|38                     Build [38]; also sets REGENIE PAR boundaries
  --pheno FILE --pheno-name CSV    Phenotype table (FID IID plus named columns)
  --type auto|qt|ordinal|bt|t2e    Ordinal uses a linear trend on ordered scores.
  --event-col NAME                 Event indicator for t2e (0=censored, 1=event)
  --sex all|male|female            Genotype-sex restriction in BOTH REGENIE steps
  --keep FILE                      Additional FID IID restriction for both REGENIE steps.
  --covariates CSV                 Continuous covariates; default age,sex,PC1,PC2,PC3,PC4
  --categorical-covariates CSV     Dummy-coded categorical covariates; default none
  --covariate-file FILE            Shared covariate table; default phenotype table
  --chr LIST                       autosome = 1-22, X = non-PAR, XY = PAR1 + PAR2.
                                   Omit to select available autosomes (REGENIE requires 1-22).
  --global-maf FLOAT               Shared allele-count MAF threshold [5e-4]
  --threads N --jobs N             Threads/process and concurrent chromosomes [4 / 6]
  --dir-output DIR                 Use separate output roots for different models
  --replace TRUE                   Recompute outputs after settings change
  --plan-only                      Preview submission without running
  -h, --help                       Show this help.

Additional options:
  --memory MB                      PLINK memory budget.
  --step2-threads N                REGENIE step 2 threads per process.
  --typ-dir DIR                    Typed genotype directory.
  --imputed-dir DIR                Imputed genotype directory.
  --continuous-covariate-file FILE Table containing continuous covariates.
  --categorical-covariate-file FILE  Table containing categorical covariates.
  --extract FILE                   List of variant IDs to retain.
  --min-mac N                      Minimum minor allele count.
  --plink2 FILE                    Path to the plink2 executable.
  --plink FILE                     Path to the plink executable.
  --regenie FILE                   Path to the regenie executable.
  --rscript FILE                   Path to the rscript executable.
  --saige-rscript FILE             Path to the saige rscript executable.
  --saige-dir DIR                  SAIGE scripts directory.
  --sparse-grm TRUE|FALSE          Also build the SAIGE sparse GRM in sparseGRM [TRUE].
  --run-cmd TRUE|FALSE             Execute generated commands or preview them.

Examples:
  ./gwas.sh sparseGRM --grch 38 --chr 1-22 --sparse-grm FALSE
  phe=/work/sph-huangj/phe/ygb/ygb.phe
    ./gwas.sh regenie --grch 38 --pheno $phe --type qt --pheno-name bmi,height
    ./gwas.sh regenie --grch 38 --pheno $phe --type bt --pheno-name bald12,bald13,bald14
    ./gwas.sh regenie --grch 38 --pheno $phe --type ordinal --pheno-name bald
    ./gwas.sh regenie --grch 38 --pheno $phe --type t2e --pheno-name cvd_afib.t2e,cvd_cad.t2e,cvd_hfail.t2e,cvd_pad.t2e,mi.t2e,stroke0.t2e,stroke.t2e,stroke_i.t2e,stroke_ih.t2e,stroke_sh.t2e,stroke_o.t2e,stroke_tia.t2e

PUBLIC_ENTRY_HELP
            exit 0 ;;
        all) printf 'Use run for the complete workflow; see -h.\n' >&2; exit 2 ;;
    esac
fi
if [[ ${1:-} == run ]]; then shift; set -- regenie "$@"; fi
# Resolve shared roots from this checkout, independent of the current directory.
_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
source "$_paths_directory/0f/0os.sh"
unset _paths_directory


# Resolve paths and dispatch before any scientific work or input discovery.
GWAS_ENTRY_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$GWAS_ENTRY_ROOT/f/runtime.sh"
gwas_runtime_init "gwas.sh" "$@" || exit $?
set -- "${GWAS_ARGS[@]}"
source "$GWAS_ENTRY_ROOT/../0f/console.sh"
set -euo pipefail
set +H


# Command-line help
# Independent GWAS modules. Statistical/data conversion helpers live in f/;
# parameter parsing, genotype selection and analysis commands are defined here.
usage() {
	bash "${BASH_SOURCE[0]}" --help
	gwas_runtime_usage
}

die() {
	echo "ERROR: $*" >&2
	exit 2
}
bool_word() {
	case "${1^^}" in TRUE) echo TRUE ;; FALSE) echo FALSE ;; *) die 'Use TRUE or FALSE' ;; esac
}
tool_path() {
	if command -v "$1" >/dev/null 2>&1; then
		command -v "$1"
	elif [[ -x $GWAS_SOFTWARE_ROOT/bin/$1 ]]; then
		echo "$GWAS_SOFTWARE_ROOT/bin/$1"
	else echo "$1"; fi
}


# Defaults and argument parsing
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
helper="$here/f/gwas.py"
module=${1:-}
# Normalize saved commands to the public module names before configuring jobs.
case "$module" in
	prep_gwas) module=sparseGRM ;;
	account | prep_regenie | filter_variants) module=acount ;;
	run_regenie) module=regenie ;;
esac
case "$module" in
	-h | --help | '')
		usage
		exit 0
		;;
	sparseGRM | acount | run_plink2 | regenie | run_saige) shift ;;
	*) die "Unknown module: $module (see --help)" ;;
esac
grch=38 threads=4 memory=24000 min_mac=100 jobs=6
step2_threads=''
global_maf=5e-4
[[ "$module" != regenie ]] || min_mac=5
typed_dir=''
imputed_dir='' phenotype_file=$GWAS_PHENOTYPE_FILE covariate_file=''
continuous_covariate_file='' categorical_covariate_file=''
covariates_set=FALSE categorical_covariates_set=FALSE
phenotypes=height
type=auto event_col='' covariates=age,sex,PC1,PC2,PC3,PC4 categorical_covariates=''
sex=all
output_dir=$GWAS_ANALYSIS_ROOT/$module
chromosomes=''
extract='' keep='' sparse_grm=TRUE run=TRUE replace=TRUE
plink2=$(tool_path plink2)
plink=$(tool_path plink)
regenie=$(tool_path regenie)
rscript=${WORKFLOW_RSCRIPT:-$(tool_path Rscript)}
saige_dir=$GWAS_SOFTWARE_ROOT/SAIGE/extdata
saige_rscript=$rscript
for saige_env in "${SAIGE_ENV_DIR:-$DIR_WORK/.conda/envs/saige}" "$HOME/anaconda3/envs/saige" "$HOME/miniforge3/envs/saige"; do
	if [[ -f "$saige_env/bin/createSparseGRM.R" ]]; then
		saige_dir="$saige_env/bin"
		export SAIGE_ENV_DIR="$saige_env"
		saige_rscript="$here/f/gwas.f.sh"
		break
	fi
done


# Command-line arguments
while (($#)); do
	case "$1" in -h | --help)
		usage
		exit 0
		;;
	esac
	(($# >= 2)) || die "$1 requires a value"
	# run/replace are read through indirect expansion in save_jobs.
	# shellcheck disable=SC2034
	case "$1" in
		--grch) grch=$2 ;; --threads) threads=$2 ;; --memory) memory=$2 ;;
		--step2-threads) step2_threads=$2 ;;
		--sex) sex=$2 ;;
		--typ-dir) typed_dir=$2 ;; --imputed-dir) imputed_dir=$2 ;;
		--jobs) jobs=$2 ;;
		--pheno | --phenotype-file) phenotype_file=$2 ;;
		--pheno-name | --phenotypes | --traits) phenotypes=$2 ;;
		--covariate-file) covariate_file=$2 ;; --type) type=$2 ;; --event-col) event_col=$2 ;;
		--continuous-covariate-file) continuous_covariate_file=$2 ;;
		--categorical-covariate-file) categorical_covariate_file=$2 ;;
		--covariates) covariates=$2; covariates_set=TRUE ;;
		--categorical-covariates) categorical_covariates=$2; categorical_covariates_set=TRUE ;;
		--output-dir) output_dir=$2 ;; --chr) chromosomes=$2 ;;
		--extract) extract=$2 ;; --keep) keep=$2 ;; --min-mac) min_mac=$2 ;;
		--global-maf) global_maf=$2 ;;
		--plink2) plink2=$2 ;; --plink) plink=$2 ;; --regenie) regenie=$2 ;; --rscript) rscript=$2 ;;
		--saige-rscript) saige_rscript=$2 ;; --saige-dir) saige_dir=$2 ;;
		--sparse-grm) sparse_grm=$(bool_word "$2") ;;
		--run-cmd) run=$(bool_word "$2") ;;
		--replace) replace=$(bool_word "$2") ;;
		*) die "Unknown option: $1" ;;
	esac
	shift 2
done
[[ "$grch" == 37 || "$grch" == 38 ]] || die '--grch must be 37 or 38'
other_build=37; [[ $grch != 37 ]] || other_build=38
for build_path in "$typed_dir" "$imputed_dir" "$output_dir"; do
    [[ /${build_path#/}/ != *"/$other_build/"* ]] || die "Path conflicts with --grch $grch: $build_path"
done
case "$type" in auto | qt | ordinal | bt | t2e) ;; *) die 'Invalid --type' ;; esac
case "$sex" in all|male|female) ;; *) die '--sex must be all, male or female' ;; esac
[[ $module == regenie || $sex == all ]] || die '--sex is supported by the regenie module'
step2_threads=${step2_threads:-$threads}
for number in threads step2_threads memory min_mac jobs; do
	[[ ${!number} =~ ^[0-9]+$ ]] || die "Invalid --${number//_/-}"
	printf -v "$number" '%d' "$((10#${!number}))"
done
((threads > 0 && step2_threads > 0 && jobs > 0 && memory >= 640 && min_mac > 0)) || die 'Invalid threads/step2-threads/jobs/memory/min-mac'
python3 - "$global_maf" <<'PY'
import sys
try:
    assert 0 < float(sys.argv[1]) <= 0.5
except (ValueError, AssertionError):
    sys.exit('ERROR: --global-maf must be > 0 and <= 0.5')
PY
typed_dir=${typed_dir:-$DIR_GEN/ygb/$grch/typ}
imputed_dir=${imputed_dir:-$DIR_GEN/ygb/$grch/imp}
selection_dir="$imputed_dir/.${module}"
input_dir="$imputed_dir"
if [[ "$module" == sparseGRM ]]; then
	input_dir="$typed_dir"
	selection_dir="$typed_dir/.prep"
elif [[ "$module" == regenie || "$module" == run_* ]]; then
	selection_dir="$output_dir/logs/selection"
fi
mkdir -p "$selection_dir"
if [[ $module == sparseGRM ]]; then
	# The plan, merge list and final BED prefix are shared across chromosome selections.
	exec {prep_lock}>"$selection_dir/prepare.lock"
	flock -x "$prep_lock"
fi
selection_log="$selection_dir/chromosomes.log"
[[ $module != regenie ]] || selection_log="$selection_dir/chromosomes.${LSB_JOBID:-$$}.log"
printf 'CHR\tSTATUS\tREASON\n' >"$selection_log"
# Genome-wide REGENIE must not silently omit chromosomes still being transferred.
if [[ $module == regenie && -z "$chromosomes" ]]; then
	chromosomes=1-22
fi
if [[ -z "$chromosomes" ]]; then
	selected=()
	for chr in {1..22}; do
		if [[ -e "$input_dir/chr$chr.pgen" || -e "$input_dir/chr$chr.pvar" || -e "$input_dir/chr$chr.psam" ]]; then
			selected+=("$chr")
		else
			printf '%s\tNOT_PRESENT\tno genotype input at %s/chr%s\n' "$chr" "$input_dir" "$chr" >>"$selection_log"
		fi
	done
	((${#selected[@]})) || die "No chromosome inputs found in $input_dir; see $selection_log"
	chromosomes=$(
		IFS=,
		echo "${selected[*]}"
	)
fi
read -r -a chrs <<<"${chromosomes//,/ }"
((${#chrs[@]})) || die 'Empty chromosome list'
# Expand documented autosome ranges before validating/deduplicating chromosomes.
expanded_chrs=()
for chr in "${chrs[@]}"; do
if [[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])-([1-9]|1[0-9]|2[0-2])$ ]]; then
range_start=${BASH_REMATCH[1]} range_end=${BASH_REMATCH[2]}
((range_start <= range_end)) || die "Invalid chromosome range: $chr"
for ((range_chr=range_start;range_chr<=range_end;range_chr++)); do
expanded_chrs+=("$range_chr")
done
else
expanded_chrs+=("$chr")
fi
done
chrs=("${expanded_chrs[@]}")
declare -A seen_chr=()
for chr in "${chrs[@]}"; do
	[[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2]|X|XY|Y)$ ]] || die "Invalid chromosome: $chr"
	[[ ! ${seen_chr[$chr]+yes} ]] || die "Duplicate chromosome: $chr"
	seen_chr[$chr]=1
	if [[ $chr == X || $chr == XY ]]; then
		pvar="$input_dir/chr$chr.pvar"
		if [[ -s $pvar ]]; then
			python3 "$here/../0f/chromosome_selection.py" validate "$grch" "$chr" <"$pvar" || exit 2
		elif [[ -s $pvar.zst ]]; then
			zstd -dc "$pvar.zst" | python3 "$here/../0f/chromosome_selection.py" validate "$grch" "$chr" || exit 2
		else
			die "Missing $pvar or $pvar.zst"
		fi
	fi
	printf '%s\tSELECTED\trequested or discovered input\n' "$chr" >>"$selection_log"
	for ext in pgen pvar psam; do
		[[ -e "$input_dir/chr$chr.$ext" ]] || printf '%s\tINPUT_MISSING\t%s/chr%s.%s\n' "$chr" "$input_dir" "$chr" "$ext" >>"$selection_log"
	done
done
mapfile -t chrs < <(printf '%s\n' "${chrs[@]}" | sort -V)
chromosomes=$(
	IFS=,
	echo "${chrs[*]}"
)
covariate_file=${covariate_file:-$phenotype_file}
if [[ -n "$continuous_covariate_file" && "$covariates_set" == FALSE ]]; then covariates='*'; fi
if [[ -n "$categorical_covariate_file" && "$categorical_covariates_set" == FALSE ]]; then categorical_covariates='*'; fi
[[ -n "$phenotypes" ]] || die 'Empty phenotype list'
[[ "$phenotypes" != ,* && "$phenotypes" != *, && "$phenotypes" != *,,* ]] || die 'Empty trait name in --pheno-name'


# Validate the complete request before counts/model fitting. Outer HPC planning
# still does no data reads; this executes on the allocated worker only.
if [[ $run == TRUE ]]; then
	required_inputs=()
	for chr in "${chrs[@]}"; do
		for ext in pgen pvar psam; do required_inputs+=("$input_dir/chr$chr.$ext"); done
	done
	if [[ $module == regenie ]]; then
		required_inputs+=("$typed_dir/typ.prune.bed" "$typed_dir/typ.prune.bim" "$typed_dir/typ.prune.fam" "$phenotype_file"
			"${continuous_covariate_file:-$covariate_file}")
		[[ -z $categorical_covariates ]] || required_inputs+=("${categorical_covariate_file:-$covariate_file}")
		[[ -z $keep ]] || required_inputs+=("$keep")
		[[ -z $extract ]] || required_inputs+=("$extract")
	fi
	missing_inputs=0
	declare -A checked_inputs=()
	for required_input in "${required_inputs[@]}"; do
		[[ ! ${checked_inputs[$required_input]+yes} ]] || continue
		checked_inputs[$required_input]=1
		if [[ ! -r $required_input || ! -s $required_input ]]; then
			printf 'INPUT_MISSING_OR_EMPTY: %s\n' "$required_input" >&2
			missing_inputs=$((missing_inputs + 1))
		fi
		if [[ -e $required_input.filepart ]]; then
			printf 'INPUT_TRANSFER_IN_PROGRESS: %s.filepart\n' "$required_input" >&2
			missing_inputs=$((missing_inputs + 1))
		fi
	done
	((missing_inputs == 0)) || die "Input preflight failed ($missing_inputs problems). Finish syncing the matching .pgen/.pvar/.psam files before resubmitting. For an intentional subset, specify --chr. No GWAS tools were started."
fi


# Command-plan utilities. The Python helper only handles JSON/checkpoints,
# logged execution, and PGEN file views; it does not define GWAS commands.
jobs_file=$(mktemp)
trap 'rm -f -- "$jobs_file"' EXIT
cmd=() inputs=() outputs=() pfile_args=() geno_inputs=()
add_job() {
	python3 "$helper" plan-node "$1" "${2:-}" "${3:-}" \
		--inputs "${inputs[@]}" --outputs "${outputs[@]}" -- "${cmd[@]}" >>"$jobs_file"
}
save_jobs() {
	local key config=()
	for key in module grch threads memory jobs typed_dir imputed_dir phenotype_file covariate_file \
		continuous_covariate_file categorical_covariate_file \
		phenotypes type event_col covariates categorical_covariates sex output_dir chromosomes \
		extract keep min_mac global_maf plink2 plink regenie rscript saige_rscript saige_dir sparse_grm run replace; do
		config+=("$key=${!key}")
	done
	[[ "$module" != regenie ]] || config+=("step2_threads=$step2_threads")
	python3 "$helper" finalize-plan "$1" "$jobs_file" "${config[@]}"
}
genotype() {
	pfile_args=(--pfile "$1")
	geno_inputs=("$1.pgen" "$1.pvar" "$1.psam")
}


# Shared typed-genotype pruning and sparse GRM
sparseGRM() {
	local root cache chr src dst merged prefix actual
	local worker="$here/f/typed_panel.sh"
	local beds=() merge_inputs=() base=("$plink2" --threads "$threads" --memory "$memory")
	root=$(realpath -m -- "$typed_dir")
	cache="$root/.prep"
	mkdir -p "$cache"
	: >"$jobs_file"
	local mhc=$'6\t25000000\t35000000\tMHC'
	[[ -f $cache/mhc.range && $(<"$cache/mhc.range") == "$mhc" ]] || printf '%s\n' "$mhc" >"$cache/mhc.range"
	for chr in "${chrs[@]}"; do
		src="$root/chr$chr"
		dst="$cache/chr$chr.prune"
		genotype "$src"
		cmd=(bash "$worker" prune "$dst" "$src" "$chr" "$cache/mhc.range" "${base[@]}")
		inputs=("$worker" "${geno_inputs[@]}")
		[[ ! -f $src.pgen.pgi ]] || inputs+=("$src.pgen.pgi")
		[[ $chr != 6 ]] || inputs+=("$cache/mhc.range")
		outputs=("$dst.bed" "$dst.bim" "$dst.fam" "$dst.prune.in")
		add_job "chr$chr.prune"
		beds+=("$dst")
		merge_inputs+=("$dst.bed" "$dst.bim" "$dst.fam")
	done
	merged="$root/typ.prune"
	printf '%s\n' "${beds[@]:1}" >"$cache/merge.list"
	cmd=(bash "$worker" merge "$merged" "$plink" --bfile "${beds[0]}" --threads "$threads" --memory "$memory")
	((${#beds[@]} <= 1)) || cmd+=(--merge-list "$cache/merge.list")
	inputs=("$worker" "${merge_inputs[@]}")
	outputs=("$merged.bed" "$merged.bim" "$merged.fam")
	add_job merge
	if [[ "$sparse_grm" == TRUE ]]; then
		prefix="$root/typ"
		actual="${prefix}_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx"
		cmd=("$saige_rscript" "$saige_dir/createSparseGRM.R" "--plinkFile=$merged" "--nThreads=$threads"
			--numRandomMarkerforSparseKin=2000 --relatednessCutoff=0.125 "--outputPrefix=$prefix")
		cmd=(python3 "$helper" create-grm "$actual" "$prefix" "${cmd[@]}")
		inputs=("$merged.bed" "$merged.bim" "$merged.fam")
		outputs=("$prefix.sparseGRM.mtx" "$prefix.sparseGRM.mtx.sampleIDs.txt")
		add_job sparseGRM
	fi
	save_jobs "$cache"
}

# Shared imputed counts are independent of phenotypes and association --keep.
# Reuse existing counts, including those produced before checkpoint tracking.
# Only an explicit acount --replace TRUE may rebuild shared counts.
acount() (
	local replace=$replace
	[[ "$module" != regenie ]] || replace=FALSE
	local module=acount cache="$imputed_dir/.regenie-filter" chr prefix
	local -a cmd inputs outputs pfile_args geno_inputs
	mkdir -p "$cache"
	# Lock before inspecting/writing the shared plan and counts. Phenotype jobs
	# wait only for preparation, then run their models independently. The subshell
	# closes the descriptor before REGENIE Step 1 starts (also on failure).
	local acount_lock
	exec {acount_lock}>"$cache/prepare.lock"
	flock -x "$acount_lock"
	: >"$jobs_file"
	for chr in "${chrs[@]}"; do
		prefix="$imputed_dir/chr$chr"
		genotype "$prefix"
		if [[ -s "$prefix.acount" && "$replace" != TRUE ]]; then
			printf 'REUSE %s\n' "$prefix.acount"
		else
			cmd=("$plink2" --threads "$threads" --memory "$memory" "${pfile_args[@]}"
				--nonfounders --freq counts --out "$prefix")
			inputs=("${geno_inputs[@]}")
			outputs=("$prefix.acount")
			add_job "chr$chr.acount"
		fi
		# Reuse nonempty .extract outputs through the existing signed checkpoints.
		# The signature includes the requested MAF, counts and extraction scripts;
		# no .counts.tsv sidecar is required or produced.
		cmd=(bash "$here/f/gwas.f.sh" extract "$prefix.acount" "$prefix.extract" "$global_maf")
		inputs=("$prefix.acount" "$here/f/gwas.f.sh" "$here/f/gwas.extract.awk")
		outputs=("$prefix.extract")
		add_job "chr$chr.extract"
	done
	save_jobs "$cache"
)


# Shared phenotype setup and output collection
setup_trait() {
	skip_trait=FALSE
	trait=$1
	trait_type=$type
	[[ -n "$trait" && "$trait" != . && "$trait" != .. && "$trait" != *[/\\]* && "$trait" != *$'\n'* && "$trait" != *$'\r'* ]] || die 'Invalid trait name'
	if [[ "$trait_type" == auto ]]; then
		case "$trait" in
			bmi | height | ldl | *.adu) trait_type=qt ;; bald) trait_type=ordinal ;;
			bald12 | bald13 | bald14 | cvd_cad.Yt2e) trait_type=bt ;; cvd_cad.t2e) trait_type=t2e ;;
			*) die "Specify --type for $trait" ;;
		esac
	fi
	root="$(realpath -m -- "$output_dir")"
	work="$root/tmp/$trait/$method"
	# Explicit old output roots can still reuse their signed stage plans.
	if [[ -f "$root/$trait/gwas/$method/run.plan.json" ]]; then
		work="$root/$trait/gwas/$method"
	fi
	mkdir -p "$work"
	event=${event_col:-${trait%.t2e}.Yt2e}
	phe="$work/analysis.phe"
	covars="$phe.covars"
	pruned="$typed_dir/typ.prune"
	grm="$typed_dir/typ.sparseGRM.mtx"
	keep_args=()
	extract_args=()
	raw=()
	: >"$jobs_file"
	[[ -z "$keep" ]] || keep_args=(--keep "$keep")
	[[ -z "$extract" ]] || extract_args=(--extract "$extract")
	if [[ "$trait_type" == t2e && "$method" != regenie ]]; then
		printf '%s\n' "$method: time-to-event is unsupported; use regenie --type t2e" | tee "$work/UNSUPPORTED.txt"
		skip_trait=TRUE
		return 0
	fi
	cmd=("$rscript" "$here/f/gwas.inputs.R" "$phenotype_file" "$covariate_file" "$trait" "$trait_type" "$event" "$covariates" "$categorical_covariates" "$phe")
	inputs=("$phenotype_file" "$covariate_file" "$here/f/gwas.inputs.R")
	if [[ -n "$continuous_covariate_file" || -n "$categorical_covariate_file" ]]; then
		cmd+=("$continuous_covariate_file" "$categorical_covariate_file")
		# Only the covariate files actually used should be required and fingerprinted.
		inputs=("$phenotype_file" "${continuous_covariate_file:-$covariate_file}" "$here/f/gwas.inputs.R")
		if [[ -n "$categorical_covariates" ]]; then
			inputs+=("${categorical_covariate_file:-$covariate_file}")
		fi
	fi
	outputs=("$phe" "$covars")
	add_job phenotype
	common_inputs=("$phe" "$covars")
	[[ -z "$keep" ]] || common_inputs+=("$keep")
}
association_inputs() {
	genotype "$prefix"
	inputs=("${geno_inputs[@]}" "${common_inputs[@]}")
	[[ -z "$extract" ]] || inputs+=("$extract")
}
finish_trait() {
	local final="$root/$trait.$method.gz"
	# REGENIE merge writes P to 3 decimal places, using scientific notation below 0.001.
	cmd=(python3 "$here/f/gwas.py" merge "$method" "$final" "${raw[@]}")
	inputs=("${raw[@]}" "$here/f/gwas.py")
	outputs=("$final")
	add_job merge-results
	cmd=(python3 "$helper" build-metadata "$final" "$grch")
	inputs=("$final")
	outputs=("$final.grch")
	add_job build-metadata
	save_jobs "$work"
}


# PLINK2 linear / logistic association
run_plink2() {
	method=plink2
	for trait in "${trait_list[@]}"; do
		setup_trait "$trait"
		[[ "$skip_trait" != TRUE ]] || continue
		for chr in "${chrs[@]}"; do
			prefix="$imputed_dir/chr$chr"
			dest="$work/chr$chr"
			association_inputs
			glm=(hide-covar allow-no-covars omit-ref no-x-sex 'cols=+omitted,+a1freq,+nobs')
			result="$dest.$trait.glm.linear"
			if [[ "$trait_type" == bt ]]; then
				glm+=(firth-fallback)
				result="$dest.$trait.glm.logistic.hybrid"
			fi
			cmd=("$plink2" --threads "$threads" --memory "$memory" "${pfile_args[@]}" --glm "${glm[@]}"
				--pheno "$phe" --pheno-name "$trait" --no-psam-pheno --mac "$min_mac" --max-alleles 2 --out "$dest" "${keep_args[@]}" "${extract_args[@]}")
			[[ "$trait_type" != bt ]] || cmd+=(--1)
			[[ "$chr" != X ]] || cmd+=(--xchr-model 2)
			outputs=("$result")
			add_job "chr$chr.association" "$covars" "$method"
			raw+=("$result")
		done
		finish_trait
	done
}


# REGENIE model fitting and per-chromosome association
regenie() {
	method=regenie
	acount
	for trait in "${trait_list[@]}"; do
		setup_trait "$trait"
		[[ "$skip_trait" != TRUE ]] || continue
		# Validate sex metadata before fitting any model; never rewrite genotypes.
		# Masking missing phenotypes does not shrink REGENIE's allocated matrices.
		# Use the prepared complete cases, intersected with any user restriction.
		cmd=(python3 "$here/f/gwas.audit.py" gwas.keep --phe "$phe" --out "$work/analysis.keep")
		inputs=("${common_inputs[@]}" "$here/f/gwas.audit.py")
		[[ -z "$keep" ]] || cmd+=(--keep "$keep")
		outputs=("$work/analysis.keep")
		add_job sample-keep
		keep_args=(--keep "$work/analysis.keep")
		common_inputs+=("$work/analysis.keep")
		cmd=(python3 "$here/f/gwas.audit.py" --phe "$phe" --fam "$pruned.fam"
			--build "$grch" --sex "$sex" --output "$work/genotype.qc.json")
		inputs=("${common_inputs[@]}" "$pruned.fam" "$here/f/gwas.audit.py")
		if [[ ${seen_chr[X]+yes} ]]; then
			cmd+=(--psam "$imputed_dir/chrX.psam" --pvar "$imputed_dir/chrX.pvar")
			inputs+=("$imputed_dir/chrX.psam" "$imputed_dir/chrX.pvar")
		fi
		cmd+=("${keep_args[@]}")
		outputs=("$work/genotype.qc.json")
		add_job genotype-audit
		flags=(--qt)
		phflags=(--phenoCol "$trait")
		case "$trait_type" in
			bt) flags=(--bt) ;;
			ordinal) flags=(--qt --force-qt) ;;
			t2e)
				flags=(--t2e)
				phflags=(--phenoColList "$trait" --eventColList "$event")
				;;
		esac
		common=("$regenie" --threads "$threads" --bsize 1000 --phenoFile "$phe" "${phflags[@]}" "${flags[@]}" --strict --par-region "b$grch" "${keep_args[@]}")
		[[ $sex == all ]] || common+=(--sex-specific "$sex")
		step1="$work/step1"
		cmd=("${common[@]}" --step 1 --bed "$pruned" --lowmem --lowmem-prefix "$work/tmp" --out "$step1")
		inputs=("${common_inputs[@]}" "$pruned.bed" "$pruned.bim" "$pruned.fam")
		outputs=("${step1}_pred.list" "${step1}_1.loco")
		add_job null-model "$covars" "$method"
		common=("$regenie" --threads "$step2_threads" --bsize 1000 --phenoFile "$phe" "${phflags[@]}" "${flags[@]}" --strict --par-region "b$grch" "${keep_args[@]}")
		[[ $sex == all ]] || common+=(--sex-specific "$sex")
		for chr in "${chrs[@]}"; do
			prefix="$imputed_dir/chr$chr"
			dest="$work/chr$chr"
			genotype "$prefix"
			shared_extract="$prefix.extract"
			if [[ -n "$extract" ]]; then
				shared_extract="$work/chr$chr.extract"
				cmd=(bash "$here/f/gwas.f.sh" extract --intersect "$extract" "$prefix.extract" "$shared_extract")
				inputs=("$extract" "$prefix.extract" "$here/f/gwas.f.sh")
				outputs=("$shared_extract")
				add_job "chr$chr.extract"
			fi
			association_inputs
			inputs+=("${step1}_pred.list" "${step1}_1.loco" "$shared_extract")
			cmd=("${common[@]}" --step 2 --pgen "$prefix" --pred "${step1}_pred.list" --minMAC "$min_mac" --out "$dest" --extract "$shared_extract")
			[[ "$trait_type" != bt ]] || cmd+=(--firth --approx --pThresh 0.01)

			result="${dest}_$trait.regenie"
			outputs=("$result")
			add_job "chr$chr.association" "$covars" "$method"
			raw+=("$result")
		done
		finish_trait
	done
}


# SAIGE sparse null model and dosage-based association
run_saige() (
	mkdir -p "$output_dir/tmp"
	GU_SAIGE_CACHE_DIR=$(mktemp -d "$output_dir/tmp/saige-dosage.XXXXXX")
	export GU_SAIGE_CACHE_DIR
	trap 'rm -rf -- "$GU_SAIGE_CACHE_DIR"' EXIT
	trap 'exit 130' INT
	trap 'exit 143' TERM
	trap 'exit 129' HUP
	method=saige
	[[ -z "$keep" ]] || die 'SAIGE --keep: provide a subset --pheno file instead'
	for trait in "${trait_list[@]}"; do
		setup_trait "$trait"
		[[ "$skip_trait" != TRUE ]] || continue
		step1="$work/step1"
		saige_type=quantitative
		[[ "$trait_type" != bt ]] || saige_type=binary
		cmd=("$saige_rscript" "$saige_dir/step1_fitNULLGLMM.R" "--plinkFile=$pruned"
			"--phenoFile=$phe" "--phenoCol=$trait" --sampleIDColinphenoFile=IID "--traitType=$saige_type"
			--invNormalize=FALSE --useSparseGRMtoFitNULL=TRUE --skipVarianceRatioEstimation=FALSE
			--IsOverwriteVarianceRatioFile=TRUE --LOCO=FALSE "--nThreads=$threads" "--outputPrefix=$step1"
			"--sparseGRMFile=$grm" "--sparseGRMSampleIDFile=$grm.sampleIDs.txt")
		inputs=("${common_inputs[@]}" "$pruned.bed" "$pruned.bim" "$pruned.fam" "$grm" "$grm.sampleIDs.txt")
		outputs=("$step1.rda" "$step1.varianceRatio.txt")
		add_job null-model "$covars" "$method"
		for chr in "${chrs[@]}"; do
			prefix="$imputed_dir/chr$chr"
			dest="$work/chr$chr"
			vcf="$dest.dosage.vcf.gz"
			genotype "$prefix"
			# Force DS output, retaining dosage for SAIGE instead of hard-call BED.
			cmd=("$plink2" --threads "$threads" --memory "$memory" "${pfile_args[@]}" --mac "$min_mac"
				--max-alleles 2 --export vcf bgz vcf-dosage=DS-force id-paste=iid --out "$dest.dosage" "${extract_args[@]}")
			inputs=("${geno_inputs[@]}")
			[[ -z "$extract" ]] || inputs+=("$extract")
			outputs=("$vcf")
			add_job "chr$chr.export"
			cmd=("$(tool_path tabix)" -f -C -p vcf "$vcf")
			inputs=("$vcf")
			outputs=("$vcf.csi")
			add_job "chr$chr.index"
			result="$dest.saige.txt"
			association_inputs
			inputs+=("$vcf" "$vcf.csi" "$step1.rda" "$step1.varianceRatio.txt")
			cmd=("$saige_rscript" "$saige_dir/step2_SPAtests.R" "--vcfFile=$vcf" "--vcfFileIndex=$vcf.csi" --vcfField=DS "--chrom=$chr"
				"--GMMATmodelFile=$step1.rda" "--varianceRatioFile=$step1.varianceRatio.txt"
				"--SAIGEOutputFile=$result" --LOCO=FALSE "--minMAC=$min_mac" --is_output_moreDetails=TRUE --is_overwrite_output=TRUE)
			[[ "$trait_type" != bt ]] || cmd+=(--is_Firth_beta=TRUE --pCutoffforFirth=0.01)
			outputs=("$result")
			add_job "chr$chr.association"
			raw+=("$result")
		done
		finish_trait
	done
)


# Dispatch one independent module, never a sequence of GWAS methods.
IFS=, read -r -a trait_list <<<"$phenotypes"
if [[ "$module" != sparseGRM && "$module" != acount && "$run" == TRUE ]]; then
	# Check every requested trait before starting any expensive model fit.
	python3 - "$phenotype_file" "$phenotypes" <<'PY'
import gzip
import sys
path, requested = sys.argv[1:]
opener = gzip.open if path.endswith('.gz') else open
with opener(path, 'rt') as handle:
    columns = handle.readline().split()
missing = [name for name in requested.split(',') if name not in columns]
if missing:
    sys.exit('ERROR: Missing phenotype columns in ' + path + ': ' + ', '.join(missing)
             + '. Generate the requested phenotypes before running GWAS.')
PY
fi
"$module"
