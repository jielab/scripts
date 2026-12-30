#!/usr/bin/env bash
# Display standalone help before loading runtimes or scheduling work.
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'PUBLIC_ENTRY_HELP'
YGB | Genotype preparation and scoring

Usage:
  ./gen.sh --make-af [--dir-in DIR --dir-out DIR] [--chr autosome,X,XY] [--jobs N]
  ./gen.sh --make-af --help
  ./gen.sh ref-allele --dir-in DIR --gen-format bed|bgen|pgen|vcf --dir-out DIR --grch 37|38 --chr LIST
  ./gen.sh lift-gen --dir-in DIR --dir-out DIR --source-fasta FILE --ref-fasta FILE --chain-file FILE --chr LIST
  ./gen.sh lift-gen --archaic-vcf [--chr autosome,X,XY] [--dir-in DIR --dir-out DIR]
  ./gen.sh lift-gen --check --dir-in DIR --dir-out DIR [--chr LIST | --data NAME] [--dir-runtime DIR] [--final] [--deep]
  ./gen.sh lift-gen --check --bim-file FILE --dir-out DIR [--final]
  ./gen.sh lift-gen --archaic-vcf --check [--chr LIST] [--whole TRUE|FALSE] [--runtime DIR] [--final]
  ./gen.sh pgs (--label Y | --traits Y1,Y2,...) [--weight-file-format csx|cojo|top]
  ./gen.sh MODULE [options]
  ./gen.sh                  Show this help

Modules:
    make-af     Export indexed ALT frequencies beside input PGEN/PVAR files by default
    make-pfile  Convert VCF/BGEN/BED to PGEN
    ref-allele  Align chromosome files to FASTA with PLINK 2 and audit retained sites
    lift-bed    Convert compressed BED interval coordinates
    lift-gen    Build independent GRCh38 YGB genotypes from REF-aligned GRCh37 PFILEs
    pgs       Calculate GRCh38 polygenic scores from GWAS weights [csx]
    snp       Extract selected variants
    apoe      Derive APOE genotypes
    prune     Build typed typ.prune.bed/.bim/.fam through the shared GWAS workflow

Pruning options (prune):
    --grch 37|38  Input build [37]; uses DIR_GEN/ygb/BUILD/typ
    --typ-dir DIR  Override typed input/output directory
    --chr CSV  Chromosomes [1-22]; X is excluded by default
    --submit local|hpc|auto --threads N --memory-gb N --plan-only
    Uses gwas.sh sparseGRM with --sparse-grm FALSE; no association jobs.
    Regenerates the BED/BIM/FAM together, never infers FAM order from imputed PSAM.

Conversion options (make-pfile / lift-bed):
    --dir-input DIR --dir-pfile DIR --input-format auto|vcf|bgen|bed
    --grch 37|38 --out-files pgen,bed --split-sex TRUE|FALSE
    --chr CSV --input-prefix PREFIX --sample-file FILE --replace TRUE|FALSE
    make-pfile defaults to ${DIR_GEN}/1kg/37/vcf and sibling pfile/.
    lift-bed requires --dir-in DIR --dir-out DIR --chain-file FILE.
    --bgzip-threads N  BED compression threads [4]
    --plan-only --job-hours N --queue NAME

Reference alignment (ref-allele):
    --gen-format pgen|bed|bgen|vcf [pgen] --dir-in DIR --dir-out DIR (separate directory)
    --grch 37|38 [infer from directory, otherwise required] --ref-fasta FILE
    --chr LIST [available autosomes] --replace TRUE|FALSE [FALSE]
    --hap-typ-ref DIR    GRCh37 hap BGEN only. Use validated 37/typ PVARs for FASTA ties.
                         All hap alleles, IDs and positions must match the typed panel.
    --vcf-dosage AUTO|GT|DS|HDS|GP [AUTO: HDS, DS, GP, otherwise GT]
    Default: PLINK 2 --ref-from-fa force --make-pgen. No biallelic or SNP-only filter.
    BGEN: import ref-first using chrN.sample, then correct from FASTA, preserving phase/dosage.
    For YGB, first run ./crypt.sh from scripts/0crypt once for each input directory.
    --dir-samples DIR  Coded FAM or SAMPLE files [--dir-in]. Never use all.sample.
    --ref-fasta FILE   Indexed FASTA for --grch. Absent chromosomes skip. Partial sets fail.
    --bed-psam FILE   Legacy typ.bed.raw only. Use a PSAM validated by ../0crypt/reuse_psam.py.
    --ref-first   This is a gen.sh option. PLINK 2 has no standalone --ref-first flag.
                  BGEN uses --bgen FILE ref-first by default, even if this option is omitted.
                  GRCh37 BED uses BIM A1 for FASTA ties (automatic for typ.bed🈲 and
                  typ.bed.raw). A unique FASTA match always wins. Review all ties.
                  PGEN, VCF and BCF have explicit REF. Keep that order when reading them.
    Writes chr*.pgen/.pvar/.psam and ref_qc/summary.tsv plus ref_qc/chr*/{qc.tsv,review.tsv.gz,complete.json}.
    Keep ref_qc with the files. Inspect unresolved calls before replacing any source.

Main options:
    --dir-in DIR --dir-out DIR  Input/output
    --dir-gen DIR --data NAME  Genotype dataset
    --dir-runtime DIR  lift-gen work root [ANALYSIS_ROOT/gen/liftOver]
    --chain-file FILE  Liftover chain
    --archaic-vcf  Select the GU 8-callset VCF panel.
                   Check each lifted partition and the assembled whole panel.
                   --check is read-only for all lift-gen modes. Use --final to require completion.
                   --deep reads GU rejection logs, or matches YGB PVAR rows to the audit tables.
                   Check output is TSV. Exit 1 for an error, 2 if --final is incomplete.
                   GRCh37 to GRCh38. See ./gen.sh lift-gen --archaic-vcf -h
    --data NAME  lift-gen: process NAME.pvar with matching .pgen/.psam (e.g. ancient)
    --chr LIST     autosome = 1-22. X = non-PAR only. XY = PAR1 and PAR2. Also supports Y, MT.
    Use --dir-in DIR --dir-out DIR for one dataset at a time.
    --source-fasta FILE  GRCh37 FASTA used by ref-allele for YGB lift-gen [IMP_FASTA37].
    --ref-fasta FILE     Target FASTA for lift-gen [IMP_FASTA38].
    YGB 37/{typ,hap,imp} -> 38/{typ,hap.LIFT,imp.LIFT}. Keep 38/hap and 38/imp for new calls.
    Omit --chr for default selection or specify e.g. --chr X,XY.
    Defaults: IMP_FASTA37 / IMP_FASTA38 in 1hgp, IMP_CHAIN_DIR in files/liftOver; see f/ref_paths.sh.
    YGB 37->38: first run ref-allele and keep ref_qc. The new PGEN, PVAR and PSAM
    are independent. Verify REF on both assemblies, recode with PLINK 2 and sort.
    Keep original IDs and sample order. Rejected rows are only in the QC report.
    See DIR_RUNTIME/GROUP/state/chr*/{qc.tsv,mapping.tsv.gz,rejected.tsv.gz}.
    Unrelated generic --data projections keep their existing position-only convention.
    --label Y | --traits Y1,Y2,...  One score per trait. Validate every input before submission.
    --weight-file-format top|cojo|csx  Alias --format. Default csx. Only the selected method is read.
    --gwas-set XXX  GWAS collection under DIR_GWAS [main].
    --dir-weight-file DIR  Trait directory [DIR_GWAS/XXX/common/Y], or common/ for a batch.
    --weight-file FILE  Absolute or relative to the trait directory. Use {Y} in batch overrides.
        top   Y.top (header CHR SNP EA BETA, optional BP and NEA)
        cojo  gwas/Y.jma.cojo (Chr SNP bp refA bJ, joint effects)
        csx   Y.ALL/gwas/Y.ALL.csx.gz then Y/gwas/Y.csx.gz under common/ (BRiCS 2.csx.sh).
              A sole ancestry-specific export is accepted if neither exists.
              A1 is ALT38. Add OFFSET once per matched variant. Use GRCh38 weights only.
    SNP export counts the PVAR REF by default, independent of frequency.
    --export-allele FILE  Override counted alleles (variant ID, allele). PVAR is unchanged.
    --dir-pgs-pfile DIR  GRCh38 PGEN directory [${DIR_GEN}/ygb/38/imp], e.g. imp.2 or imp.LIFT
    --submit local|hpc|auto  Auto-detect HPC/local using shared 0f/0os.sh [auto]; optional override
    --write-cmd / --dry-run  Write the .cmd only; --run-cmd FALSE is equivalent
    --queue NAME --slots N --memory-gb N --walltime HHH:MM  LSF resources
    --cores N  CPUs per job. --threads optionally caps software threads within the allocation.
    --dir-jobs DIR  Command/log directory [OUTPUT_DIR/logs]
    --wait TRUE|FALSE  Wait for verified LSF completion [FALSE]
    Final outputs: snp -> DIR_GEN/ygb/37/imp/snp.raw.gz; pgs -> DIR_GWAS/SET/common/Y/pgs/FORMAT/Y.FORMAT.pgs[.gz] (gzip for csx)
    Default PGS: /work/sph-huangj/data/gwas/main/common/bmi/pgs/csx/bmi.csx.pgs.gz
    APOE output: DIR_GEN/ygb/37/hap/apoe.hap (also in its work directory).
    Logs/intermediates: ANALYSIS_ROOT/gen/{snp,pgs/FORMAT/Y,apoe}; --dir-out overrides the work directory.
    SNP list defaults to $DIR_YGB/common/snp.lst; column 2 + counted allele names the exported columns.
    --background  Legacy alias for --submit hpc
    YGB_PYTHON  Python override [SHARED_PYTHON from 0f/0os.sh]
    -h, --help  Show options and examples below

Permanent output directories (legacy options remain accepted):
  --dir-out-pfile DIR
                                  make-pfile: pfiles [input VCF sibling pfile/].
  --dir-out-lift_bed DIR
                                  lift-bed: destination directory (required).
  --dir-out-ref-allele DIR         Aligned pfiles (required).
  --dir-out-lift-gen DIR
                                  lift-gen: destination directory (required).
  --dir-out-pgs DIR
                                  Exact publication directory [DIR_GWAS/SET/common/Y/pgs/FORMAT].
  --dir-out-snp DIR
                                  Published SNP tables [${DIR_GEN}/ygb/37/imp].

Additional options:
  --dir-vcf DIR                    Input VCF directory for make-pfile.
  --flank N                        Extend SNP BED intervals by N base pairs on each side.
  --bim-file FILE                  BIM variant map for SNP extraction.
  --pgs-pfile-dir DIR              Target pfiles for polygenic scoring.
  --pgs-threads N                  Threads for polygenic scoring.

Examples:
# Archaic VCF, using only gen/ and 0f/ code. For completed panels use just the check.
  cd /work/sph-huangj/scripts/gen
  ./gen.sh lift-gen --archaic-vcf --check --final
  # Only when building GRCh38 from GRCh37 for the first time
  ./gen.sh lift-gen --archaic-vcf --chr autosome,X,XY --submit hpc --wait TRUE
  ./gen.sh lift-gen --archaic-vcf --check --final

# From scripts/gen, after the three sample filesets pass ./crypt.sh in scripts/0crypt.
G=/work/sph-huangj/data/gen/ygb
C=autosome,X,XY,Y,MT
A=/work/sph-huangj/analysis/gen
F37=/work/sph-huangj/data/gen/1hgp/37/fasta/GRCH37.fasta.gz
F38=/work/sph-huangj/data/gen/1hgp/38/fasta/GRCH38.fasta.gz
CHAIN=/work/sph-huangj/files/liftOver/hg19ToHg38.over.chain.gz

# If your reference files are GRCH37.gz and GRCH38.gz, use those paths for F37 and F38.
# 1. Three independent REF jobs. Each job processes one dataset in chromosome order.
./gen.sh ref-allele --dir-in "$G/37/typ.bed🈲" --gen-format bed --ref-first --dir-out "$G/37/typ" \
    --grch 37 --ref-fasta "$F37" --chr "$C" --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

# For the known chr21/22 indel ties, use repair_hap91.sh after reviewing 37/typ.
# A BGEN ref-first import alone cannot choose between two matching FASTA prefixes.
./gen.sh ref-allele --dir-in "$G/37/hap.bgen🈲" --gen-format bgen --ref-first --dir-out "$G/37/hap" \
    --grch 37 --ref-fasta "$F37" --chr "$C" --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

./gen.sh ref-allele --dir-in "$G/37/imp.bgen🈲" --gen-format bgen --ref-first --dir-out "$G/37/imp" \
    --grch 37 --ref-fasta "$F37" --chr "$C" --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

# WAIT for all three REF jobs to succeed. Check ref_qc/summary.tsv in each output directory.
# 2. One lift-gen job per available chromosome of each dataset.
./gen.sh lift-gen --dir-in "$G/37/typ" --dir-out "$G/38/typ" --chr "$C" \
    --source-fasta "$F37" --ref-fasta "$F38" --chain-file "$CHAIN" --dir-runtime "$A/liftOver" \
    --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

./gen.sh lift-gen --dir-in "$G/37/hap" --dir-out "$G/38/hap.LIFT" --chr "$C" \
    --source-fasta "$F37" --ref-fasta "$F38" --chain-file "$CHAIN" --dir-runtime "$A/liftOver" \
    --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

./gen.sh lift-gen --dir-in "$G/37/imp" --dir-out "$G/38/imp.LIFT" --chr "$C" \
    --source-fasta "$F37" --ref-fasta "$F38" --chain-file "$CHAIN" --dir-runtime "$A/liftOver" \
    --submit hpc --cores 20 --memory-gb 80 --walltime 168:00 --wait FALSE

# Read-only checks. The default selects available input autosomes for PFILEs.
./gen.sh lift-gen --check --dir-in "$G/37/typ" --dir-out "$G/38/typ" --chr autosome,X,XY --final
./gen.sh lift-gen --check --dir-in "$G/37/hap" --dir-out "$G/38/hap.LIFT" --chr 21,22 --deep --final
./gen.sh lift-gen --check --dir-in "$G/37/imp" --dir-out "$G/38/imp.LIFT" --chr autosome --final
./gen.sh lift-gen --archaic-vcf --check --final
./gen.sh lift-gen --archaic-vcf --check --chr X,XY --final

# After 38/typ is ready: ./phase.sh run --chr autosome,X,XY
# Compare completed outputs with the two independent lifts:
# ./compare.sh phase --chr autosome,X,XY
# ./compare.sh impute --chr autosome,X,XY

Other examples:
    source ../0f/0os.sh
    ./gen.sh ref-allele --gen-format pgen --dir-in /work/sph-huangj/data/gen/ygb/37/typ --dir-out /work/sph-huangj/data/gen/ygb/37/typ.NEW --chr autosome,X,XY,Y,MT --cores 20 --submit hpc
    ./gen.sh ref-allele --gen-format vcf --dir-in /path/38/vcf --dir-out /path/38/pfile --chr 20
    ./gen.sh prune --grch 37
    ./gen.sh make-pfile --input-format vcf --dir-input "${DIR_GEN}/1kg/37/vcf" --dir-pfile "${DIR_GEN}/1kg/37/pfile" --grch 37
    # Preserve the three phenotype definitions in f/phe.R, even if REF changes.
    printf 'rs601338 G\nrs17580 T\nrs28929474 C\n' > snp.counted.txt
    ./gen.sh snp --dir-gen "$G/37" --data imp --label snp --export-allele snp.counted.txt
    ./gen.sh lift-bed --dir-in "${DIR_GEN}/archaic/37/bed" --dir-out "${DIR_GEN}/archaic/38/bed" --chain-file "${DIR_FILES}/liftOver/hg19ToHg38.over.chain.gz"
    # BRiCS, 19 traits. First write commands for inspection, then submit one job per trait.
    traits=ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
    ./gen.sh pgs --traits "$traits" --weight-file-format csx --submit hpc --queue 38 --write-cmd
    ./gen.sh pgs --traits "$traits" --weight-file-format csx --submit hpc --queue 38
    ./gen.sh pgs --label bmi --weight-file-format csx
    ./gen.sh pgs --label bmi --weight-file-format cojo --gwas-set main
    ./gen.sh pgs --label bmi --weight-file-format top --dir-weight-file "$DIR_GWAS/main/common/bmi" --weight-file bmi.top
    ./gen.sh snp --dir-gen "$DIR_GEN/ygb/37" --data imp --snp-file "$DIR_FILES/Wang_MY.bed" --snp-file-type bed --dir-out "$ANALYSIS_ROOT/gen" --label Wang
PUBLIC_ENTRY_HELP
    exit 0
fi
# Dispatch checks before loading any scheduler, writing directories or planning jobs.
if [[ ${1:-} == lift-gen ]]; then
    _lift_check=0
    _lift_archaic=0
    _lift_args=()
    for _arg in "${@:2}"; do
        case $_arg in
            --check) _lift_check=1 ;;
            --archaic-vcf) _lift_archaic=1 ;;
            *) _lift_args+=("$_arg") ;;
        esac
    done
    if (( _lift_check )); then
        _qc_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/f" && pwd -P) || exit 1
        if (( _lift_archaic )); then
            exec "${GU_ARCHAIC_PYTHON:-python3}" -B "$_qc_dir/archaic_lift_qc.py" "${_lift_args[@]}"
        fi
        exec "${YGB_PYTHON:-python3}" -B "$_qc_dir/gen.py" lift-qc "${_lift_args[@]}"
    elif (( _lift_archaic )); then
        exec bash "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)/0.split_archaic.sh" _lift "${_lift_args[@]}"
    fi
    unset _lift_archaic _lift_check _lift_args _arg
fi
if [[ ${1:-} == ref-allele || ${1:-} == lift-gen ]]; then
    if [[ $# == 1 || ${2:-} == -h || ${2:-} == --help ]]; then
        exec bash "${BASH_SOURCE[0]}" --help
    fi
fi
if [[ ${1:-} == --make-af || ${1:-} == make-af ]]; then
    export WORKFLOW_NEEDS_R=0
    umask 077
    shift
    if [[ ${1:-} == --help || ${1:-} == -h ]]; then
        exec python3 -B "$(dirname -- "${BASH_SOURCE[0]}")/f/make_af.py" --help
    fi
    # Match the GWAS resource flags while retaining the project scheduler's spellings.
    _af_args=()
    _af_budget=
    _af_slots=
    while (($#)); do
        case "$1" in
            --memory-gb) _af_args+=(--job-memory-gb); shift; continue ;;
            --memory-gb=*) _af_args+=("--job-memory-gb=${1#*=}"); shift; continue ;;
            --cores) _af_budget=${2:-} ;;
            --cores=*) _af_budget=${1#*=} ;;
            --job-cores|--job-cores=*) _af_slots=1 ;;
        esac
        _af_args+=("$1")
        shift
    done
    if [[ -n $_af_budget && -z $_af_slots ]]; then _af_args+=(--job-cores "$_af_budget"); fi
    set -- make-af "${_af_args[@]}"
    unset _af_args _af_budget _af_slots
fi
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../0f" && pwd)/output_dirs.sh"
script_output_directory_args "${BASH_SOURCE[0]}" "$@" || { return 2 2>/dev/null || exit 2; }
set -- "${SCRIPT_OUTPUT_DIRECTORY_ARGS[@]}"

# These modules retain their shared project workflow and resource options.
run_conversion_module() (
# Resolve shared roots from this checkout, independent of the current directory.
_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
submit=${submit:-${SUBMIT:-auto}}
source "$_paths_directory/0f/0os.sh"
unset _paths_directory

source "$SCRIPTS_ROOT/0f/project_entry.sh"
# Reject invalid selectors before project_workflow_init can plan or submit.
if [[ $1 == make-pfile ]]; then
	for ((i=2; i<=$#; i++)); do
		case ${!i} in
			--chr) j=$((i+1)); spec=${!j:-} ;;
			--chr=*) spec=${!i#*=} ;;
			*) continue ;;
		esac
		python3 "$SCRIPTS_ROOT/0f/chromosome_selection.py" "$spec" >/dev/null || exit 2
	done
fi
project_workflow_init "$@" || exit $?
set -- "${WORKFLOW_ARGS[@]}"
if [[ $1 == make-af ]]; then
    shift
    if [[ $submit == hpc ]]; then
        export PATH="$DIR_WORK/.conda/envs/py311/bin:$DIR_SOFTWARE/bin:$PATH"
    fi
    exec "${WORKFLOW_PYTHON:-python3}" -B "$SCRIPTS_ROOT/gen/f/make_af.py" "$@"
fi

# Public directory options use --dir-XXX; legacy spellings remain compatible.
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    source "${SCRIPTS_ROOT}/0f/cli_dirs.sh"
    script_directory_args "$(realpath -- "${BASH_SOURCE[0]}")" "$@"
    set -- "${SCRIPT_DIRECTORY_ARGS[@]}"
    unset SCRIPT_DIRECTORY_ARGS
fi
source "${SCRIPTS_ROOT}/0f/console.sh"
set -euo pipefail

dir0=${dir0:-${DIR_DAT}}
dirfunc=${dirfunc:-$SCRIPTS_ROOT/0f}


usage() { bash "${BASH_SOURCE[0]}" --help; }

# 🚩 Shared helpers
die() {
	echo "ERROR: $*" >&2
	exit 1
}

is_true() {
	case "${1^^}" in
		TRUE | T | YES | Y | 1) return 0 ;;
		FALSE | F | NO | N | 0) return 1 ;;
		*) die "expected TRUE or FALSE, got: $1" ;;
	esac
}

split_csv() {
	local input=$1
	local -n output_ref=$2
	IFS=',' read -r -a output_ref <<<"$input"
	((${#output_ref[@]} > 0)) || die "empty comma-separated option"
}

pfile_exists() {
	local prefix=$1
	[[ -s ${prefix}.pgen && -s ${prefix}.psam && -s ${prefix}.pvar ]]
}

pfile_input_args() {
	local prefix=$1
	local -n output_ref=$2
	[[ -s ${prefix}.pvar ]] || die "missing plain .pvar for: $prefix"
	output_ref=(--pfile "$prefix")
}

bed_exists() {
	local prefix=$1
	[[ -s ${prefix}.bed && -s ${prefix}.bim && -s ${prefix}.fam ]]
}

run_make_pfile() {
	local output=$1
	shift
	if pfile_exists "$output" && ! is_true "$replace"; then
		echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
		return
	fi
	"$plink2_bin" "$@" --make-pgen psam-cols=+fid --out "$output"
	pfile_exists "$output" || die "incomplete pfile output: $output"
}

run_make_pfile_replacing() {
	# Dynamic scoping makes run_make_pfile see this local override. This is
	# used only to repair an existing pfile with obsolete chromosome content.
	local replace=TRUE
	run_make_pfile "$@"
}

write_sex_update() {
	local output=$1 tmp=${1}.tmp.$$
	awk 'BEGIN{OFS="\t"}
        NR==1 {next}
        {
            s=tolower($4)
            if (s=="male" || s=="m") s=1
            else if (s=="female" || s=="f") s=2
            if (s!=1 && s!=2) {
                print "ERROR: invalid sex for sample " $1 ": " $4 > "/dev/stderr"
                bad=1; next
            }
            print $1,$1,s
        }
        END {exit bad}
    ' "$sample_file" >"$tmp"
	mv -f -- "$tmp" "$output"
}

normalize_chromosomes() {
	local input=$1 raw chr lo hi
	local -A seen=()
	local values=()
	split_csv "$input" values
	selected_chrs=()
	for raw in "${values[@]}"; do
		chr=${raw#chr}
		chr=${chr#CHR}
		chr=${chr^^}
		[[ $chr != AUTOSOME ]] || chr=1-22
		if [[ $chr =~ ^([1-9]|1[0-9]|2[0-2])-(CHR)?([1-9]|1[0-9]|2[0-2])$ ]]; then
			lo=${BASH_REMATCH[1]} hi=${BASH_REMATCH[3]}
			((lo <= hi)) || die "descending chromosome range: $raw"
			for ((chr=lo; chr<=hi; chr++)); do
				[[ ! ${seen[$chr]+yes} ]] || die "duplicate chromosome: $chr"
				seen[$chr]=1
			done
			continue
		fi
		[[ $chr =~ ^([1-9]|1[0-9]|2[0-2])$ || $chr == X || $chr == XY || $chr == Y || $chr == MT ]] ||
			die "invalid chromosome: $raw"
		[[ ! ${seen[$chr]+yes} ]] || die "duplicate chromosome: $chr"
		seen[$chr]=1
	done
	mapfile -t selected_chrs < <(printf '%s\n' "${!seen[@]}" | sort -V)
}

discover_vcf_chromosomes() {
	local file base chr
	local -A seen=()
	shopt -s nullglob
	for file in "${input_prefix}"*.vcf.gz; do
		base=${file#"$input_prefix"}
		chr=${base%.vcf.gz}
		chr=${chr^^}
		[[ $chr =~ ^([1-9]|1[0-9]|2[0-2])$ ]] && seen[$chr]=1
	done
	shopt -u nullglob
	((${#seen[@]} > 0)) || die "no chromosome VCFs found with prefix: $input_prefix"
	mapfile -t selected_chrs < <(printf '%s\n' "${!seen[@]}" | sort -V)
}

discover_bed_chromosomes() {
	local file chr prefix
	local -A seen=()
	shopt -s nullglob
	for file in "${input_prefix}"*.bed; do
		chr=${file#"$input_prefix"}
		chr=${chr%.bed}
		chr=${chr^^}
		[[ $chr =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || continue
		prefix=${file%.bed}
		[[ -s ${prefix}.bim && -s ${prefix}.fam ]] ||
			die "incomplete BED/BIM/FAM input fileset: $prefix"
		seen[$chr]=1
	done
	shopt -u nullglob
	((${#seen[@]} > 0)) || die "no complete BED/BIM/FAM inputs found with prefix: $input_prefix"
	mapfile -t selected_chrs < <(printf '%s\n' "${!seen[@]}" | sort -V)
}

bgen_file_for_chr() {
	local chr=$1 exact=${input_prefix}${1}.bgen
	local candidates=()
	if [[ -s $exact ]]; then
		printf '%s\n' "$exact"
		return
	fi
	shopt -s nullglob
	candidates=("${input_prefix}${chr}"_*.bgen)
	shopt -u nullglob
	((${#candidates[@]} == 1)) ||
		die "expected exactly one BGEN for chr$chr under $input_dir; found ${#candidates[@]}"
	printf '%s\n' "${candidates[0]}"
}

bgen_sample_file() {
	local bgen=$1 same_prefix=${1%.bgen}.sample
	local candidates=()
	if [[ -s $same_prefix ]]; then
		printf '%s\n' "$same_prefix"
		return
	fi
	shopt -s nullglob
	candidates=("${bgen%.bgen}"_s*.sample)
	shopt -u nullglob
	((${#candidates[@]} == 1)) ||
		die "expected exactly one SAMPLE file for $bgen; found ${#candidates[@]}"
	printf '%s\n' "${candidates[0]}"
}

discover_bgen_chromosomes() {
	local chr bgen sample exact
	local candidates=()
	local -A seen=()
	for chr in {1..22}; do
		exact=${input_prefix}${chr}.bgen
		if [[ -s $exact ]]; then
			seen[$chr]=1
			continue
		fi
		shopt -s nullglob
		candidates=("${input_prefix}${chr}"_*.bgen)
		shopt -u nullglob
		((${#candidates[@]} <= 1)) ||
			die "multiple BGEN inputs match chr$chr and prefix $input_prefix"
		((${#candidates[@]} == 1)) && seen[$chr]=1
	done
	((${#seen[@]} > 0)) || die "no BGEN inputs found with prefix: $input_prefix"
	mapfile -t selected_chrs < <(printf '%s\n' "${!seen[@]}" | sort -V)
	for chr in "${selected_chrs[@]}"; do
		bgen=$(bgen_file_for_chr "$chr")
		sample=$(bgen_sample_file "$bgen")
		[[ -s $sample ]] || die "missing SAMPLE file for chr$chr"
	done
}

detect_input_format() {
	local files=()
	case $input_format in
		vcf | bgen | bed) return ;;
		auto) ;;
		*) die "--input-format must be auto, vcf, bgen, or bed" ;;
	esac
	shopt -s nullglob
	files=("${input_prefix}"*.vcf.gz)
	if ((${#files[@]})); then
		input_format=vcf
		shopt -u nullglob
		return
	fi
	files=("${input_prefix}"*.bgen)
	if ((${#files[@]})); then
		input_format=bgen
		shopt -u nullglob
		return
	fi
	files=("${input_prefix}"*.bed)
	if ((${#files[@]})); then
		input_format=bed
		shopt -u nullglob
		return
	fi
	shopt -u nullglob
	die "cannot detect VCF, BGEN, or BED input under $input_dir"
}

discover_input_chromosomes() {
	case $input_format in
		vcf) discover_vcf_chromosomes ;;
		bgen) discover_bgen_chromosomes ;;
		bed) discover_bed_chromosomes ;;
	esac
}

discover_pfile_chromosomes() {
	local file base chr
	local -A seen=()
	shopt -s nullglob
	for file in "$pfile_dir"/chr*.pgen; do
		base=${file##*/}
		chr=${base#chr}
		chr=${chr%.pgen}
		chr=${chr^^}
		[[ $chr =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || continue
		pfile_exists "$pfile_dir/chr$chr" && seen[$chr]=1
	done
	shopt -u nullglob
	((${#seen[@]} > 0)) || die "no complete chr*.pgen/.pvar/.psam filesets under $pfile_dir"
	mapfile -t selected_chrs < <(printf '%s\n' "${!seen[@]}" | sort -V)
}

detect_genome_build() {
	local vcf=$1 line detected=""
	while IFS= read -r line; do
		case $line in
			*assembly=b37* | *GRCh37* | *hs37d5* | *hg19* | *length=155270560*)
				detected=37
				break
				;;
			*assembly=b38* | *GRCh38* | *hg38* | *length=156040895*)
				detected=38
				break
				;;
			\#CHROM*) break ;;
		esac
	done < <(phe_zcat "$vcf")
	[[ $detected == 37 || $detected == 38 ]] ||
		die "cannot infer GRCh build from VCF header: $vcf (use --grch 37 or 38)"
	printf '%s\n' "$detected"
}

set_par_coordinates() {
	local build=$1
	# X PAR variables are supplied by the sourced pheno.sh library.
	# shellcheck disable=SC2154
	if [[ $build == 37 ]]; then
		x_par_first=$X_PAR1_START_b37 x_par_last=$X_PAR2_END_b37
		x_par_head_end=$X_PAR1_END_b37
		x_par_tail_start=$X_PAR2_START_b37
		y_par1_start=10001
		y_par1_end=2649520
		y_par2_start=59034050
		y_par2_end=59363566
		y_length=59373566
	else
		x_par_first=$X_PAR1_START_b38 x_par_last=$X_PAR2_END_b38
		x_par_head_end=$X_PAR1_END_b38
		x_par_tail_start=$X_PAR2_START_b38
		y_par1_start=10001
		y_par1_end=2781479
		y_par2_start=56887903
		y_par2_end=57217415
		y_length=57227415
	fi
}

pvar_file() {
	local prefix=$1
	[[ -s ${prefix}.pvar ]] || die "missing plain .pvar for: $prefix"
	printf '%s\n' "${prefix}.pvar"
}

read_pvar() {
	cat -- "$1"
}

validate_pvar_chromosomes() {
	local prefix=$1 expected=$2 pvar
	pvar=$(pvar_file "$prefix")
	if ! pvar_chromosomes_match "$pvar" "$expected"; then
		die "$prefix failed the post-generation pure-$expected validation"
	fi
}

pvar_chromosomes_match() {
	local pvar=$1 expected=$2 build=${chrX_build:-${grch:-}}
	if [[ $expected == X || $expected == PAR ]]; then
		[[ $build == 37 || $build == 38 ]] || die "X validation requires --grch 37 or 38"
		set_par_coordinates "$build"
	fi
	read_pvar "$pvar" | awk -v expected="$expected" -v first="${x_par_first:-0}" -v last="${x_par_last:-0}" -v head="${x_par_head_end:-0}" -v tail="${x_par_tail_start:-0}" '
        /^#/ {next}
        {
            count++
            p1=($2>=first && $2<=head); p2=($2>=tail && $2<=last)
            if (expected == "X" && (($1!="X" && $1!="23") || $2<1 || p1 || p2)) bad=1
            if (expected == "Y" && $1 != "Y") bad=1
            if (expected == "PAR" && (!(p1||p2) || ($1!="XY" && $1!="25" && !(p1 && $1=="PAR1") && !(p2 && $1=="PAR2")))) bad=1
        }
        END {if (!count) exit 2; exit bad}
    '
}

pvar_contains_par() {
	local pvar=$1
	read_pvar "$pvar" | awk '
        /^#/ {next}
        $1 == "PAR1" || $1 == "PAR2" {found=1}
        END {exit !found}
    '
}

validate_y_nonpar() {
	local prefix=$1 pvar
	pvar=$(pvar_file "$prefix")
	if ! read_pvar "$pvar" | awk \
		-v p1s="$y_par1_start" -v p1e="$y_par1_end" \
		-v p2s="$y_par2_start" -v p2e="$y_par2_end" '
        /^#/ {next}
        {
            count++
            if ($1 != "Y" || ($2 >= p1s && $2 <= p1e) ||
                ($2 >= p2s && $2 <= p2e)) bad=1
        }
        END {if (!count) exit 2; exit bad}
    '; then
		die "$prefix contains Y-PAR variants; use --replace TRUE after checking old outputs"
	fi
}

make_chrX_male_stats() {
	local prefix=$pfile_dir/chrX.male pvar summary_tmp
	local variant_count min_pos max_pos sample_count nonmale_count hethap_count
	local stats_complete=0 stats_build=unknown
	local pfile_args=()
	validate_pvar_chromosomes "$prefix" X
	if [[ -n ${chrX_build:-} ]]; then
		stats_build=GRCh$chrX_build
	elif [[ -n $grch ]]; then
		stats_build=GRCh$grch
	fi

	if [[ -s ${prefix}.afreq && -s ${prefix}.gcount && -s ${prefix}.smiss &&
		-s ${prefix}.basic-stats.txt ]]; then
		stats_complete=1
	fi
	if ((stats_complete)) && ! is_true "$replace"; then
		echo "SKIP chrX.male statistics: reports already exist (use --replace TRUE)"
		return
	fi

	echo "STATS chrX.male (--freq, --geno-counts, --missing sample-only)"
	pfile_input_args "$prefix" pfile_args
	"$plink2_bin" "${pfile_args[@]}" --freq --out "$prefix"
	"$plink2_bin" "${pfile_args[@]}" --geno-counts --out "$prefix"
	"$plink2_bin" "${pfile_args[@]}" --missing sample-only \
		'scols=maybefid,maybesid,nmiss,nmisshh,hethap,nobs,fmiss,fmisshh' \
		--out "$prefix"
	[[ -s ${prefix}.afreq && -s ${prefix}.gcount && -s ${prefix}.smiss ]] ||
		die "incomplete chrX.male statistics under: $pfile_dir"

	pvar=$(pvar_file "$prefix")
	read -r variant_count min_pos max_pos < <(
		read_pvar "$pvar" | awk '
            /^#/ {next}
            NR == 1 || !count {min=$2}
            {count++; max=$2}
            END {print count+0, min+0, max+0}
        '
	)
	read -r sample_count nonmale_count < <(
		awk '
            /^#/ {
                for (i=1; i<=NF; i++) if ($i == "SEX") sex_col=i
                next
            }
            NF {count++; if (!sex_col || $sex_col != 1) nonmale++}
            END {print count+0, nonmale+0}
        ' "${prefix}.psam"
	)
	hethap_count=$(awk '
        NR == 1 {
            for (i=1; i<=NF; i++) if ($i == "HETHAP_CT") col=i
            next
        }
        col {sum += $col}
        END {if (!col) print "NA"; else print sum+0}
    ' "${prefix}.smiss")
	[[ $variant_count -gt 0 && $sample_count -gt 0 && $nonmale_count -eq 0 ]] ||
		die "chrX.male validation failed: variants=$variant_count samples=$sample_count nonmale=$nonmale_count"
	[[ $hethap_count == 0 ]] ||
		die "chrX.male validation failed: heterozygous-haploid count=$hethap_count"

	summary_tmp=${prefix}.basic-stats.txt.tmp.$$
	printf '%s\n' \
		"pfile=${prefix}" \
		"build=${stats_build}" \
		"chromosome=X" \
		"par_regions_present=FALSE" \
		"male_samples=${sample_count}" \
		"nonmale_samples=${nonmale_count}" \
		"variants=${variant_count}" \
		"min_position=${min_pos}" \
		"max_position=${max_pos}" \
		"plink2_encoding=male_chrX_haploid" \
		"heterozygous_haploid_calls=${hethap_count}" \
		"frequency_report=${prefix}.afreq" \
		"genotype_count_report=${prefix}.gcount" \
		"sample_missingness_report=${prefix}.smiss" \
		>"$summary_tmp"
	mv -f -- "$summary_tmp" "${prefix}.basic-stats.txt"
}

validate_psam_sex() {
	local prefix=$1 expected_code=$2 expected_label=$3
	if ! awk -v expected="$expected_code" '
        /^#/ {
            for (i=1; i<=NF; i++) if ($i == "SEX") sex_col=i
            next
        }
        NF {count++; if (!sex_col || $sex_col != expected) bad++}
        END {if (!count || bad) exit 1}
    ' "${prefix}.psam"; then
		die "$prefix failed the $expected_label-only sample validation"
	fi
}

make_chrX_sex_pfiles() {
	local input=$pfile_dir/chrX output sex keep_flag sex_code
	local pfile_args=()
	validate_pvar_chromosomes "$input" X
	pfile_input_args "$input" pfile_args
	for sex in male female; do
		output=$pfile_dir/chrX.$sex
		if [[ $sex == male ]]; then
			keep_flag=--keep-males
			sex_code=1
		else
			keep_flag=--keep-females
			sex_code=2
		fi
		if pfile_exists "$output" && ! is_true "$replace"; then
			echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
		else
			echo "MAKE pgen chrX.$sex ($sex-only pure non-PAR X)"
			if [[ $sex == male ]]; then
				run_make_pfile "$output" "${pfile_args[@]}" "$keep_flag" \
					--set-invalid-haploid-missing
			else
				run_make_pfile "$output" "${pfile_args[@]}" "$keep_flag"
			fi
		fi
		validate_pvar_chromosomes "$output" X
		validate_psam_sex "$output" "$sex_code" "$sex"
	done
	make_chrX_male_stats
}

make_chrX_pfiles() {
	local vcf=${input_prefix}X.vcf.gz x_output=$pfile_dir/chrX
	local xy_output=$pfile_dir/chrXY no_par_marker=$pfile_dir/chrXY.no-PAR.txt
	local build_source x_pvar xy_pvar need_import=0 x_valid=0 xy_valid=0
	local with_par=0 with_x=0 item
	for item in "${selected_chrs[@]}"; do
		[[ $item != X ]] || with_x=1
		[[ $item != XY ]] || with_par=1
	done
	[[ -s $vcf ]] || die "missing VCF: $vcf"

	if [[ -n $grch ]]; then
		chrX_build=$grch
		build_source="--grch"
	else
		chrX_build=$(detect_genome_build "$vcf")
		build_source="VCF header"
	fi
	set_par_coordinates "$chrX_build"

	if ((with_x)) && pfile_exists "$x_output"; then
		x_pvar=$(pvar_file "$x_output")
		if pvar_chromosomes_match "$x_pvar" X; then
			x_valid=1
		else
			echo "REGENERATE pgen: existing chrX contains PAR or non-X variants"
		fi
	fi
	if ((with_par)) && pfile_exists "$xy_output"; then
		xy_pvar=$(pvar_file "$xy_output")
		if pvar_chromosomes_match "$xy_pvar" PAR; then
			xy_valid=1
		else
			echo "REGENERATE pgen: existing chrXY contains non-PAR variants"
		fi
	fi

	((! with_x || x_valid)) || need_import=1
	if ((with_par)) && ((! xy_valid)) && [[ ! -s $no_par_marker ]]; then need_import=1; fi
	is_true "$replace" && need_import=1
	if ((need_import)); then
		(
			local tmp_dir raw raw_pvar raw_has_par=0
			local raw_args=()
			tmp_dir=$(mktemp -d "$pfile_dir/.chrX.make-pfile.XXXXXX")
			trap 'rm -rf -- "$tmp_dir"' EXIT
			raw=$tmp_dir/chrX.split
			echo "Using GRCh$chrX_build for chrX PAR splitting ($build_source): $vcf"
			run_make_pfile "$raw" \
				--vcf "$vcf" --double-id --update-sex "$sex_update" \
				--split-par "$x_par_head_end" "$x_par_tail_start" \
				--set-missing-var-ids '@:#:$r:$a' \
				--new-id-max-allele-len 100 missing
			raw_pvar=$(pvar_file "$raw")
			# --split-par takes only the inner boundaries. Any real records
			# outside the outer PAR limits must stay on non-PAR X.
			if awk -v lo="$x_par_first" -v hi="$x_par_last" '
				!/^#/ && ($2 < lo || $2 > hi) {found=1; exit}
				END {exit !found}' "$raw_pvar"; then
				awk -v OFS='\t' -v lo="$x_par_first" -v hi="$x_par_last" '
					!/^#/ && ($2 < lo || $2 > hi) {$1="X"} {print}' "$raw_pvar" >"$tmp_dir/bounds.pvar"
				run_make_pfile "$tmp_dir/exact" --pgen "$raw.pgen" --psam "$raw.psam" \
					--pvar "$tmp_dir/bounds.pvar" --sort-vars
				raw=$tmp_dir/exact
				raw_pvar=$(pvar_file "$raw")
			fi
			if pvar_contains_par "$raw_pvar"; then raw_has_par=1; fi
			pfile_input_args "$raw" raw_args

			if ((with_x)) && { ((! x_valid)) || is_true "$replace"; }; then
				echo "MAKE pgen chrX (non-PAR only)"
				if pfile_exists "$x_output"; then
					run_make_pfile_replacing "$x_output" "${raw_args[@]}" --chr X
				else
					run_make_pfile "$x_output" "${raw_args[@]}" --chr X
				fi
			elif ((with_x)); then
				echo "SKIP pgen: existing chrX is already pure non-PAR X"
			fi

			if ((with_par && raw_has_par)); then
				rm -f -- "$no_par_marker"
				if ((! xy_valid)) || is_true "$replace"; then
					echo "MAKE pgen chrXY (PAR1 and PAR2)"
					if pfile_exists "$xy_output"; then
						run_make_pfile_replacing "$xy_output" "${raw_args[@]}" --chr PAR1 PAR2
					else
						run_make_pfile "$xy_output" "${raw_args[@]}" --chr PAR1 PAR2
					fi
				else
					echo "SKIP pgen: existing chrXY is already PAR1/PAR2 only"
				fi
			elif ((with_par)); then
				printf 'source=%s\nbuild=GRCh%s\npar_variants=0\n' \
					"$vcf" "$chrX_build" >"$no_par_marker"
				echo "SKIP pgen chrXY: source chrX VCF has no PAR1/PAR2 variants"
			fi
		)
	else
		echo "SKIP pgen: existing chrX/chrXY outputs are already valid"
	fi
	if ((with_x)); then validate_pvar_chromosomes "$x_output" X; fi
	if ((with_par)) && pfile_exists "$xy_output"; then
		[[ ! -s $no_par_marker ]] ||
			die "chrXY exists even though the source VCF has no PAR variants"
		validate_pvar_chromosomes "$xy_output" PAR
	elif ((with_par)); then
		[[ -s $no_par_marker ]] || die "chrXY was not generated and no no-PAR marker was written"
	fi
	if is_true "$split_sex"; then make_chrX_sex_pfiles; fi
}

make_chrY_pfile() {
	local vcf=${input_prefix}Y.vcf.gz output=$pfile_dir/chrY
	local chrY_build build_source
	[[ -s $vcf ]] || die "missing VCF: $vcf"
	if [[ -n $grch ]]; then
		chrY_build=$grch
		build_source="--grch"
	else
		chrY_build=$(detect_genome_build "$vcf")
		build_source="VCF header"
	fi
	set_par_coordinates "$chrY_build"
	if pfile_exists "$output" && ! is_true "$replace"; then
		echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
	else
		(
			local tmp_dir nonpar_bed
			tmp_dir=$(mktemp -d "$pfile_dir/.chrY.make-pfile.XXXXXX")
			trap 'rm -rf -- "$tmp_dir"' EXIT
			nonpar_bed=$tmp_dir/chrY.nonpar.bed1
			printf 'Y\t1\t%d\nY\t%d\t%d\nY\t%d\t%d\n' \
				"$((y_par1_start - 1))" \
				"$((y_par1_end + 1))" "$((y_par2_start - 1))" \
				"$((y_par2_end + 1))" "$y_length" >"$nonpar_bed"
			echo "Using GRCh$chrY_build Y-PAR boundaries ($build_source): $vcf"
			echo "MAKE pgen chrY (non-PAR only)"
			run_make_pfile "$output" \
				--vcf "$vcf" --double-id --update-sex "$sex_update" --chr Y \
				--extract bed1 "$nonpar_bed" --set-invalid-haploid-missing \
				--set-missing-var-ids '@:#:$r:$a' \
				--new-id-max-allele-len 100 missing
		)
	fi
	validate_pvar_chromosomes "$output" Y
	validate_y_nonpar "$output"
}

make_vcf_pgen_one() {
	local chr=$1 vcf=${input_prefix}${1}.vcf.gz output=$pfile_dir/chr${1}
	local args=(--vcf "$vcf" --double-id --update-sex "$sex_update"
		--set-missing-var-ids '@:#:$r:$a' --new-id-max-allele-len 100 missing)
	if [[ $chr == X || $chr == XY ]]; then
		make_chrX_pfiles
		return
	fi
	if [[ $chr == Y ]]; then
		make_chrY_pfile
		return
	fi
	if pfile_exists "$output" && ! is_true "$replace"; then
		echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
		return
	fi
	[[ -s $vcf ]] || die "missing VCF: $vcf"
	echo "MAKE pgen chr$chr"
	run_make_pfile "$output" "${args[@]}"
}

make_bgen_pgen_one() {
	local chr=$1 output=$pfile_dir/chr${1} bgen sample
	if [[ $chr == X ]]; then
		[[ $grch == 37 || $grch == 38 ]] || die "BGEN X import requires --grch 37 or 38 and pre-split non-PAR X"
	fi
	bgen=$(bgen_file_for_chr "$chr")
	sample=$(bgen_sample_file "$bgen")
	if pfile_exists "$output" && ! is_true "$replace"; then
		echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
	else
		echo "MAKE pgen chr$chr from BGEN"
		run_make_pfile "$output" --bgen "$bgen" ref-first --sample "$sample" \
			--oxford-single-chr "$chr"
	fi
}

make_bed_pgen_one() {
	local chr=$1 input=${input_prefix}${1} output=$pfile_dir/chr${1}
	if [[ $chr == X ]]; then
		[[ $grch == 37 || $grch == 38 ]] || die "BED X import requires --grch 37 or 38 and pre-split non-PAR X"
		set_par_coordinates "$grch"
		awk -v lo="$x_par_first" -v hi="$x_par_last" -v head="$x_par_head_end" -v tail="$x_par_tail_start" '($4>=lo && $4<=head) || ($4>=tail && $4<=hi) {bad=1} END {exit bad}' "${input}.bim" || die "BED chrX contains PAR coordinates; split PAR before import"
	fi
	[[ -s ${input}.bed && -s ${input}.bim && -s ${input}.fam ]] ||
		die "incomplete BED/BIM/FAM input fileset: $input"
	if pfile_exists "$output" && ! is_true "$replace"; then
		echo "SKIP pgen: $output already has .pvar (use --replace TRUE)"
	else
		echo "MAKE pgen chr$chr from BED/BIM/FAM"
		run_make_pfile "$output" --bfile "$input" --indiv-sort none
	fi
}

make_pgen_one() {
	local chr=$1 output=$pfile_dir/chr${1}
	case $input_format in
		vcf)
			make_vcf_pgen_one "$chr"
			return
			;;
		bgen) make_bgen_pgen_one "$chr" ;;
		bed) make_bed_pgen_one "$chr" ;;
	esac
	case $chr in
		X)
			validate_pvar_chromosomes "$output" X
			if is_true "$split_sex"; then make_chrX_sex_pfiles; fi
			;;
		XY) validate_pvar_chromosomes "$output" PAR ;;
		Y) validate_pvar_chromosomes "$output" Y ;;
	esac
}

make_bed_prefix() (
	local label=$1 input=$2 tmp
	local pfile_args=()
	local temporary
	temporary=$(mktemp -d "$pfile_dir/.${label}.make-bed.XXXXXX")
	trap 'rm -rf -- "$temporary"' EXIT
	trap 'exit 130' INT
	trap 'exit 143' TERM
	trap 'exit 129' HUP
	tmp=$temporary/data
	pfile_exists "$input" || die "missing pfile for $label: $input (request --out-files pgen,bed to create it)"
	if bed_exists "$input" && ! is_true "$replace"; then
		echo "SKIP bed: $input already exists (use --replace TRUE)"
		return
	fi
	rm -f -- "$tmp".bed "$tmp".bim "$tmp".fam "$tmp".log "$tmp".nosex
	echo "MAKE bed  $label (multiallelic variants excluded)"
	pfile_input_args "$input" pfile_args
	"$plink2_bin" "${pfile_args[@]}" \
		--max-alleles 2 --output-chr 26 --make-bed --out "$tmp"
	[[ -s $tmp.bed && -s $tmp.bim && -s $tmp.fam ]] || die "incomplete bed output for $label"
	mv -f -- "$tmp.bed" "$input.bed"
	mv -f -- "$tmp.bim" "$input.bim"
	mv -f -- "$tmp.fam" "$input.fam"
	rm -f -- "$tmp.log" "$tmp.nosex"
)

make_bed_one() {
	local chr=$1
	if [[ $chr == X ]]; then
		validate_pvar_chromosomes "$pfile_dir/chrX" X
		make_bed_prefix chrX "$pfile_dir/chrX"
		if is_true "$split_sex"; then
			local sex
			for sex in male female; do
				validate_pvar_chromosomes "$pfile_dir/chrX.$sex" X
				make_bed_prefix "chrX.$sex" "$pfile_dir/chrX.$sex"
			done
		fi
	elif [[ $chr == XY ]]; then
		if [[ -s $pfile_dir/chrXY.no-PAR.txt ]] && ! pfile_exists "$pfile_dir/chrXY"; then
			echo "SKIP bed chrXY: no PAR variants"
			return
		fi
		validate_pvar_chromosomes "$pfile_dir/chrXY" PAR
		make_bed_prefix chrXY "$pfile_dir/chrXY"
	else
		make_bed_prefix "chr$chr" "$pfile_dir/chr$chr"
	fi
}


# 🚩 Genotype conversions
run_make_module() {
	local value
	local -A requested=()
	local outputs=()
	split_csv "$out_files_csv" outputs
	for value in "${outputs[@]}"; do
		value=${value,,}
		[[ $value == pfile ]] && value=pgen
		[[ $value == pgen || $value == bed ]] || die "invalid --out-files value: $value"
		requested[$value]=1
	done

	if [[ -n $chrs_csv ]]; then
		normalize_chromosomes "$chrs_csv"
	elif [[ -n ${requested[pgen]:-} ]]; then
		detect_input_format
		discover_input_chromosomes
	else
		discover_pfile_chromosomes
	fi
	if [[ -n $chrs_csv ]]; then
		local -a selected_present=() matched=()
		local prefix
		if [[ -n ${requested[pgen]:-} ]]; then detect_input_format; fi
		shopt -s nullglob
		for value in "${selected_chrs[@]}"; do
			prefix=$input_prefix$value
			if [[ -z ${requested[pgen]:-} ]]; then
				matched=("$pfile_dir/chr$value".{pgen,pvar,psam})
			else
				case $input_format in
					bed) matched=("$prefix".{bed,bim,fam,fam.raw}) ;;
					bgen) matched=("$prefix".{bgen,sample,sample.raw} "${prefix}"_*.bgen) ;;
					vcf)
						[[ $value != XY ]] || prefix=${input_prefix}X
						matched=("$prefix.vcf.gz") ;;
				esac
			fi
			local item exists=0
			for item in "${matched[@]}"; do
				if [[ -e $item || -L $item ]]; then exists=1; break; fi
			done
			if (( exists )); then selected_present+=("$value"); else echo "SKIP chr$value (absent)"; fi
		done
		shopt -u nullglob
		selected_chrs=("${selected_present[@]}")
		(( ${#selected_chrs[@]} )) || return 0
	fi
	if is_true "$split_sex"; then
		local found_x=0
		for value in "${selected_chrs[@]}"; do [[ $value == X ]] && found_x=1; done
		((found_x)) || die "--split-sex TRUE requires chrX to be selected"
		if [[ -z ${requested[pgen]:-} ]] &&
			{ ! pfile_exists "$pfile_dir/chrX.male" ||
				! pfile_exists "$pfile_dir/chrX.female"; }; then
			echo "sex-split chrX pfiles are missing; adding pgen generation before requested bed output"
			requested[pgen]=1
		fi
	fi
	sex_update=""
	if [[ -n ${requested[pgen]:-} ]]; then
		detect_input_format
		if [[ $input_format == vcf ]]; then
			sample_file=${sample_file:-$(dirname -- "$input_dir")/samples.txt}
			[[ -s $sample_file ]] || die "missing sample metadata: $sample_file"
			IFS=$' \t' read -r -a header < <(head -n 1 "$sample_file" | tr -d '\r')
			expected=(sample fatherID motherID sex pop super_pop)
			[[ "${header[*]}" == "${expected[*]}" ]] ||
				die "unexpected header in $sample_file; expected: ${expected[*]}"
			sex_update=$pfile_dir/ALL.update-sex.txt
			write_sex_update "$sex_update"
		fi
	fi
	echo "make-pfile input-format=$input_format input-prefix=$input_prefix dir-input=$input_dir dir-pfile=$pfile_dir chr=$(
		IFS=,
		echo "${selected_chrs[*]}"
	)"
	if [[ -n ${requested[pgen]:-} ]]; then
		local x_imported=0
		for value in "${selected_chrs[@]}"; do
			if [[ $input_format == vcf && ( $value == X || $value == XY ) ]]; then
				((! x_imported)) || continue
				x_imported=1
			fi
			make_pgen_one "$value"
		done
	fi
	if [[ -n ${requested[bed]:-} ]]; then
		for value in "${selected_chrs[@]}"; do make_bed_one "$value"; done
	fi
	echo "DONE: make-pfile under $pfile_dir"
}

run_lift_bed_module() {
	local input rel output output_dir unmapped_output unmapped_dir
	local tmp_root chain_for_liftover input_bed mapped_bed unmapped_bed
	local output_tmp unmapped_tmp chrom_style_file chrom_style
	local -a bed_files=()
	local command_name

	for command_name in awk bgzip find gzip grep liftOver mktemp sort; do
		command -v "$command_name" >/dev/null 2>&1 || die "missing command: $command_name"
	done
	[[ $bgzip_threads =~ ^[1-9][0-9]*$ ]] ||
		die "--bgzip-threads must be a positive integer"
	[[ -d $dir_in ]] || die "input directory does not exist: $dir_in"
	[[ -s $chain_file ]] || die "chain file does not exist or is empty: $chain_file"

	dir_in=${dir_in%/}
	dir_out=${dir_out%/}
	[[ $dir_out != "$dir_in" && $dir_out != "$dir_in"/* ]] ||
		die "--dir-out must not be --dir-in or a directory below it"

	mapfile -d '' bed_files < <(
		find "$dir_in" -type f -name '*.bed.gz' -print0 | sort -z
	)
	((${#bed_files[@]} > 0)) || die "no *.bed.gz files found below: $dir_in"

	mkdir -p "$dir_out"
	tmp_root=$(mktemp -d "$dir_out/.lift-bed.tmp.XXXXXX")
	trap '[[ -n ${tmp_root:-} && -d $tmp_root ]] && rm -rf -- "$tmp_root"' EXIT
	chain_for_liftover=$chain_file
	if [[ $chain_file == *.gz ]]; then
		chain_for_liftover=$tmp_root/map.over.chain
		gzip -cd -- "$chain_file" >"$chain_for_liftover"
		[[ -s $chain_for_liftover ]] || die "failed to decompress chain file: $chain_file"
	fi

	input_bed=$tmp_root/input.bed
	mapped_bed=$tmp_root/mapped.bed
	unmapped_bed=$tmp_root/unmapped.bed
	chrom_style_file=$tmp_root/chrom.style
	echo "lift-bed files=${#bed_files[@]} dir-in=$dir_in dir-out=$dir_out chain=$chain_file"

	for input in "${bed_files[@]}"; do
		rel=${input#"$dir_in"/}
		output=$dir_out/$rel
		output_dir=$(dirname -- "$output")
		unmapped_output=$dir_out/.unmapped/${rel%.bed.gz}.unmapped.bed.gz
		unmapped_dir=$(dirname -- "$unmapped_output")

		if [[ -s $output ]] && gzip -t -- "$output" 2>/dev/null && ! is_true "$replace"; then
			echo "SKIP lift-bed: $rel already exists (use --replace TRUE)"
			continue
		fi

		mkdir -p "$output_dir" "$unmapped_dir"
		: >"$chrom_style_file"
		# UCSC chains use chr1-style names, while these archaic BED masks use
		# 1-style names. Record the input convention, add chr for liftOver,
		# then restore the original convention in both result files.
		gzip -cd -- "$input" |
			awk -v style_file="$chrom_style_file" 'BEGIN {OFS="\t"}
                /^#/ || /^track([[:space:]]|$)/ || /^browser([[:space:]]|$)/ {print; next}
                NF == 0 {next}
                NF < 3 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $2 > $3 {
                    print "invalid BED row at input line " NR > "/dev/stderr"
                    bad=1; next
                }
                {
                    if (!seen++) print ($1 ~ /^chr/ ? "chr" : "bare") > style_file
                    if ($1 !~ /^chr/) $1="chr" $1
                    print
                }
                END {exit bad}
            ' >"$input_bed"
		[[ -s $chrom_style_file ]] || die "no BED records found in: $input"
		chrom_style=$(<"$chrom_style_file")

		: >"$mapped_bed"
		: >"$unmapped_bed"
		echo "LIFT: $rel"
		liftOver "$input_bed" "$chain_for_liftover" "$mapped_bed" "$unmapped_bed"

		output_tmp=$output.tmp.$$
		if [[ $chrom_style == bare ]]; then
			awk 'BEGIN {OFS="\t"}
                /^#/ || /^track([[:space:]]|$)/ || /^browser([[:space:]]|$)/ {print; next}
                {$1=substr($1, 4); print}
            ' "$mapped_bed" | bgzip -@ "$bgzip_threads" -c >"$output_tmp"
		else
			bgzip -@ "$bgzip_threads" -c "$mapped_bed" >"$output_tmp"
		fi
		gzip -t -- "$output_tmp" || die "invalid compressed output for: $rel"
		mv -f -- "$output_tmp" "$output"

		if grep -qv '^#' "$unmapped_bed"; then
			unmapped_tmp=$unmapped_output.tmp.$$
			if [[ $chrom_style == bare ]]; then
				awk 'BEGIN {OFS="\t"}
                    /^#/ {print; next}
                    {$1=substr($1, 4); print}
                ' "$unmapped_bed" | bgzip -@ "$bgzip_threads" -c >"$unmapped_tmp"
			else
				bgzip -@ "$bgzip_threads" -c "$unmapped_bed" >"$unmapped_tmp"
			fi
			gzip -t -- "$unmapped_tmp" || die "invalid unmapped output for: $rel"
			mv -f -- "$unmapped_tmp" "$unmapped_output"
		else
			rm -f -- "$unmapped_output"
		fi
	done

	rm -rf -- "$tmp_root"
	tmp_root=""
	trap - EXIT
	echo "DONE: lift-bed under $dir_out"
}

[[ $# -gt 0 ]] || {
	usage >&2
	exit 2
}
case $1 in
	-h | --help)
		usage
		exit 0
		;;
	make-pfile | lift-bed)
		module=$1
		shift
		;;
	*) die "unknown module '$1'; expected make-pfile or lift-bed" ;;
esac

grch=""
input_name_prefix=chr
input_format=auto
out_files_csv=pgen
chrs_csv=""
root=""
sample_file=""
dir_input=""
dir_vcf=""
dir_pfile=""
dir_in=""
dir_out=""
chain_file=""
input_dir=""
pfile_dir=""
replace=FALSE
split_sex=FALSE
bgzip_threads=4

while (($#)); do
	case $1 in
		--grch)
			grch=${2:?missing value for --grch}
			shift 2
			;;
		--input-prefix | --vcf-prefix)
			input_name_prefix=${2:?missing value for --input-prefix}
			shift 2
			;;
		--input-format)
			input_format=${2:?missing value for --input-format}
			input_format=${input_format,,}
			shift 2
			;;
		--out-files)
			out_files_csv=${2:?missing value for --out-files}
			shift 2
			;;
		--chr)
			chrs_csv=${2:?missing value for --chr}
			shift 2
			;;
		--split-sex)
			split_sex=${2:?missing value for --split-sex}
			is_true "$split_sex" || true
			shift 2
			;;
		--chrX-male | --chrx-male)
			die "--chrX-male was replaced by --split-sex"
			;;
		--root)
			root=${2:?missing value for --root}
			shift 2
			;;
		--bgzip-threads)
			bgzip_threads=${2:?missing value for --bgzip-threads}
			shift 2
			;;
		--sample-file)
			sample_file=${2:?missing value for --sample-file}
			shift 2
			;;
		--dir-input)
			dir_input=${2:?missing value for --dir-input}
			shift 2
			;;
		--dir-vcf)
			dir_vcf=${2:?missing value for --dir-vcf}
			shift 2
			;;
		--dir-pfile | --pfile-dir)
			dir_pfile=${2:?missing value for --dir-pfile}
			shift 2
			;;
		--dir-in)
			dir_in=${2:?missing value for --dir-in}
			shift 2
			;;
		--dir-out)
			dir_out=${2:?missing value for --dir-out}
			shift 2
			;;
		--chain-file)
			chain_file=${2:?missing value for --chain-file}
			shift 2
			;;
		--replace)
			replace=${2:?missing value for --replace}
			is_true "$replace" || true
			shift 2
			;;
		-h | --help)
			usage
			exit 0
			;;
		*) die "unknown option: $1" ;;
	esac
done

if [[ $module == make-pfile ]]; then
	[[ -z $grch || $grch == 37 || $grch == 38 ]] ||
		die "make-pfile --grch must be 37 or 38 when specified"
	[[ -z $root ]] || die "make-pfile does not accept --root; use --dir-input and --dir-pfile"
	if [[ -n $dir_vcf ]]; then
		[[ -z $dir_input ]] || die "use only one of --dir-input and --dir-vcf"
		[[ $input_format == auto || $input_format == vcf ]] ||
			die "--dir-vcf conflicts with --input-format $input_format"
		dir_input=$dir_vcf
		input_format=vcf
	fi
	if [[ -z $dir_input && -z $dir_pfile ]]; then
		default_build=${grch:-37}
		dir_input=${DIR_GEN}/1kg/$default_build/vcf
		dir_pfile=${DIR_GEN}/1kg/$default_build/pfile
		input_format=vcf
	elif [[ -z $dir_input ]]; then
		dir_input=$(dirname -- "${dir_pfile%/}")/vcf
		[[ $input_format != auto ]] || input_format=vcf
	elif [[ -z $dir_pfile ]]; then
		dir_pfile=$(dirname -- "${dir_input%/}")/pfile
		if [[ $(basename -- "$(dirname -- "$(dirname -- "${dir_input%/}")")") == ygb ]]; then
			dir_pfile=$(dirname -- "${dir_input%/}")/imp
		fi
	fi
	input_dir=${dir_input%/}
	# The original YGB arrays use A1 for ties. Plain --bfile assumes A2.
	case "$(basename -- "$(realpath -m -- "$input_dir")")" in
		typ.bed🈲|typ.bed.raw) die "Use gen.sh ref-allele --grch 37 --gen-format bed --ref-first for YGB raw BED" ;;
		hap.bgen🈲|imp.bgen🈲) die "Use gen.sh ref-allele --grch 37 --gen-format bgen for YGB raw BGEN" ;;
	esac
	pfile_dir=${dir_pfile%/}
elif [[ $module == lift-bed ]]; then
	[[ -z $grch ]] || die "lift-bed does not accept --grch; the chain file determines direction"
	[[ -z $root && -z $dir_input && -z $dir_vcf && -z $dir_pfile && -z $sample_file ]] ||
		die "lift-bed accepts --dir-in, --dir-out, --chain-file, --bgzip-threads, and --replace"
	[[ -n $dir_in ]] || die "lift-bed requires --dir-in DIR"
	[[ -n $dir_out ]] || die "lift-bed requires --dir-out DIR"
	[[ -n $chain_file ]] || die "lift-bed requires --chain-file FILE"
	run_lift_bed_module
	exit 0
fi
phe_sh=${phe_sh:-$dirfunc/pheno.sh}
plink2_bin=${PLINK2_BIN:-plink2}

command -v "$plink2_bin" >/dev/null 2>&1 || die "missing PLINK2 executable: $plink2_bin"
gen_conversion_plink2_tool=$plink2_bin
gen_conversion_plink2() {
    # PLINK otherwise sizes its workspace from the entire node. Stay within
    # this job's budget while preserving all conversion/filter arguments.
    local memory_mb
    memory_mb=$(python3 -c 'import os; print(max(1, int(float(os.environ.get("WORKFLOW_MEMORY_GIB", "32")) * 1024 * .8)))')
    "$gen_conversion_plink2_tool" --threads "${OMP_NUM_THREADS:-4}" --memory "$memory_mb" "$@"
}
plink2_bin=gen_conversion_plink2
command -v awk >/dev/null 2>&1 || die "missing command: awk"
[[ -s $phe_sh ]] || die "missing chrX definitions: $phe_sh"
# shellcheck source=/dev/null
source "$phe_sh"
mkdir -p "$pfile_dir"

if [[ $input_name_prefix == */* ]]; then input_prefix=$input_name_prefix; else input_prefix=$input_dir/$input_name_prefix; fi

selected_chrs=()


# 🚩 Module dispatch
case $module in
	make-pfile) run_make_module ;;
esac
)

case ${1:-} in
    prune)
        shift
        # Reuse the checked, scheduled typed pruning/merge implementation.
        # Explicit user options follow defaults and retain normal GWAS parsing.
        exec bash "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../gwas" && pwd)/gwas.sh" \
            sparseGRM --grch 37 --chr 1-22 --sparse-grm FALSE "$@"
        ;;
    make-af|make-pfile|lift-bed) run_conversion_module "$@"; exit $? ;;
esac

# Plan every module as a .cmd before local execution or LSF submission.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
source "$SCRIPT_DIR/../0f/phenotype_jobs.sh"
# The shared scheduler checks its Python during initialization, including on a login node.
for module_arg in "$@"; do
    if [[ ${module_arg,,} =~ ^(lift-gen|ref-allele)$ ]]; then
        umask 077
        export WORKFLOW_NEEDS_R=0
        source "$SCRIPT_DIR/f/ref_paths.sh"
        lift_python=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}/bin/python
        if [[ -x $lift_python ]]; then
            export PYTHON_BIN=${PYTHON_BIN:-$lift_python} SHARED_PYTHON=${SHARED_PYTHON:-$lift_python}
        fi
        break
    fi
done
# Each YGB PFILE has its own LSF allocation. Explicit resource flags take precedence.
first_task=${1:-}
if [[ ${first_task,,} == pgs || ( $first_task == --execute && ${2:-} == pgs ) ]]; then
    umask 077
    export WORKFLOW_NEEDS_R=0
fi
if [[ ${first_task,,} == lift-gen ]]; then
    for flag in "$@"; do
        case "${flag%/}" in */37/hap|*/37/typ|*/37/imp|37/hap|37/typ|37/imp)
            set -- --cores "${YGB_THREADS:-20}" --memory-gb "${YGB_MEMORY_GIB:-80}" "$@"
            break ;;
        esac
    done
fi
ygb_job_init "$@" || exit $?
set -- "${YGB_ARGS[@]}"
source "$shared_dir/cli_dirs.sh"
script_directory_args "$SCRIPT_DIR/gen.sh" "$@"
set -- "${SCRIPT_DIRECTORY_ARGS[@]}"
worker_args=("$@")
set +H
set -eo pipefail

usage() {
	bash "${BASH_SOURCE[0]}" --help
}

init_gen_env() {
	dir0=${DIR0:-${DIR_BIG}}
	local phe_f="$shared_dir/pheno.sh"

	if [[ -f "$phe_f" ]]; then
		PHE_F=$phe_f
	elif [[ -f "$dir0/scripts/0f/pheno.sh" ]]; then
		PHE_F=$dir0/scripts/0f/pheno.sh
	else
		echo "ERROR: cannot find pheno.sh beside gen.sh or under $dir0/scripts/0f" >&2
		exit 1
	fi
	source "$PHE_F"
}

to_wsl_path() {
	local path=$1
	if [[ "$path" =~ ^[A-Za-z]:[\\/].* ]]; then
		command -v wslpath >/dev/null 2>&1 || {
			echo "ERROR: Windows path supplied but wslpath is unavailable: $path" >&2
			exit 1
		}
		wslpath -u "$path"
	else
		printf '%s\n' "$path"
	fi
}

pvar_stream() {
	cat -- "$1"
}

liftover_output_is_complete() {
	# The log is written last and acts as the completion marker.  Validate the
	# marker, dependencies, links, and PVAR rows before resuming past it.
	local input_pvar=$1 input_pgen=$2 input_psam=$3 output_pvar=$4 output_log=$5
	local output_dir output_name output_stem
	output_dir=$(dirname "$output_pvar")
	output_name=$(basename "$output_pvar")
	output_stem=${output_name%.pvar}

	[[ -s "$output_pvar" && -s "$output_log" ]] || return 1
	grep -Fqx $'project_version\t3' "$output_log" || return 1
    grep -Fqx "reference"$'\t'"$ref_fasta" "$output_log" || return 1
    grep -Fqx "chain"$'\t'"$chain_file" "$output_log" || return 1
	[[ "$output_pvar" -nt "$input_pvar" ]] || return 1
	[[ "$output_pvar" -nt "$chain_file" ]] || return 1
	[[ "$output_pvar" -nt "$ref_fasta" && "$output_pvar" -nt "$ref_fasta.fai" ]] || return 1
	[[ $ref_fasta != *.gz && $ref_fasta != *.bgz && $ref_fasta != *.bgzf ]] || [[ -s $ref_fasta.gzi && "$output_pvar" -nt "$ref_fasta.gzi" ]] || return 1
	[[ -L "$output_dir/$output_stem.pgen" && "$output_dir/$output_stem.pgen" -ef "$input_pgen" ]] || return 1
	[[ -L "$output_dir/$output_stem.psam" && "$output_dir/$output_stem.psam" -ef "$input_psam" ]] || return 1

	awk -F '\t' -v expected_input="$input_pvar" -v expected_output="$output_pvar" '
        $1=="input" {
            input_count++
            input_ok=($2==expected_input)
        }
        $1=="output" {
            output_count++
            output_ok=($2==expected_output)
        }
        $1=="total_variants" && $2 ~ /^[0-9]+$/ {
            total_count++
            total=$2+0
        }
        $1=="unique_forward_same_chr_length" && $2 ~ /^[0-9]+$/ {
            candidate_count++
            candidate=$2+0
        }
        $1=="verified_ref" && $2 ~ /^[0-9]+$/ {
            ok_count++
            ok=$2+0
        }
        $1=="failed_pos_minus_1" && $2 ~ /^[0-9]+$/ {
            fail_count++
            fail=$2+0
        }
        END {
            valid=(input_count==1 && input_ok && output_count==1 && output_ok &&
                   total_count==1 && candidate_count==1 && ok_count==1 && fail_count==1 &&
                   total>0 && candidate<=total && ok<=candidate && fail==total-ok)
            exit !valid
        }
    ' "$output_log" || return 1

	awk -v expected="$(awk -F '\t' '$1=="total_variants" {print $2}' "$output_log")" '
        /^##/ {next}
        /^#CHROM[\t ]/ {header=1; next}
        !/^#/ {if (NF<5) bad=1; n++}
        END {exit !(header && !bad && n==expected)}
    ' "$output_pvar"
}

run_ygb_lift_item() {
    PATH="$repair_env/bin:$PATH" "$repair_env/bin/python" "$SCRIPT_DIR/f/hap_lift.py" \
        --data "$repair_data" --source-fasta "$IMP_FASTA37" --target-fasta "$ref_fasta" \
        --chain "$chain_file" --threads "$YGB_THREADS" --memory "$YGB_PLINK_MEMORY_MB" \
        --group "$1" --output-group "${dir_out##*/}" --stem "$2" --runtime "$dir_runtime"
}

dispatch_ygb_lift() {
    local group=$1 pv dir chrom stem ext folder item_name plan
    local -a inputs=() cmd_files=() runner=()
    if [[ -n ${lift_group:-} ]]; then
        [[ $lift_group == "$group" ]] || { echo "ERROR: worker dataset differs from --dir-in" >&2; return 2; }
        [[ $lift_stem =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || return 2
        (( YGB_EXECUTE )) || { echo 'ERROR: --lift-item is for generated workers' >&2; return 2; }
        ygb_worker_runtime
        run_ygb_lift_item "$lift_group" "$lift_stem"
        return
    fi
    dir=$dir_in
    [[ -d $dir ]] || { echo "ERROR: missing input directory $dir" >&2; return 1; }
    shopt -s nullglob
    if [[ -n ${snp_data:-} ]]; then
        [[ -z ${lift_chr:-} && $snp_data =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo 'ERROR: use either --chr or a path-free --data BASENAME' >&2; return 2; }
        inputs=("$dir/$snp_data.pvar")
    elif [[ -n ${lift_chr:-} ]]; then
        for chrom in "${lift_chrs[@]}"; do
            inputs+=("$dir/chr$chrom.pvar")
        done
    else
        inputs=()
        local -a labels=({1..22})
        for chrom in "${labels[@]}"; do
            if [[ -f $dir/chr$chrom.pvar ]]; then inputs+=("$dir/chr$chrom.pvar"); fi
        done
        (( ${#inputs[@]} )) || { echo "ERROR: no .pvar files under $dir" >&2; return 1; }
    fi
    for pv in "${inputs[@]}"; do
        stem=${pv##*/}; stem=${stem%.pvar}
        [[ $stem =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo "ERROR: unsupported PFILE name $pv" >&2; return 1; }
        for ext in pvar pgen psam; do
            [[ -s ${pv%.pvar}.$ext ]] || { echo "ERROR: missing ${pv%.pvar}.$ext" >&2; return 1; }
        done
        [[ ! -e "$dir/$stem.pvar.zst" ]] || { echo "ERROR: conflicting PVAR for $stem" >&2; return 1; }
        [[ -s "$dir/ref_qc/$stem/complete.json" ]] || {
            echo "ERROR: Run ref-allele first. Keep $dir/ref_qc/$stem/complete.json with the corrected files." >&2
            return 1
        }
    done
    if (( YGB_EXECUTE )); then
        ygb_worker_runtime
        for pv in "${inputs[@]}"; do
            dir=${pv%/*}; stem=${pv##*/}
            run_ygb_lift_item "${dir##*/}" "${stem%.pvar}"
        done
        return
    fi
    folder=${YGB_JOB_DIR:-$dir_runtime/${dir_out##*/}/jobs}
    mkdir -p -- "$folder"
    plan=$("$YGB_PYTHON" "$shared_dir/workflow_layout.py" "$folder")
    for pv in "${inputs[@]}"; do
        dir=${pv%/*}; group=${dir##*/}; stem=${pv##*/}; stem=${stem%.pvar}
        item_name="lift.$group.$stem"
        (YGB_JOB_DIR="$plan/$item_name"; YGB_WRITE_ONLY=1
         ygb_dispatch "$item_name" "$plan" "$SCRIPT_DIR/gen.sh" lift-gen --dir-in "$dir_in" --dir-out "$dir_out" --lift-item "$group" "$stem" \
              --cores "$YGB_THREADS" --dir-runtime "$dir_runtime" --source-fasta "$IMP_FASTA37" --chain-file "$chain_file" --ref-fasta "$ref_fasta")
        local -a script=("$plan/$item_name"/*/"$item_name.cmd")
        (( ${#script[@]} == 1 )) || { echo "ERROR: missing worker plan for $pv" >&2; return 1; }
        cmd_files+=("${script[0]}")
    done
    printf '[lift-gen] %s PFILE jobs; logs in %s\n' "${#cmd_files[@]}" "$plan"
    (( ! YGB_WRITE_ONLY )) || return 0
    runner=("$YGB_PYTHON" "$shared_dir/submit_jobs.py" --submit "$submit" --jobs-N "$jobs_N" --journal "$plan/submission.jsonl")
    [[ $SUBMIT_WAIT != TRUE ]] || runner+=(--wait)
    "${runner[@]}" "${cmd_files[@]}"
}

run_liftover() {
	if [[ -n "${bim_file:-}" ]]; then
		python3 "$SCRIPT_DIR/f/gen.py" lift-bim "$(to_wsl_path "$bim_file")" \
			"$(to_wsl_path "${dir_out:?ERROR: --dir-out required}")" \
			"$(to_wsl_path "${chain_file:?ERROR: --chain-file required}")" \
			"$(to_wsl_path "${ref_fasta:-$IMP_FASTA38}")"
		return
	fi
	# Keep every PVAR row in its original position.  Only POS changes; rows that
	# cannot be mapped and verified against the target reference receive POS=-1.
	set -o pipefail
	: "${dir_in:?ERROR: lift-gen requires --dir-in}"
	: "${dir_out:?ERROR: lift-gen requires --dir-out}"
	: "${chain_file:?ERROR: lift-gen requires --chain-file}"

	dir_in=$(to_wsl_path "$dir_in")
	dir_out=$(to_wsl_path "$dir_out")
	chain_file=$(to_wsl_path "$chain_file")
	ref_fasta=$(to_wsl_path "${ref_fasta:-$IMP_FASTA38}")

	[[ -d "$dir_in" ]] || {
		echo "ERROR: input directory not found: $dir_in" >&2
		exit 1
	}
	[[ -f "$chain_file" ]] || {
		echo "ERROR: chain file not found: $chain_file" >&2
		exit 1
	}
	[[ -f "$ref_fasta" ]] || {
		echo "ERROR: GRCh38 FASTA not found: $ref_fasta" >&2
		exit 1
	}
	[[ -f "$ref_fasta.fai" ]] || {
		echo "ERROR: FASTA index not found: $ref_fasta.fai" >&2
		exit 1
	}
	[[ $ref_fasta != *.gz && $ref_fasta != *.bgz && $ref_fasta != *.bgzf ]] || [[ -s $ref_fasta.gzi ]] || {
		echo "ERROR: BGZF index not found: $ref_fasta.gzi" >&2
		exit 1
	}

	local lift_over=${LIFTOVER_BIN:-}
	if [[ -z "$lift_over" ]]; then
		if command -v liftOver >/dev/null 2>&1; then
			lift_over=$(command -v liftOver)
		elif [[ -x ${DIR_SOFTWARE}/bin/liftOver ]]; then
			lift_over=${DIR_SOFTWARE}/bin/liftOver
		else
			echo "ERROR: liftOver not found (set LIFTOVER_BIN if needed)" >&2
			exit 1
		fi
	fi
	command -v realpath >/dev/null 2>&1 || {
		echo "ERROR: realpath not found" >&2
		exit 1
	}

	mkdir -p "$dir_out"
	dir_in=$(cd "$dir_in" && pwd -P)
	dir_out=$(cd "$dir_out" && pwd -P)
	chain_file=$(cd "$(dirname "$chain_file")" && pwd -P)/$(basename "$chain_file")
	ref_fasta=$(cd "$(dirname "$ref_fasta")" && pwd -P)/$(basename "$ref_fasta")
	[[ "$dir_in" != "$dir_out" ]] || {
		echo "ERROR: --dir-in and --dir-out must differ" >&2
		exit 1
	}

	local -a pvars
	if [[ -n ${snp_data:-} ]]; then
		[[ $snp_data =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || { echo 'ERROR: --data must be a path-free pfile basename' >&2; exit 2; }
		[[ -z ${lift_chr:-} ]] || { echo 'ERROR: choose --data or --chr, not both' >&2; exit 2; }
		pvars=("$dir_in/$snp_data.pvar")
	elif [[ -n ${lift_chr:-} ]]; then
		pvars=()
        for selected_chr in "${lift_chrs[@]}"; do pvars+=("$dir_in/chr$selected_chr.pvar"); done
	else
		pvars=()
        for selected_chr in {1..22}; do
            if [[ -f $dir_in/chr$selected_chr.pvar ]]; then pvars+=("$dir_in/chr$selected_chr.pvar"); fi
        done
	fi
	((${#pvars[@]} > 0)) || { echo "ERROR: no chr*.pvar files found; use --data NAME for a named pfile" >&2; exit 1; }
	for pvar in "${pvars[@]}"; do
		[[ -f $pvar ]] || { echo "ERROR: missing $pvar" >&2; exit 1; }
	done

	local runtime_root
	runtime_root=$(to_wsl_path "$dir_runtime")
	mkdir -p "$runtime_root/logs" "$runtime_root/tmp"
	runtime_root=$(cd "$runtime_root" && pwd -P)
	export TMPDIR="$runtime_root/tmp"
	local lift_work_dir= publish_tmp=
	cleanup_liftover_work() {
        if [[ -n ${publish_tmp:-} ]]; then rm -f -- "$publish_tmp"; fi
		if [[ -n "${lift_work_dir:-}" && -d "$lift_work_dir" ]]; then
			find "$lift_work_dir" -maxdepth 1 -type f -delete
			rmdir "$lift_work_dir" 2>/dev/null || true
		fi
	}
	trap cleanup_liftover_work EXIT
	trap 'exit 130' INT TERM

	local pvar name stem pgen psam out_pvar out_log
	local out_tmp out_log_tmp
	local n_total n_candidate n_ok n_fail rel target
	for pvar in "${pvars[@]}"; do
		name=$(basename "$pvar")
		stem=${name%.pvar}
		pgen="$dir_in/$stem.pgen"
		psam="$dir_in/$stem.psam"
		[[ -e "$pgen" ]] || {
			echo "ERROR: missing companion file: $pgen" >&2
			exit 1
		}
		[[ -e "$psam" ]] || {
			echo "ERROR: missing companion file: $psam" >&2
			exit 1
		}

		out_pvar="$dir_out/$name"
		if [[ -L "$out_pvar" && $(readlink "$out_pvar") =~ /(hap|typ|imp)-lift/ ]]; then
            echo "ERROR: $out_pvar belongs to the managed YGB fileset. Specify the matching 37 input and 38 output dataset directories" >&2
            exit 2
        fi
        out_log="$runtime_root/logs/$name.liftOver.log"
		if liftover_output_is_complete "$pvar" "$pgen" "$psam" "$out_pvar" "$out_log"; then
			echo "SKIP $name (complete)"
			continue
		fi
        for companion_name in "$stem.pgen" "$stem.psam"; do
            if [[ -e "$dir_out/$companion_name" && ! -L "$dir_out/$companion_name" ]]; then
                echo "ERROR: refusing to replace regular companion $dir_out/$companion_name" >&2
                exit 1
            fi
        done
		if [[ -e "$out_pvar" || -e "$out_log" ]]; then
			echo "REGENERATE $name (existing result is incomplete or stale)"
		fi

		lift_work_dir="$runtime_root/tmp/.liftOver.${stem}.$$"
		mkdir "$lift_work_dir"
		out_tmp="$lift_work_dir/$name"
		out_log_tmp="$lift_work_dir/$name.liftOver.log"

		echo "LIFT $name"
		local -a projection_args=()
		case $(basename "$chain_file") in
			*ToHg38*) projection_args+=(--build 38) ;;
			*ToHg19*) projection_args+=(--build 37) ;;
		esac
		LIFTOVER_BIN="$lift_over" "${YGB_PYTHON:-python3}" "$SCRIPT_DIR/f/project.py" "$pvar" "$out_tmp" \
			"$chain_file" "$ref_fasta" "$lift_work_dir" "$lift_work_dir/counts" "${projection_args[@]}"
		read -r n_total n_candidate n_ok <"$lift_work_dir/counts"
		n_fail=$((n_total - n_ok))
        # Rename on the output filesystem even when the analysis mount is separate.
        publish_tmp=$(mktemp "$dir_out/.$stem.pvar.XXXXXXXX")
        ln -f -- "$out_tmp" "$publish_tmp" 2>/dev/null || cp -p -- "$out_tmp" "$publish_tmp"
        mv -fT -- "$publish_tmp" "$out_pvar"
        publish_tmp=

		local companion_name
		for target in "$pgen" "$psam"; do
			companion_name=$(basename "$target")
			if [[ -e "$dir_out/$companion_name" && ! -L "$dir_out/$companion_name" ]]; then
				echo "ERROR: refusing to replace non-symlink: $dir_out/$companion_name" >&2
				exit 1
			fi
			rel=$(realpath --relative-to="$dir_out" "$target")
			ln -sfn -- "$rel" "$dir_out/$companion_name"
		done

		{
			printf 'project_version\t3\n'
            printf 'reference\t%s\nchain\t%s\n' "$ref_fasta" "$chain_file"
			printf 'input\t%s\n' "$pvar"
			printf 'output\t%s\n' "$out_pvar"
			printf 'total_variants\t%s\n' "$n_total"
			printf 'unique_forward_same_chr_length\t%s\n' "$n_candidate"
			printf 'verified_ref\t%s\n' "$n_ok"
			printf 'failed_pos_minus_1\t%s\n' "$n_fail"
			printf 'pgen_link\t%s\n' "$(readlink "$dir_out/$stem.pgen")"
			printf 'psam_link\t%s\n' "$(readlink "$dir_out/$stem.psam")"
		} >"$out_log_tmp"
		mv -f "$out_log_tmp" "$out_log"
		echo "OK $name: total=$n_total lifted=$n_ok POS=-1=$n_fail"

		cleanup_liftover_work
		lift_work_dir=
	done
	trap - EXIT INT TERM
	echo "OK: lifted PVARs and relative pfile links written to: $dir_out"
}

publish_gen_result() {
    local source=$1 target=$2 action=${3:-move}
    mkdir -p "$(dirname "$target")"
    if [[ $(realpath -m "$source") != "$(realpath -m "$target")" ]]; then
        # Stage beside the target so publication is atomic even across filesystems.
        local staged
        staged=$(mktemp "${target}.tmp.XXXXXX")
        if ! cp -- "$source" "$staged"; then rm -f -- "$staged"; return 1; fi
        mv -f -- "$staged" "$target"
        [[ $action == keep ]] || rm -f -- "$source"
    fi
    echo "OK: final data written to: $target"
}

run_pgs() (
    set -euo pipefail
    umask 077
    init_gen_env
    local stem="$label.$weight_format" tmp offset key
    local extension=
    if [[ $weight_format == csx ]]; then extension=.gz; fi
    local target="$YGB_PGS_OUTPUT_DIR/$stem.pgs$extension"
    mkdir -p -- "$dir_out"/{logs,tmp,qc} "$YGB_PGS_OUTPUT_DIR"
    exec 9>"$YGB_PGS_OUTPUT_DIR/.$stem.lock"
    flock -n 9 || { echo "ERROR: already scoring $target" >&2; exit 2; }
    tmp=$(mktemp -d "$dir_out/tmp/$stem.XXXXXX")
    cleanup_score() {
        local logfile
        for logfile in "$tmp"/*.log; do
            [[ ! -f $logfile ]] || mv -f -- "$logfile" "$dir_out/logs/"
        done
        rm -rf -- "$tmp"
    }
    trap cleanup_score EXIT
    offset=$("$YGB_PYTHON" "$SCRIPT_DIR/f/pgs.py" prepare --format "$weight_format" \
        --file "$pgs_input" --panel "$pgs_pfile_dir" --work "$tmp")
    pgs_plink_calc --aligned-weights "$tmp/aligned.tsv" --pfile-dir "$pgs_pfile_dir" \
        --output "$tmp/raw.pgs" --label "$label" --work-dir "$tmp" \
        --status-file "$tmp/status.tsv" --threads "${pgs_threads:-$YGB_THREADS}"
    # BRiCS stores weights on ALT dosage. Restore the intercept only for scored sites.
    awk -F '\t' -v OFS='\t' -v shift="$offset" '
        NR==1 {print; next}
        NF!=3 || $1=="" || $1=="NA" || $1=="." || seen["id:"$1]++ || $2!~/^[0-9]+$/ {
            print "ERROR: duplicate or invalid PGS row " NR > "/dev/stderr"; exit 2
        }
        {v=sprintf("%.15g",$3+shift); if(tolower(v)~/nan|inf/)exit 2; print $1,$2,v}
        END {if(NR<2)exit 2}
    ' "$tmp/raw.pgs" >"$tmp/final"
    if [[ $weight_format == csx ]]; then
        gzip -n -- "$tmp/final"
        gzip -t -- "$tmp/final.gz"
    fi
    for key in match excluded; do
        mv -f -- "$tmp/$key.tsv" "$dir_out/qc/$stem.$key.tsv"
    done
    for key in variants variant_qc; do
        mv -f -- "$tmp/$label.pgs.$key.tsv" "$dir_out/qc/$stem.$key.tsv"
    done
    {
        awk -F '\t' '$1!="output" && $1!="variant_qc" && $1!="duplicate_qc"' "$tmp/status.tsv"
        printf 'weight_format\t%s\nweight_file\t%s\npanel\t%s\noffset\t%s\n' "$weight_format" "$pgs_input" "$pgs_pfile_dir" "$offset"
        printf 'variant_qc\t%s\nexcluded\t%s\noutput\t%s\n' "$dir_out/qc/$stem.variant_qc.tsv" "$dir_out/qc/$stem.excluded.tsv" "$target"
    } > "$tmp/audit"
    mv -f -- "$tmp/audit" "$dir_out/qc/$stem.status.tsv"
    publish_gen_result "$tmp/final$extension" "$target"
)

run_snp() {


	# Extract SNP data
	: "${dir_gen:?ERROR: snp requires --dir-gen}"
	: "${snp_data:?ERROR: snp requires --data imp}"
	: "${snp_file:?ERROR: snp requires --snp-file}"
	: "${snp_file_type:?ERROR: snp requires --snp-file-type bed|snp}"
	: "${dir_out:?ERROR: snp requires --dir-out}"
	: "${label:?ERROR: snp requires --label}"
	[[ "$snp_data" == imp ]] || {
		echo "ERROR: SNP calculation requires --data imp" >&2
		exit 1
	}
	[[ "$snp_file_type" == bed || "$snp_file_type" == snp ]] || {
		echo "ERROR: --snp-file-type must be bed or snp" >&2
		exit 1
	}
	if [[ "$snp_file_type" == bed ]]; then
		flank=${flank:-10000}
		[[ "$flank" =~ ^[0-9]+$ ]] || {
			echo "ERROR: --flank must be a nonnegative integer" >&2
			exit 1
		}
	elif [[ "${flank_set:-N}" == Y ]]; then
		echo "ERROR: --flank is only valid with --snp-file-type bed" >&2
		exit 1
	fi
	[[ -d "$dir_gen/$snp_data" ]] || {
		echo "ERROR: missing data directory: $dir_gen/$snp_data" >&2
		exit 1
	}
	[[ -f "$snp_file" ]] || {
		echo "ERROR: missing SNP file: $snp_file" >&2
		exit 1
	}

	dir_gen=$(cd "$dir_gen" && pwd)
	snp_file=$(cd "$(dirname "$snp_file")" && pwd)/$(basename "$snp_file")
	mkdir -p "$dir_out"
	dir_out=$(cd "$dir_out" && pwd)
	local alias_args=""
	if [[ "$snp_file_type" == snp ]]; then
		printf -v alias_args " --alias-file %q" "$snp_file"
	fi
	local export_allele_args=""
	if [[ -n ${export_allele_file:-} ]]; then
		[[ -s "$export_allele_file" ]] || { echo "Missing export allele file: $export_allele_file" >&2; exit 1; }
		export_allele_file=$(realpath -- "$export_allele_file")
		printf -v export_allele_args " --export-allele %q" "$export_allele_file"
	fi
	work_dir="$dir_out/tmp/${label}.snp-work"
	mkdir -p "$work_dir"

	if [[ "$snp_file_type" == bed ]]; then
		range_file="$work_dir/$label.flank${flank}.bed"
		awk -v flank="$flank" 'BEGIN{OFS="\t"} /^[[:space:]]*#/ || NF<3 {next} {s=$2-flank; if(s<0)s=0; print $1,s,$3+flank,(NF>=4?$4:".")}' "$snp_file" >"$range_file"
		[[ -s "$range_file" ]] || {
			echo "ERROR: no BED intervals found in $snp_file" >&2
			exit 1
		}
		extract_args="--extract bed0 \"$range_file\""
		mapfile -t chromosomes < <(awk '{c=$1; sub(/^chr/,"",c); print c}' "$range_file" | sort -uV)
	else
		extract_file="$work_dir/$label.extract.snp"
		awk 'BEGIN{FS="[[:space:]]+"}
             /^[[:space:]]*#/ || /^[[:space:]]*$/ {next}
             !seen && toupper($1) ~ /^(SNP|RSID|VARIANT|ID)$/ {seen=1; next}
             {seen=1; print $1}' "$snp_file" >"$extract_file"
		[[ -s "$extract_file" ]] || {
			echo "ERROR: no variant IDs found in $snp_file" >&2
			exit 1
		}
		if [[ $(sort "$extract_file" | uniq -d | wc -l) -gt 0 ]]; then
			echo "ERROR: duplicate variant IDs found in first column of $snp_file" >&2
			sort "$extract_file" | uniq -d | head -20 >&2
			exit 1
		fi
		extract_args="--extract \"$extract_file\""
			mapfile -t chromosomes < <(find -L "$dir_gen/imp" -maxdepth 1 -type f -name 'chr*.pgen' -printf '%f\n' | sed -nE 's/^chr([1-9]|1[0-9]|2[0-2]|X)\.pgen$/\1/p' | sort -uV)
	fi
	((${#chromosomes[@]} > 0)) || {
		echo "ERROR: no chromosome data files found" >&2
		exit 1
	}

	for chr in "${chromosomes[@]}"; do
			[[ -f "$dir_gen/$snp_data/chr$chr.pgen" && -f "$dir_gen/$snp_data/chr$chr.pvar" && -f "$dir_gen/$snp_data/chr$chr.psam" ]] || {
				echo "ERROR: incomplete $snp_data pfiles for chr$chr" >&2
				exit 1
			}
	done

	cmd_file="$work_dir/$label.worker.sh"
	{
		cat <<EOF2
#!/bin/bash -l
set +H
set -e

scratch=\$(mktemp -d "$work_dir/run.XXXXXX")
trap 'rm -rf -- "\$scratch"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP
cd "\$scratch"
rm -f merge-list.txt
for chr in ${chromosomes[*]}; do
        input_args="--pfile \"$dir_gen/$snp_data/chr\$chr\""
    set +e
    eval plink2 --threads "$YGB_THREADS" --memory "$YGB_PLINK_MEMORY_MB" \$input_args $extract_args --make-pgen --out "chr\$chr"
    plink_status=\$?
    set -e
    if (( plink_status != 0 )); then
        if grep -Eq 'No variants remaining|No variants loaded|0 variants remaining' "chr\$chr.log"; then
            echo "WARN: no variants extracted from chr\$chr" >&2
            rm -f "chr\$chr.pgen" "chr\$chr.pvar" "chr\$chr.psam"
            continue
        fi
        echo "ERROR: PLINK extraction failed for chr\$chr (exit \$plink_status)" >&2
        exit "\$plink_status"
    fi
    if awk '!/^#/{found=1} END{exit !found}' "chr\$chr.pvar"; then
        echo "chr\$chr" >> merge-list.txt
    else
        rm -f "chr\$chr.pgen" "chr\$chr.pvar" "chr\$chr.psam"
        echo "WARN: no variants extracted from chr\$chr" >&2
    fi
done
[[ -s merge-list.txt ]] || { echo "ERROR: no variants were extracted" >&2; exit 1; }
if [[ \$(wc -l < merge-list.txt) -eq 1 ]]; then
    merged=\$(head -1 merge-list.txt)
else
    merged=merged
    plink2 --threads "$YGB_THREADS" --memory "$YGB_PLINK_MEMORY_MB" --pmerge-list merge-list.txt --make-pgen --out "\$merged"
    while read -r part; do rm -f "\$part.pgen" "\$part.pvar" "\$part.psam"; done < merge-list.txt
fi
python3 "$SCRIPT_DIR/f/gen.py" export --output "$dir_out/$label.raw.gz" $alias_args -- plink2 --threads "$YGB_THREADS" --memory "$YGB_PLINK_MEMORY_MB" --pfile "\$merged" --export A $export_allele_args
EOF2
	} >"$cmd_file"
	chmod +x "$cmd_file"

	bash "$cmd_file"
	publish_gen_result "$dir_out/$label.raw.gz" "${YGB_SNP_OUTPUT_DIR:-$dir_gen/imp}/$label.raw.gz"
}

run_apoe() {


	# Extract APOE haplotype
	# e1: C-T; e2: T-T; e3: T-C; e4: C-C
	dir0=${DIR_WORK}
	dirout=$(realpath -m -- "${dir_out:-$ANALYSIS_ROOT/gen/apoe}")
	dir_gen=${dir_gen:-$DIR_GEN/ygb/37}
	mkdir -p "$dirout/tmp/apoe" "$dirout/jobs" "$dirout/logs"

	cat >"$dirout/jobs/apoe.worker.sh" <<EOF2
#!/bin/bash -l
set +H
set -e

workdir=\$(mktemp -d "$dirout/tmp/apoe/run.XXXXXX")
trap 'rm -rf -- "\$workdir"' EXIT
cd "\$workdir"
printf '%s\n' rs429358 rs7412 > apoe.snps
plink2 --threads "$YGB_THREADS" --memory "$YGB_PLINK_MEMORY_MB" --pfile "$dir_gen/hap/chr19" --extract apoe.snps --export vcf id-paste=iid bgz --out apoe
python3 "$SCRIPT_DIR/f/gen.py" apoe apoe.vcf.gz apoe.hap
awk 'NR>1{print \$2}' apoe.hap | sort | uniq -c > apoe.hap.count.txt
cat apoe.hap.count.txt
mv -f apoe.hap apoe.hap.count.txt "$dirout/"
mv -f apoe.log "$dirout/logs/"
EOF2
	chmod +x "$dirout/jobs/apoe.worker.sh"

	bash "$dirout/jobs/apoe.worker.sh"
	publish_gen_result "$dirout/apoe.hap" "$dir_gen/hap/apoe.hap" keep
}

pos_args=()
weight_format=csx
weight_dir=
weight_file=
pgs_traits=
gwas_set=main
align_format=pgen
align_first=0
align_psam=
align_samples=
lift_source_fasta=
hap_typ_ref=
align_build=
align_replace=FALSE
align_dosage=AUTO
lift_in_given=0
lift_out_given=0
flank=
flank_set=N
while [[ $# -gt 0 ]]; do
	case "$1" in
		-h | --help)
			usage
			exit 0
			;;
        --dir-samples) align_samples=${2:?missing --dir-samples}; shift 2 ;;
        --source-fasta) lift_source_fasta=${2:?missing --source-fasta}; shift 2 ;;
        --bed-psam) align_psam=${2:?missing --bed-psam}; shift 2 ;;
        --ref-first) align_first=1; shift ;;
        --hap-typ-ref) hap_typ_ref=${2:?missing --hap-typ-ref}; shift 2 ;;
        --gen-format) align_format=${2:?missing --gen-format}; shift 2 ;;
        --grch) align_build=${2:?missing --grch}; shift 2 ;;
        --replace) align_replace=${2:?missing --replace}; shift 2 ;;
        --vcf-dosage) align_dosage=${2:?missing --vcf-dosage}; shift 2 ;;
        --lift-item)
            lift_group=${2:?missing dataset}
            lift_stem=${3:?missing PFILE basename}
            shift 3
            ;;
		--dir-gen)
			dir_gen=${2:?ERROR: --dir-gen needs a value}
			shift 2
			;;
		--data)
			snp_data=${2:?ERROR: --data needs a value}
			shift 2
			;;
		--snp-file)
			snp_file=${2:?ERROR: --snp-file needs a value}
			shift 2
			;;
		--export-allele)
			export_allele_file=${2:?ERROR: --export-allele needs a file}
			shift 2
			;;
		--snp-file-type)
			snp_file_type=${2:?ERROR: --snp-file-type needs a value}
			shift 2
			;;
		--flank)
			flank=${2:?ERROR: --flank needs a value}
			flank_set=Y
			shift 2
			;;
		--chr)
			lift_chr=${2:?ERROR: --chr needs a value}
			[[ $lift_chr != ,* && $lift_chr != *, && $lift_chr != *,,* ]] || { echo "ERROR: empty chromosome" >&2; exit 2; }
            IFS=, read -ra lift_parts <<< "$lift_chr"
            lift_chrs=()
            for part in "${lift_parts[@]}"; do
                part=${part#chr}
                [[ ${part,,} != autosome ]] || part=1-22
                if [[ $part =~ ^([1-9]|1[0-9]|2[0-2])-(chr)?([1-9]|1[0-9]|2[0-2])$ ]]; then
                    lo=${BASH_REMATCH[1]}
                    hi=${BASH_REMATCH[3]}
                    (( lo <= hi )) || { echo "ERROR: descending --chr range: $part" >&2; exit 2; }
                    for ((n=lo; n<=hi; n++)); do lift_chrs+=("$n"); done
                else
                    lift_chrs+=("$part")
                fi
            done
            for i in "${!lift_chrs[@]}"; do
                [[ ${lift_chrs[i]} =~ ^([1-9]|1[0-9]|2[0-6]|X|X\.male|Y|XY|MT|M)$ ]] || { echo "ERROR: invalid --chr: ${lift_chrs[i]}" >&2; exit 2; }
                for ((j=0; j<i; j++)); do
                    [[ ${lift_chrs[j]} != "${lift_chrs[i]}" ]] || { echo "ERROR: repeated chromosome: ${lift_chrs[i]}" >&2; exit 2; }
                done
            done
            shift 2
			;;
		--bim-file)
			bim_file=${2:?ERROR: --bim-file needs a value}
			shift 2
			;;
		--dir-runtime)
			dir_runtime=${2:?ERROR: --dir-runtime needs a value}
			shift 2
			;;
		--dir-in)
			dir_in=${2:?ERROR: --dir-in needs a value}
            lift_in_given=1
			shift 2
			;;
        --traits|--trait) pgs_traits=${2:?missing --traits}; shift 2 ;;
        --format|--weight-file-format) weight_format=${2:?missing --weight-file-format}; shift 2 ;;
        --dir-weight-file) weight_dir=${2:?missing --dir-weight-file}; shift 2 ;;
        --weight-file) weight_file=${2:?missing --weight-file}; shift 2 ;;
        --gwas-set) gwas_set=${2:?missing --gwas-set}; shift 2 ;;
		--pgs-pfile-dir)
			pgs_pfile_dir=${2:?ERROR: --pgs-pfile-dir needs a value}
			shift 2
			;;
		--pgs-threads)
			pgs_threads=${2:?ERROR: --pgs-threads needs a value}
			shift 2
			;;
		--dir-out)
			dir_out=${2:?ERROR: --dir-out needs a value}
            lift_out_given=1
			shift 2
			;;
		--chain-file)
			chain_file=${2:?ERROR: --chain-file needs a value}
			shift 2
			;;
		--ref-fasta)
			ref_fasta=${2:?ERROR: --ref-fasta needs a value}
			shift 2
			;;
		--label)
			label=${2:?ERROR: --label needs a value}
			shift 2
			;;
		--*)
			echo "Unknown option: $1" >&2
			usage >&2
			exit 1
			;;
		*)
			pos_args+=("$1")
			shift
			;;
	esac
done
if ((${#pos_args[@]} > 1)); then
	echo "ERROR: too many positional arguments: ${pos_args[*]}" >&2
	usage >&2
	exit 1
fi

task=${pos_args[0]:-all}
task=$(echo "$task" | tr '[:upper:]' '[:lower:]')

case "$task" in pgs|lift-gen|ref-allele|snp|apoe|all) ;; *) echo "ERROR: unknown task: $task" >&2; exit 2 ;; esac
if [[ -n ${label:-} && ! $label =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then
    echo 'ERROR: --label must be a path-free name' >&2; exit 2
fi
if [[ -n ${pgs_threads:-} ]]; then
    [[ $pgs_threads =~ ^[1-9][0-9]*$ ]] || { echo 'ERROR: --pgs-threads must be positive' >&2; exit 2; }
    (( pgs_threads <= WORKFLOW_CORES )) || { echo 'ERROR: --pgs-threads exceeds --cores' >&2; exit 2; }
    (( YGB_THREADS >= pgs_threads )) || YGB_THREADS=$pgs_threads
fi
pgs_gen=${dir_gen:-$DIR_GEN/ygb/38}
dir_gen=${dir_gen:-$DIR_GEN/ygb/37}
case "$task" in
    snp)
        snp_data=${snp_data:-imp}
        label=${label:-snp}
        dir_out=${dir_out:-$ANALYSIS_ROOT/gen/snp}
        ;;
esac
# Default SNP list: first column is the variant ID, second is its output alias.
case "$task" in
    snp|all)
        snp_file=${snp_file:-$DIR_YGB/common/snp.lst}
        snp_file_type=${snp_file_type:-snp}
        ;;
esac
if [[ -n $lift_source_fasta && $task != lift-gen ]]; then
    echo 'ERROR: --source-fasta is for lift-gen. Use --ref-fasta for ref-allele.' >&2
    exit 2
fi
if [[ -n $hap_typ_ref && $task != ref-allele ]]; then
    echo 'ERROR: --hap-typ-ref requires ref-allele' >&2
    exit 2
fi
if [[ -n $align_samples && $task != ref-allele ]]; then
    echo 'ERROR: --dir-samples is for ref-allele with BED or BGEN input.' >&2
    exit 2
fi
if [[ $task != ref-allele && ( $align_first == 1 || -n $align_psam ) ]]; then
    echo "ERROR: --ref-first and --bed-psam belong to gen.sh ref-allele" >&2
    exit 2
fi
# Filter only wholly absent groups. Reject broken prefix sets in the normal validators.
skip_absent() {
    local kind=$1 dir=$2 ch ext found
    local -a keep=() suffixes
    [[ -d $dir && -n ${lift_chr:-} ]] || return 0
    case $kind in
        bed) suffixes=(bed bim fam fam.raw) ;;
        bgen) suffixes=(bgen bgen.bgi sample sample.raw) ;;
        pgen) suffixes=(pgen pgen.pgi pvar pvar.zst psam) ;;
        vcf) suffixes=(vcf vcf.gz vcf.bgz vcf.bgzf) ;;
        *) return 0 ;;
    esac
    for ch in "${lift_chrs[@]}"; do
        found=0
        for ext in "${suffixes[@]}"; do
            if [[ -e "$dir/chr$ch.$ext" || -L "$dir/chr$ch.$ext" ]]; then found=1; break; fi
        done
        if [[ -n $align_samples && ( -e "$align_samples/chr$ch.fam" || -e "$align_samples/chr$ch.sample" ) ]]; then found=1; fi
        if (( found )); then keep+=("$ch"); else echo "SKIP $dir/chr$ch (absent)"; fi
    done
    (( ${#keep[@]} )) || exit 0
    lift_chrs=("${keep[@]}")
}
if [[ $task == ref-allele ]]; then
    (( lift_in_given && lift_out_given )) || { echo "ERROR: ref-allele requires --dir-in and --dir-out" >&2; exit 2; }
    dir_in=$(realpath -m -- "$(to_wsl_path "$dir_in")")
    dir_out=$(realpath -m -- "$(to_wsl_path "$dir_out")")
    if [[ -n ${snp_data:-} ]]; then echo "ERROR: select one REF dataset with --dir-in and --dir-out" >&2; exit 2; fi
    if [[ -n $align_samples ]]; then align_samples=$(realpath -e -- "$(to_wsl_path "$align_samples")"); fi
    skip_absent "${align_format,,}" "$dir_in"
    if [[ "$dir_in/" =~ /(37|38)/ ]]; then
        detected=${BASH_REMATCH[1]}
        [[ -z $align_build || $align_build == "$detected" ]] || { echo 'ERROR: conflicting input build and --grch' >&2; exit 2; }
        align_build=$detected
    fi
    case $align_build in
        37) ref_fasta=${ref_fasta:-$IMP_FASTA37} ;;
        38) ref_fasta=${ref_fasta:-$IMP_FASTA38} ;;
        *) echo 'ERROR: specify --grch 37 or 38 when the build is absent from --dir-in' >&2; exit 2 ;;
    esac
    ref_fasta=$(realpath -m -- "$(to_wsl_path "$ref_fasta")")
    align_args=(--dir-in "$dir_in" --dir-out "$dir_out" --fasta "$ref_fasta" --grch "$align_build"
                --gen-format "${align_format,,}" --replace "${align_replace^^}" --vcf-dosage "${align_dosage^^}"
                --threads "$YGB_THREADS" --chrom "${lift_chrs[@]}")
    IMP_ENV=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}
    if [[ ${align_format,,} == bed && $align_build == 37 && ( ${dir_in##*/} == typ.bed🈲 || ${dir_in##*/} == typ.bed.raw ) && $align_first == 0 ]]; then
        echo "YGB raw BED: applying --ref-first for FASTA ties (BIM A1)."
        align_first=1
    fi
    (( ! align_first )) || align_args+=(--ref-first)
    if [[ -n $hap_typ_ref ]]; then
        hap_typ_ref=$(realpath -e -- "$(to_wsl_path "$hap_typ_ref")")
        align_args+=(--hap-typ-ref "$hap_typ_ref")
    fi
    [[ -z $align_samples ]] || align_args+=(--dir-samples "$align_samples")
    [[ -z $align_psam ]] || align_args+=(--bed-psam "$(realpath -e -- "$(to_wsl_path "$align_psam")")")
    OS_PATH_KEYS+=(WORKFLOW_NEEDS_R PYTHON_BIN SHARED_PYTHON IMP_ENV IMP_FASTA37 IMP_FASTA38 PLINK2_BIN PLINK2)
    if (( ! YGB_EXECUTE )); then
        "$YGB_PYTHON" "$SCRIPT_DIR/f/ref_allele.py" "${align_args[@]}" --check
        ygb_dispatch "gen.ref-allele.${dir_out##*/}" "$ANALYSIS_ROOT/gen/ref-allele/${dir_out##*/}" "$SCRIPT_DIR/gen.sh" "${worker_args[@]}"
        exit $?
    fi
    ygb_worker_runtime
    if [[ -d "$IMP_ENV/bin" ]]; then export PATH="$IMP_ENV/bin:$PATH"; fi
    align_plink=${PLINK2_BIN:-}
    if [[ -z $align_plink ]]; then align_plink=$(command -v plink2 || printf '%s' "${PLINK2:-plink2}"); fi
    exec "$YGB_PYTHON" "$SCRIPT_DIR/f/ref_allele.py" "${align_args[@]}" --memory "$YGB_PLINK_MEMORY_MB" --plink2 "$align_plink"
fi
if [[ $task == lift-gen ]]; then
    chain_file=${chain_file:-$IMP_CHAIN_DIR/hg19ToHg38.over.chain.gz}
    ref_fasta=${ref_fasta:-$IMP_FASTA38}
    if [[ -z ${bim_file:-} ]]; then
        if (( ! lift_in_given || ! lift_out_given )); then
            echo 'Usage: ./gen.sh lift-gen --dir-in DIR --dir-out DIR [--chr CSV]' >&2
            exit 2
        fi
        dir_in=$(realpath -m -- "$(to_wsl_path "$dir_in")")
        dir_out=$(realpath -m -- "$(to_wsl_path "$dir_out")")
    fi
    if [[ -n ${dir_in:-} && -z ${bim_file:-} ]]; then
        ygb_group=${dir_in##*/}
        source_build=${dir_in%/*}
        repair_data=${source_build%/*}
        lift_target="$repair_data/38/$ygb_group"
        if [[ $ygb_group == imp || $ygb_group == hap ]]; then
            lift_target+=.LIFT
        fi
        if [[ $source_build == "$repair_data/37" && $ygb_group =~ ^(hap|typ|imp)$ &&
              $dir_out != "$lift_target" ]]; then
            echo "ERROR: Use --dir-out $lift_target to build independent YGB genotypes." >&2
            exit 2
        fi
        if [[ $source_build == "$repair_data/37" && $ygb_group =~ ^(hap|typ|imp)\.NEW$ ]]; then
            echo "ERROR: review ref_qc and switch the complete .NEW directory to its canonical name first." >&2
            exit 2
        fi
        if [[ $source_build != "$repair_data/37" || $dir_out != "$lift_target" ]]; then ygb_group=; fi
    fi
    if [[ -n ${dir_out:-} && -z ${bim_file:-} && ( $dir_out == */ygb/38/hap || $dir_out == */ygb/38/imp ) ]]; then
        echo "ERROR: reserved new YGB release $dir_out. Use the matching .LIFT destination." >&2; exit 2
    fi
    if [[ -f ${dir_out:-}/.chm-imputation.json ]]; then
        echo "ERROR: this directory belongs to the new phased CHM13 imputation: $dir_out" >&2; exit 2
    fi
    if [[ -n $lift_source_fasta && ! ${ygb_group:-} =~ ^(hap|typ|imp)$ ]]; then
        echo "ERROR: --source-fasta requires matching YGB 37 and 38 dataset paths." >&2
        exit 2
    fi
    if [[ ${ygb_group:-} =~ ^(hap|typ|imp)$ ]]; then
        if [[ -n $lift_source_fasta ]]; then IMP_FASTA37=$(to_wsl_path "$lift_source_fasta"); fi
        if [[ -f "$dir_out/.ygb_phase.json" ]]; then
            echo "ERROR: refusing to replace an already published hap dataset." >&2
            exit 2
        fi
        if [[ -z ${lift_group:-} && -z ${snp_data:-} ]]; then skip_absent pgen "$dir_in"; fi
        dir_runtime=$(realpath -m -- "${dir_runtime:-$ANALYSIS_ROOT/gen/liftOver}")
        if [[ $dir_runtime == "$source_build" || $dir_runtime == "$source_build/"* ]]; then
            echo 'ERROR: lift-gen runtime must be outside the read-only 37 directory' >&2
            exit 2
        fi
        repair_env=$(realpath -m -- "${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}")
        export IMP_DATA=$repair_data IMP_ENV=$repair_env
        YGB_PYTHON=$repair_env/bin/python
        [[ -x $YGB_PYTHON ]] || { echo "Run ./install.sh env first: missing $YGB_PYTHON" >&2; exit 1; }
        export PYTHON_BIN=$YGB_PYTHON SHARED_PYTHON=$YGB_PYTHON
        OS_PATH_KEYS+=(WORKFLOW_NEEDS_R PYTHON_BIN SHARED_PYTHON IMP_DATA IMP_ENV IMP_FASTA37 IMP_FASTA38 IMP_CHAIN_DIR PLINK2_BIN)
        for ref in "$IMP_FASTA37" "$ref_fasta"; do
            [[ -s $ref && -s $ref.fai ]] || { echo "Missing FASTA or .fai: $ref" >&2; exit 1; }
            case $ref in *.gz|*.bgz|*.bgzf) [[ -s $ref.gzi ]] || { echo "Missing $ref.gzi" >&2; exit 1; } ;; esac
        done
        [[ -s $chain_file ]] || { echo "Missing chain: $chain_file" >&2; exit 1; }
        dispatch_ygb_lift "$ygb_group"
        exit $?
    fi
    if [[ -n ${lift_group:-} ]]; then echo 'ERROR: YGB worker requires matching explicit 37/38 directories' >&2; exit 2; fi
    if [[ -z ${dir_runtime:-} ]]; then
        dir_runtime="$ANALYSIS_ROOT/gen/liftOver/generic/$(printf '%s' "${dir_out:-}" | sha256sum | cut -c1-16)"
    fi
fi
# Validate required arguments before dispatch; data scans and tools run in the worker.
case "$task" in
    snp|all) : "${snp_data:?ERROR: snp requires --data}" "${snp_file:?ERROR: snp requires --snp-file}"         "${snp_file_type:?ERROR: snp requires --snp-file-type}" "${dir_out:?ERROR: snp requires --dir-out}" "${label:?ERROR: snp requires --label}" ;;
    lift-gen) : "${dir_out:?ERROR: lift-gen requires --dir-out}" "${chain_file:?ERROR: lift-gen requires --chain-file}"
        [[ -n ${bim_file:-} ]] || : "${dir_in:?ERROR: lift-gen requires --dir-in}" ;;
esac
dir_gen=${dir_gen:-$DIR_GEN/ygb/37}
# SNP and PGS calculations must use imputed pgen inputs, never typed inputs.
case "$task" in
    snp|all)
        [[ "$snp_data" == imp ]] || { echo 'ERROR: SNP calculation requires --data imp' >&2; exit 2; }
        ;;
esac
if [[ $task == pgs || $task == all ]]; then
    [[ -z $pgs_traits || -z ${label:-} ]] || { echo 'Use --label or --traits, not both' >&2; exit 2; }
    pgs_traits=${pgs_traits:-${label:-}}
    [[ -n $pgs_traits ]] || { echo 'ERROR: pgs requires --label Y or --traits Y1,Y2,...' >&2; exit 2; }
    if [[ $pgs_traits == *,* && ( $task == all || $YGB_EXECUTE == 1 ) ]]; then
        echo 'ERROR: multiple traits require the pgs launcher' >&2; exit 2
    fi
    case "$weight_format" in csx|top|cojo) ;; *) echo 'ERROR: --weight-file-format must be top, cojo or csx' >&2; exit 2 ;; esac
    pgs_gen=$(to_wsl_path "$pgs_gen")
    pgs_pfile_dir=$(to_wsl_path "${pgs_pfile_dir:-$pgs_gen/imp}")
    pgs_resolved=$(realpath -m -- "$pgs_pfile_dir")
    [[ ${align_build:-38} == 38 && ${pgs_resolved##*/} =~ ^imp([.][A-Za-z0-9_-]+)*$ &&
       $pgs_resolved != */typ/* && $pgs_resolved != */37/* && $pgs_gen/ != */37/* ]] || {
        echo 'ERROR: PGS requires a GRCh38 imputed pgen directory (imp, imp.2 or imp.LIFT)' >&2; exit 2;
    }
    [[ -z $weight_dir ]] || weight_dir=$(to_wsl_path "$weight_dir")
    [[ -z $weight_file ]] || weight_file=$(to_wsl_path "$weight_file")
    pgs_override=${YGB_PGS_OUTPUT_DIR:-}
    export YGB_PGS_OUTPUT_DIR
    export PYTHONDONTWRITEBYTECODE=1
    paths=$("$YGB_PYTHON" "$SCRIPT_DIR/f/pgs.py" resolve --format "$weight_format" --traits "$pgs_traits" \
        --gwas-root "$DIR_GWAS" --gwas-set "$gwas_set" --directory "$weight_dir" --file "$weight_file")
    while IFS=$'\t' read -r trait path; do
        YGB_PGS_OUTPUT_DIR=$(realpath -m -- "${pgs_override:-$DIR_GWAS/$gwas_set/common/$trait/pgs/$weight_format}")
        work=${dir_out:-$ANALYSIS_ROOT/gen/pgs/$weight_format/$trait}
        if [[ -n ${dir_out:-} && $pgs_traits == *,* ]]; then work=$work/$trait; fi
        work=$(realpath -m -- "$(to_wsl_path "$work")")
        if (( ! YGB_EXECUTE )) && [[ $task == pgs ]]; then
            ( ygb_dispatch "gen.pgs.$weight_format.$trait" "$work" "$SCRIPT_DIR/gen.sh" pgs \
                --label "$trait" --gwas-set "$gwas_set" --weight-file-format "$weight_format" --weight-file "$path" \
                --dir-gen "$pgs_gen" --pgs-pfile-dir "$pgs_pfile_dir" \
                --pgs-threads "${pgs_threads:-$YGB_THREADS}" --dir-out "$work" )
        else
            label=$trait
            pgs_input=$path
            dir_out=$work
        fi
    done <<<"$paths"
    if (( ! YGB_EXECUTE )) && [[ $task == pgs ]]; then exit 0; fi
fi
job_root=${dir_out:-$ANALYSIS_ROOT/gen/$task}
if [[ $task == lift-gen ]]; then job_root=$dir_runtime; fi
ygb_dispatch "gen.$task${label:+.$label}" "$job_root" "$SCRIPT_DIR/gen.sh" "${worker_args[@]}"
ygb_worker_runtime
if [[ $task == pgs || $task == all ]]; then
    PGS_PLINK_MEMORY_MB=${PGS_PLINK_MEMORY_MB:-8192}
    [[ $PGS_PLINK_MEMORY_MB =~ ^[1-9][0-9]*$ ]] && (( PGS_PLINK_MEMORY_MB <= YGB_MEMORY_GIB * 1024 )) || {
        echo 'ERROR: PGS_PLINK_MEMORY_MB exceeds the job RAM budget or is invalid' >&2; exit 2;
    }
    export PGS_PLINK_MEMORY_MB
fi

case "$task" in
	pgs) run_pgs ;;
	lift-gen) run_liftover ;;
	snp) run_snp ;;
	apoe) run_apoe ;;
	all)
		run_pgs
		run_snp
		run_apoe
		;;
	*)
		echo "ERROR: unknown task: $task" >&2
		usage >&2
		exit 1
		;;
esac
