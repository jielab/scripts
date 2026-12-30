#!/usr/bin/env bash
# ARG stage driver, normally entered through 1.arg.sh.
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || $1 == -h || $1 == --help ) ]]; then
    cat <<'HELP'
GU | Internal GRCh38 ARG stages
Usage:
  ./f/arg.sh prep_vcf --in FILE --out FILE --chr 22 --build 38 --threads 8
  Use 1.arg.sh for public planning and execution.
Examples:
  cd /work/sph-huangj/scripts/gu
  ./1.arg.sh run --target 1kg --grch 38 --method tsinfer --chr 22 --threads 8 --queue 38 --plan-only
  ./1.arg.sh run --target 1kg --grch 38 --method tsinfer --chr 22 --threads 8 --queue 38
HELP
    exit 0
fi
export DIR_RUNTIME_TMP=${DIR_RUNTIME_TMP:-/tmp}
set -euo pipefail
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
arg_source_prefix() {
	local name=chr$2
	[[ $2 != X ]] || name=chrX.male
	printf '%s/%s\n' "$1" "$name"
}

gu_validate_chrx_male_vcf() {
	local vcf=${1:?gu_validate_chrx_male_vcf requires VCF}
	local build=${2:?gu_validate_chrx_male_vcf requires BUILD}
	local panel=${3:?gu_validate_chrx_male_vcf requires SAMPLE_PANEL}
	local p1s p1e p2s p2e contig region first work bad variants bad_record
	command -v bcftools >/dev/null 2>&1 || {
		echo "ERROR: bcftools is required to validate $vcf" >&2
		return 2
	}
	[[ -s $vcf && -s $panel ]] || {
		echo "ERROR: chrX.male VCF validation needs VCF and sample/sex metadata" >&2
		return 2
	}
	case "${build,,}" in
		38 | b38 | grch38 | hg38)
			build=38
			p1s=10001
			p1e=2781479
			p2s=155701383
			p2e=156030895
			;;
		*)
			echo "ERROR: chrX.male validation needs GRCh38, got: $build" >&2
			return 2
			;;
	esac
	contig=$(bcftools view -h "$vcf" | awk -F'[=,>]' '
    /^##contig=<ID=/{id=$3;if(id=="X"||id=="chrX"||id=="23"){print id;exit}}')
	[[ -n $contig ]] || {
		echo "ERROR: no X/chrX/23 contig in $vcf" >&2
		return 2
	}
	variants=$(bcftools index -n "$vcf") || {
		echo "ERROR: could not count indexed variants in $vcf" >&2
		return 2
	}
	[[ $variants =~ ^[1-9][0-9]*$ ]] || {
		echo "ERROR: chrX.male VCF has no variants: $vcf" >&2
		return 2
	}
	bad_record=$(bcftools index -s "$vcf" | awk -v expected="$contig" '$3+0>0&&$1!=expected{print "non-X contig "$1;exit}') || {
		echo "ERROR: could not inspect indexed chromosome records in $vcf" >&2
		return 2
	}
	[[ -z $bad_record ]] || {
		echo "ERROR: chrX.male VCF violates the pure haploid-X contract: $bad_record" >&2
		return 2
	}
	# bcftools stats computes ploidy counts without emitting every GT. PSC columns
	# 4-6 count diploid SNP calls and PSI columns 8-11 count diploid indel calls;
	# a pure male X export must have zero in all of them and nonzero haploid SNPs.
	bad_record=$(bcftools stats -s - "$vcf" | awk '
    $1=="PSC"{n++;dip=$4+$5+$6;hap+=$12+$13;if(dip>0&&bad=="")bad="diploid SNP calls for sample "$3}
    $1=="PSI"{dip=$8+$9+$10+$11;if(dip>0&&bad=="")bad="diploid indel calls for sample "$3}
    END{if(!n&&bad=="")bad="no per-sample genotype statistics";if(!hap&&bad=="")bad="no nonmissing haploid SNP calls";if(bad!="")print bad}') || {
		echo "ERROR: could not inspect genotype ploidy statistics in $vcf" >&2
		return 2
	}
	[[ -z $bad_record ]] || {
		echo "ERROR: chrX.male VCF violates the pure haploid-X contract: $bad_record" >&2
		return 2
	}
	for region in "$contig:$p1s-$p1e" "$contig:$p2s-$p2e"; do
		# bcftools -r uses record-overlap semantics and can return a non-PAR SV
		# whose POS is outside PAR but INFO/END crosses the boundary. PLINK2 pfile
		# chromosome partitioning and --extract bed0 are POS-based, so test POS.
		first=$(bcftools query -r "$region" -f '%POS\n' "$vcf" | awk -F '[:-]' -v r="$region" '
      BEGIN{split(r,a,/[:-]/);lo=a[2]+0;hi=a[3]+0}$1>=lo&&$1<=hi{print;exit}')
		[[ -z $first ]] || {
			echo "ERROR: chrX.male VCF contains a PAR variant in $region" >&2
			return 2
		}
	done

	work=$(mktemp -d "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-x-vcf-check.XXXXXX")
	bcftools query -l "$vcf" | sort -u >"$work/vcf.samples"
	awk 'BEGIN{FS="[[:space:]]+"}
    NR==1{for(i=1;i<=NF;i++){x=tolower($i);sub(/^#/,"",x);if(x=="sample"||x=="iid")id=i;if(x=="sex")sex=i};next}
    NF{v=tolower($sex);if(v=="1"||v=="m"||v=="male")print $id}' "$panel" | sort -u >"$work/male.samples"
	bad=$(comm -3 "$work/vcf.samples" "$work/male.samples" | sed -n '1p')
	if [[ -n $bad || ! -s $work/vcf.samples ]]; then
		echo "ERROR: chrX.male VCF samples are not exactly the male sample set from $panel" >&2
		rm -rf -- "$work"
		return 2
	fi
	local samples
	samples=$(awk 'END{print NR+0}' "$work/vcf.samples")
	rm -rf -- "$work"
	printf 'chrX.male VCF validation=PASS build=GRCh%s variants=%s male_samples=%s PAR_variants=0 source=%s\n' \
		"$build" "$variants" "$samples" "$vcf"
}

# Wait for every PID explicitly; short successful jobs must not turn into wait -n=127.
refgen_children=()
refgen_stop_tree() {
	local pid=$1 child
	while read -r child; do [[ -z $child ]] || refgen_stop_tree "$child"; done < <(pgrep -P "$pid" || true)
	kill -TERM "$pid" 2>/dev/null || true
}
refgen_stop_jobs() {
	local pid
	for pid in "${refgen_children[@]}"; do refgen_stop_tree "$pid"; done
	for pid in "${refgen_children[@]}"; do wait "$pid" 2>/dev/null || true; done
	refgen_children=()
}
run_parallel() {
    local fn=$1 c pid failed=0 limit=${BRICS_ARG_JOBS:-${JOBS:-1}}
    local -a active=()
    shift
    refgen_children=()
    for c in "$@"; do
        while ((${#refgen_children[@]} >= limit)); do
            active=()
            for pid in "${refgen_children[@]}"; do
                if kill -0 "$pid" 2>/dev/null; then
                    active+=("$pid")
                else
                    wait "$pid" || failed=1
                fi
            done
            refgen_children=("${active[@]}")
            if ((failed)); then
                for pid in "${refgen_children[@]}"; do wait "$pid" || true; done
                refgen_children=()
                echo "ERROR: $fn failed; no further jobs started" >&2
                return 1
            fi
            ((${#refgen_children[@]} < limit)) || sleep 0.2
        done
        "$fn" "$c" &
        refgen_children+=("$!")
    done
    for pid in "${refgen_children[@]}"; do wait "$pid" || failed=1; done
    refgen_children=()
    ((failed == 0)) || { echo "ERROR: $fn failed" >&2; return 1; }
}
# AA-aware VCF preparation shared by prep_gen and build.
prepared_record() {
	local c=$1 in index
	in=$(arg_source_prefix "$IN_DIR" "$c").vcf.gz
	[[ -s $in ]] || {
		echo "ERROR: missing phased VCF: $in" >&2
		return 1
	}
	if [[ -s $in.tbi ]]; then index=$in.tbi; elif [[ -s $in.csi ]]; then index=$in.csi; else
		echo "ERROR: missing VCF index: $in" >&2
		return 1
	fi
	python3 "$HERE/arg.py" cache --file "$in" --file "$index" --text-file "$HERE/arg.sh" --text-file "$HERE/arg.py" --value "missing_max=$MISS;mac_min=$MAC;build=$REFGEN_GRCH"
	if [[ $c == X ]]; then
		python3 "$HERE/arg.py" cache --text-file "$HERE/arg.py"
		[[ ! -s ${REFGEN_PFILE_DIR}/chrX.male.psam ]] || python3 "$HERE/arg.py" cache --text-file "${REFGEN_PFILE_DIR}/chrX.male.psam"
	fi
}
prep_one() {
	local c=$1 in out meta expected replace_word=FALSE
	in=$(arg_source_prefix "$IN_DIR" "$c").vcf.gz
	out=$(prepared_vcf "$c")
	meta=$out.input.meta.tsv
	expected=$WORK/chr$c.prepared.meta.tsv
	prepared_record "$c" >"$expected"
	if [[ $REPLACE == FALSE && -s $out && -s $out.tbi && -s $meta ]] && cmp -s "$expected" "$meta"; then
		python3 "$HERE/arg.py" cache --file "$out" --file "$out.tbi" >"$expected.outputs"
		if cmp -s "$expected.outputs" "$out.outputs.json"; then
			echo "SKIP verified ARG VCF: $out"
			return
		fi
	fi
	rm -f "$meta" "$out.outputs.json"
	[[ $REPLACE == FALSE && ! -e $out ]] || replace_word=TRUE
	local -a x_args=()
	if [[ $c == X && -s ${REFGEN_PFILE_DIR}/chrX.male.psam ]]; then x_args+=(--x-psam "${REFGEN_PFILE_DIR}/chrX.male.psam"); fi
	bash "$HERE/arg.sh" prep_vcf --in "$in" --out "$out" --threads "$THREADS" --missing-max "$MISS" --mac-min "$MAC" --tmp-root "$(tmp_for "$c")" --replace "$replace_word" --chr "$c" --build "$REFGEN_GRCH" "${x_args[@]}"
	if [[ $c == X ]]; then
		(
			: # X validation defined in this driver
			gu_validate_chrx_male_vcf "$out" "$REFGEN_GRCH" "$REFGEN_SAMPLE_FILE"
		)
	fi
	python3 "$HERE/arg.py" cache --file "$out" --file "$out.tbi" >"$out.outputs.json.next"
	mv -f "$out.outputs.json.next" "$out.outputs.json"
	mv -f "$expected" "$meta"
}

arg_cli() (
	set -euo pipefail
	local -a singer_args=("$@")
	local singer_requested=0
	for ((i = 0; i < $#; i++)); do
		if [[ ${singer_args[i]} == --method && ${singer_args[i + 1]:-} == singer ]]; then singer_requested=1; fi
	done
	if ((singer_requested)); then
		local runtime=$GU_ENV_PREFIX
		[[ -x $runtime/bin/python ]] || {
			echo "ERROR: check your gu environment and GU_SINGER_HOME" >&2
			exit 2
		}
		export PYTHONNOUSERSITE=1
		exec "$runtime/bin/python" -u "$HERE/arg.py" singer "${singer_args[@]}"
	fi
	HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)

	usage() { exec bash "$HERE/../1.arg.sh" --help; }

	die() {
		echo "ERROR: $*" >&2
		exit 2
	}
	bool() { case "${1^^}" in TRUE | T | YES | Y | 1 | ON) echo TRUE ;; FALSE | F | NO | N | 0 | OFF) echo FALSE ;; *) die "expected TRUE or FALSE, got: $1" ;; esac }
	need() { [[ $# -ge 2 && -n ${2:-} && ${2:-} != --* ]] || die "$1 requires a value"; }

	method=tsinfer
	format=native
	action=
	dir_gen=
	target=1kg
	arg_dir=
	dir_pfile=
	dir_vcf=
	map_dir=
	map_pattern=
	ancestry_file=
	sample_file=
	scratch=
	custom_keep=
	arg_needle_home=
	chrs=
	grch=38
	replace=FALSE
	full=FALSE
	affinity=FALSE
	max_individuals=20000
	seed_haplotypes=4000
	anchors_per_pop=1000
	threads=$WORKFLOW_CORES
	jobs=$WORKFLOW_CORES
	missing_max=0.05
	missing_set=0
	mac_min=2
	sample_match_min_work=50000000
	gen4arg_dir=
	extract=
	needle_mode=auto
	maf_min=0.001
	normalize=TRUE
	normalize_demography=
	seed=20260904
	features=auto
	x_odd_male=drop-last
	threads_mode=wgs
	threads_demography=
	threads_fit=FALSE
	mutation_rate=1.25e-8

	while (($#)); do
		case "$1" in
			--method)
				need "$@"
				method=${2,,}
				shift 2
				;;
			--format)
				need "$@"
				format=${2,,}
				shift 2
				;;
			--action)
				need "$@"
				action=${2,,}
				shift 2
				;;
			--target)
				need "$@"
				target=$2; shift 2 ;;
			--dir-target | --dir-gen)
				need "$@"
				dir_gen=${2%/}
				shift 2
				;;
			--dir-arg)
				need "$@"
				arg_dir=${2%/}
				shift 2
				;;
			--dir-pfile)
				need "$@"
				dir_pfile=${2%/}
				shift 2
				;;
			--dir-vcf)
				need "$@"
				dir_vcf=${2%/}
				shift 2
				;;
			--dir-map)
				need "$@"
				map_dir=${2%/}
				shift 2
				;;
			--map-pattern)
				need "$@"
				map_pattern=$2
				shift 2
				;;
			--ancestry-file)
				need "$@"
				ancestry_file=$2
				shift 2
				;;
			--sample-panel)
				need "$@"
				sample_file=$2
				shift 2
				;;
			--scratch)
				need "$@"
				scratch=${2%/}
				shift 2
				;;
			--keep)
				need "$@"
				custom_keep=$2
				shift 2
				;;
			--arg-needle-home)
				need "$@"
				arg_needle_home=${2%/}
				shift 2
				;;
			--chr)
				need "$@"
				chrs=$2
				shift 2
				;;
			--grch)
				need "$@"
				grch=${2,,}
				shift 2
				;;
			--replace)
				need "$@"
				replace=$(bool "$2")
				shift 2
				;;
			--full)
				need "$@"
				full=$(bool "$2")
				shift 2
				;;
			--affinity)
				need "$@"
				affinity=$(bool "$2")
				shift 2
				;;
			--max-individuals)
				need "$@"
				max_individuals=$2
				shift 2
				;;
			--seed-haplotypes)
				need "$@"
				seed_haplotypes=$2
				shift 2
				;;
			--anchors-per-pop)
				need "$@"
				anchors_per_pop=$2
				shift 2
				;;
			--threads)
				need "$@"
				threads=$2
				shift 2
				;;
			--jobs)
				need "$@"
				jobs=$2
				shift 2
				;;
			--missing-max)
				need "$@"
				missing_max=$2
				missing_set=1
				shift 2
				;;
			--mac-min)
				need "$@"
				mac_min=$2
				shift 2
				;;
			--sample-match-min-work)
				need "$@"
				sample_match_min_work=$2
				shift 2
				;;
			--dir-gen4arg)
				need "$@"
				gen4arg_dir=${2%/}
				shift 2
				;;
			--keep-snv)
				need "$@"
				extract=$2
				shift 2
				;;
			--needle-mode)
				need "$@"
				needle_mode=$2
				shift 2
				;;
			--maf-min)
				need "$@"
				maf_min=$2
				shift 2
				;;
			--normalize)
				need "$@"
				normalize=$(bool "$2")
				shift 2
				;;
			--normalize-demography)
				need "$@"
				normalize_demography=$2
				shift 2
				;;
			--seed)
				need "$@"
				seed=$2
				shift 2
				;;
			--features)
				need "$@"
				features=$(bool "$2")
				shift 2
				;;
			--x-odd-male)
				need "$@"
				x_odd_male=$2
				shift 2
				;;
			--threads-mode)
				need "$@"
				threads_mode=$2
				shift 2
				;;
			--demography)
				need "$@"
				threads_demography=$2
				shift 2
				;;
			--threads-fit-to-data)
				need "$@"
				threads_fit=$(bool "$2")
				shift 2
				;;
			--mutation-rate)
				need "$@"
				mutation_rate=$2
				shift 2
				;;
			-h | --help)
				usage
				exit 0
				;;
			*) die "unknown build option: $1" ;;
		esac
	done

	case "$method" in tsinfer | singer) ;; *) die "--method must be tsinfer or singer" ;; esac
	case "$x_odd_male" in error | drop-last) ;; *) die '--x-odd-male must be error or drop-last' ;; esac
	if [[ $method != tsinfer && $missing_set == 0 ]]; then missing_max=0; fi
	if [[ $method == tsinfer && -n $extract ]]; then die '--keep-snv is currently a Needle option; tsinfer uses AA-aware sequence variants'; fi
	case "$format" in native | trace) ;; *) die "--format must be native or trace" ;; esac
	case "$grch" in 38 | b38 | grch38 | hg38) grch=38 ;; *) die "--grch must be 38" ;; esac
	for pair in "threads:$threads" "jobs:$jobs" "max-individuals:$max_individuals" "seed-haplotypes:$seed_haplotypes" "anchors-per-pop:$anchors_per_pop"; do
		name=${pair%%:*}
		value=${pair#*:}
		[[ $value =~ ^[0-9]+$ ]] || die "--$name must be a non-negative integer"
	done
	((threads > 0 && jobs > 0 && seed_haplotypes > 0)) || die "--threads, --jobs and --seed-haplotypes must be positive"

	[[ $target =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "invalid --target: $target"
	dir_gen=${dir_gen:-$GU_REF_ROOT/$target/$grch}
	[[ -d $dir_gen ]] || die "--dir-target does not exist: $dir_gen"
	base=${dir_gen##*/}
	case "$base" in pfile | hap | typ | vcf | imp | gen) gen_root=$(dirname -- "$dir_gen") ;; *) gen_root=$dir_gen ;; esac
	if [[ -z $arg_dir ]]; then
		arg_dir=$GU_ANALYSIS_BASE/arg/$(basename -- "$(dirname -- "$gen_root")")/$grch/$method
	fi
	map_dir=${map_dir:-$GU_REF_ROOT/hm3/$grch/gmap}
	sample_file=${sample_file:-$gen_root/samples.txt}
	if [[ -z $ancestry_file ]]; then
		if [[ -s $sample_file ]]; then
			ancestry_file=$sample_file
		else
			ancestry_file=$GU_REF_ROOT/ygb/38/pca.proj/ygb.ancestry.auto.tsv.gz
		fi
	fi
	if [[ -z $dir_pfile ]]; then
		if find "$dir_gen" -maxdepth 1 -type f -name 'chr*.pgen' -print -quit 2>/dev/null | grep -q .; then
			dir_pfile=$dir_gen
		elif [[ $target == ygb || $(basename -- "$(dirname -- "$gen_root")") == ygb ]]; then
			dir_pfile=$gen_root/imp
		elif find "$gen_root/hap" -maxdepth 1 -type f -name 'chr*.pgen' -print -quit 2>/dev/null | grep -q .; then
			dir_pfile=$gen_root/hap
		else
			dir_pfile=$gen_root/pfile
		fi
	fi
	dir_vcf=${dir_vcf:-$gen_root/vcf}
	gen_root=$(realpath "$gen_root")
	dir_pfile=$(realpath -m "$dir_pfile")
	dir_vcf=$(realpath -m "$dir_vcf")
	arg_dir=$(realpath -m "$arg_dir")
	dataset=$(basename -- "$(dirname -- "$gen_root")")
	identity=$(printf '%s\n' "$gen_root" "$dir_pfile" "$arg_dir" | sha256sum | cut -c1-16)
	scratch=${scratch:-$GU_ANALYSIS_BASE/arg/tmp/${dataset}.b${grch}.${identity}}
	scratch=$(realpath -m "$scratch")
	if [[ -z $gen4arg_dir ]]; then
		gen4arg_dir=${arg_dir}.prepared
	fi
	gen4arg_dir=$(realpath -m "$gen4arg_dir")
	[[ $gen4arg_dir != "$dir_pfile" && $gen4arg_dir != "$dir_vcf" && $gen4arg_dir != "$arg_dir" ]] || die 'prepared, source and ARG directories must be distinct'
	[[ -z $extract || -s $extract ]] || die "missing --keep-snv file: $extract"
	case "$needle_mode" in auto | array | sequence) ;; *) die '--needle-mode must be auto, array or sequence' ;; esac
	if [[ $needle_mode == auto ]]; then
		if [[ ${dataset,,} == 1kg && -z $extract ]]; then needle_mode=sequence; else needle_mode=array; fi
	fi
	[[ -z $normalize_demography || -s $normalize_demography ]] || die 'missing --normalize-demography file'
	[[ $seed =~ ^[0-9]+$ ]] || die '--seed must be a nonnegative integer'
	python3 - "$maf_min" "$missing_max" "$mac_min" <<'PY'
import sys
assert 0 <= float(sys.argv[1]) < .5, 'maf-min must be in [0,.5)'
assert 0 <= float(sys.argv[2]) < 1, 'missing-max must be in [0,1)'
assert int(sys.argv[3]) >= 1, 'mac-min must be positive'
PY
	chrs=${chrs:-1-22,X}
	chrs=${chrs//,/ }
	chrs=${chrs//;/ }
	chrs=$(
		python3 - "$chrs" "$method" <<'PY'
import re,sys
out=[]
for token in sys.argv[1].split():
    token=re.sub('^chr','',token,flags=re.I).upper()
    if token=='AUTOSOME': token='1-22'
    if '-' in token:
        a,b=map(int,token.split('-'))
        if not 1 <= a <= b <= 22: raise SystemExit('Invalid chromosome range')
        out.extend(map(str,range(a,b+1)))
    else: out.append(token)
out=['X' if x.upper() in ('X','23') else x for x in out]
allowed=set(map(str,range(1,23))) | {'X'}
if not out or not set(out)<=allowed: raise SystemExit('Unsupported chromosome selection')
print(' '.join(dict.fromkeys(out)))
PY
	)
	if [[ ${REFGEN_GEN4ARG_ONLY:-0} == 1 ]]; then action=prepare; fi

	if [[ $method == threads ]]; then
		action=${action:-all}
		[[ $action != build ]] || action=all
		case "$action" in all | prepare | infer | convert | check) ;; *) die "bad threads --action=$action" ;; esac
		case "$threads_mode" in wgs | array) ;; *) die '--threads-mode must be wgs or array' ;; esac
		[[ -z $threads_demography || -s $threads_demography ]] || die 'missing --demography file'
		[[ $features != TRUE && $affinity != TRUE ]] || die 'Threads supports ARG and TRACE output; --features/--affinity are Needle-only'
		[[ -d $dir_pfile ]] || die "phased PGEN directory is missing: $dir_pfile"
	elif [[ $method == needle ]]; then
		action=${action:-all}
		case "$action" in all | prepare | infer | convert | features | affinity | check) ;; *) die "bad needle --action=$action" ;; esac
		[[ -d $dir_pfile ]] || die "phased PGEN/BGEN directory is missing: $dir_pfile"
		[[ -d $map_dir || -n $map_pattern ]] || die "genetic maps are missing: $map_dir"
		[[ -s $ancestry_file ]] || die "ancestry table is missing: $ancestry_file"
	else
		action=${action:-build}
		[[ $action == all ]] && action=build
		case "$action" in build | prepare | check) ;; *) die "bad tsinfer --action=$action" ;; esac
		[[ -d $dir_vcf ]] || die "phased VCF directory is missing: $dir_vcf"
	fi

	export REFGEN_ARG_METHOD=$method REFGEN_ARG_ACTION=$action REFGEN_ARG_FORMAT=$format REFGEN_GEN_ROOT=$gen_root
	export REFGEN_ARG_DIR=$arg_dir REFGEN_PFILE_DIR=$dir_pfile REFGEN_VCF_DIR=$dir_vcf
	export REFGEN_MAP_DIR=$map_dir REFGEN_MAP_PATTERN=$map_pattern REFGEN_ANCESTRY_FILE=$ancestry_file
	export REFGEN_SAMPLE_FILE=$sample_file REFGEN_ARG_SCRATCH=$scratch REFGEN_ARG_KEEP=$custom_keep
	export REFGEN_ARG_NEEDLE_HOME=$arg_needle_home REFGEN_ARG_CHRS=$chrs REFGEN_GRCH=$grch
	export REFGEN_REPLACE=$replace REFGEN_ARG_FULL=$full REFGEN_ARG_AFFINITY=$affinity
	export REFGEN_MAX_INDIVIDUALS=$max_individuals REFGEN_SEED_HAPLOTYPES=$seed_haplotypes
	export REFGEN_ANCHORS_PER_POP=$anchors_per_pop REFGEN_THREADS=$threads REFGEN_JOBS=$jobs
	export REFGEN_MISSING_MAX=$missing_max REFGEN_MAC_MIN=$mac_min
	export REFGEN_SAMPLE_MATCH_MIN_WORK=$sample_match_min_work
	export REFGEN_GEN4ARG_DIR=$gen4arg_dir REFGEN_EXTRACT=$extract REFGEN_NEEDLE_MODE=$needle_mode
	export REFGEN_ARG_MAF_MIN=$maf_min REFGEN_ARG_GENO_MAX=$missing_max REFGEN_SEED=$seed
	export REFGEN_ARG_NORMALIZE=$normalize REFGEN_NORMALIZE_DEMOGRAPHY=$normalize_demography
	export REFGEN_X_ODD_MALE=$x_odd_male
	export REFGEN_THREADS_MODE=$threads_mode REFGEN_THREADS_DEMOGRAPHY=$threads_demography
	export REFGEN_THREADS_FIT=$threads_fit REFGEN_THREADS_MUTATION_RATE=$mutation_rate
	if [[ $features == auto ]]; then [[ $format == trace || $method == threads ]] && features=FALSE || features=TRUE; fi
	export REFGEN_ARG_FEATURES=$features

	if [[ $action == check ]]; then
		[[ -d $arg_dir ]] || die "ARG directory is missing: $arg_dir"
	else
		mkdir -p "$gen4arg_dir"
		# Keep lock files permanently: unlinking a flock file permits two lock inodes.
		exec 8>"$gen4arg_dir/.refgen.lock"
		flock -n 8 || die "another build/prep_gen is still using prepared data: $gen4arg_dir. Wait for that task to finish, then rerun this command; verified inputs and inference checkpoints will be reused."
		if [[ $action != prepare ]]; then
			mkdir -p "$arg_dir"
			exec 9>"$arg_dir/.refgen.lock"
			flock -n 9 || die "another build is still using ARG output: $arg_dir. Wait for that task to finish, then rerun this command."
		fi
	fi
	if [[ $action == prepare ]]; then
		echo "prep_gen method=$method build=GRCh$grch chr=$chrs dir-target=$gen_root output=$gen4arg_dir"
	else
		echo "build method=$method format=$format action=$action build=GRCh$grch chr=$chrs dir-target=$gen_root input=$gen4arg_dir output=$arg_dir"
	fi
	if [[ $method == needle ]]; then echo "Needle input mode=$needle_mode SNPs=${extract:-all-QC-passing} maf-min=$maf_min missing-max=$missing_max"; fi
	bash "$HERE/arg.sh" "$method"
	if [[ $action != prepare && $action != check && ! ($method == threads && $action == infer) ]]; then
		# Retain the input/output locks until validation finishes. A failed check
		# must propagate to the caller instead of reporting a successful build.
		# Threads validates inside its driver so the per-chromosome timing
		# includes the complete check. Other engines still validate here.
		if [[ $method != threads ]]; then
			export REFGEN_ARG_ACTION=check
			bash "$HERE/arg.sh" "$method"
		fi
		echo "BUILD PASS: output validation complete: $arg_dir"
	fi

)

arg_tsinfer() (
	set -euo pipefail

	HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
	GU_F=$HERE
	for f in arg.py; do
		[[ -s $GU_F/$f ]] || {
			echo "ERROR: ARG helper is missing: $GU_F/$f" >&2
			exit 2
		}
	done

	GU_ENV=${GU_ENV_PREFIX:-$HOME/anaconda3/envs/gu}
	[[ ! -x $GU_ENV/bin/python ]] || export PATH="$GU_ENV/bin:$PATH"
	export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1

	ACTION=${REFGEN_ARG_ACTION:-build}
	IN_DIR=${REFGEN_VCF_DIR:?}
	OUT_DIR=${REFGEN_ARG_DIR:?}
	ARG_VCF_DIR=${REFGEN_GEN4ARG_DIR:?}
	THREADS=${REFGEN_THREADS:-8}
	export JOBS=${REFGEN_JOBS:-1}
	SAMPLE_MATCH_MIN_WORK=${REFGEN_SAMPLE_MATCH_MIN_WORK:-50000000}
	export MISS=${REFGEN_MISSING_MAX:-0.05}
	export MAC=${REFGEN_MAC_MIN:-2}
	REPLACE=${REFGEN_REPLACE:-FALSE}
	FORMAT=${REFGEN_ARG_FORMAT:-native}
	TRACE_DIR=$OUT_DIR/trace/tsinfer
	TMP_PARENT=${REFGEN_TSINFER_TMP_ROOT:-$OUT_DIR/.work}
	WORK=
	if [[ $ACTION == check ]]; then
		[[ -d $OUT_DIR ]] || {
			echo "ERROR: ARG directory is missing: $OUT_DIR" >&2
			exit 2
		}
	else
		mkdir -p "$ARG_VCF_DIR" "$TMP_PARENT"
		[[ $ACTION == prepare ]] || mkdir -p "$OUT_DIR"
		TMP_PARENT=$(cd -- "$TMP_PARENT" && pwd -P)
		# A retry must be able to find checkpoints from the same output task.
		# The outer output lock prevents concurrent writers; arg.py additionally
		# binds checkpoints to the input, options, code and package versions.
		WORK="$TMP_PARENT/task.$(printf '%s' "$OUT_DIR" | sha256sum | cut -c1-20)"
		mkdir -p "$WORK"
		cleanup() {
			local status=$?
			if ((status != 0)); then
				echo "[ARG] Preserving failed-run checkpoints: $WORK" >&2
				return "$status"
			fi
			case "$WORK" in "$TMP_PARENT"/task.*) rm -rf -- "$WORK" ;; *) echo "WARNING: refusing to remove unexpected temporary path: $WORK" >&2 ;; esac
		}
		trap cleanup EXIT
	fi

	CHRS=$(
		python3 - "${REFGEN_ARG_CHRS:-1-22,X}" <<'PY'
import re,sys
out=[]
for x in re.split(r"[,;\s]+",sys.argv[1].strip()):
    x=re.sub(r"^chr","",x,flags=re.I)
    m=re.fullmatch(r"(\d+)-(\d+)",x)
    if m: out += [str(i) for i in range(int(m[1]),int(m[2])+1)]
    elif x: out.append(x.upper())
print(" ".join(dict.fromkeys(out)))
PY
	)

	prepared_vcf() { printf '%s/chr%s.vcf.gz\n' "$ARG_VCF_DIR" "$1"; }
	tmp_for() { printf '%s/chr%s\n' "$WORK" "$1"; }

	build_record() {
		local c=$1
		prepared_record "$c"
		python3 - <<'PY'
import importlib.metadata, json, sys
from pathlib import Path
names = ('tsinfer', 'tsdate', 'tskit', 'zarr', 'numpy', 'numcodecs', 'msprime')
versions = {}
for name in names:
    try: versions[name] = importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError: versions[name] = 'not-installed'
print('scientific_runtime\t' + json.dumps(dict(python=str(Path(sys.executable).resolve()), version=sys.version, packages=versions), sort_keys=True))
PY
		python3 "$HERE/arg.py" cache --text-file "$HERE/arg.sh" --text-file "$GU_F/arg.py" --file "$(prepared_vcf "$c")" --file "$(prepared_vcf "$c").input.meta.tsv"
		printf 'sample_match_min_work\t%s\nrecombination_rate\t%s\nmutation_rate\t%s\none_bit\t%s\n' \
			"$SAMPLE_MATCH_MIN_WORK" "${REFGEN_RECOMB_RATE:-1e-8}" "${REFGEN_MUT_RATE:-1.25e-8}" "${REFGEN_ARG_ONE_BIT:-0}"
	}
	build_one() {
		local c=$1 in out meta expected
		local -a extra=()
		in=$(prepared_vcf "$c")
		out=$OUT_DIR/chr$c.trees
		meta=$out.input.meta.tsv
		expected=$WORK/chr$c.arg.meta.tsv
		build_record "$c" >"$expected"
		[[ ${REFGEN_ARG_ONE_BIT:-0} != 1 ]] || extra+=(--one-bit)
		if [[ $REPLACE == FALSE && -s $out && -s $meta && -s $OUT_DIR/chr$c.sample_map.tsv && -s $OUT_DIR/chr$c.arg_qc.json ]] && cmp -s "$expected" "$meta"; then
			python3 "$HERE/arg.py" cache --file "$out" --file "$OUT_DIR/chr$c.sample_map.tsv" --file "$OUT_DIR/chr$c.arg_qc.json" >"$expected.outputs"
			if cmp -s "$expected.outputs" "$out.outputs.json"; then
				check_one "$c"
				echo "SKIP verified tsinfer ARG: $out"
				return
			fi
		fi
		rm -f "$meta" "$out.outputs.json"
		python3 "$GU_F/arg.py" infer-tsinfer --chr "$c" --vcf "$in" --out "$out" --sample-map "$OUT_DIR/chr$c.sample_map.tsv" \
			--qc-json "$OUT_DIR/chr$c.arg_qc.json" --threads "$THREADS" --tmp-root "$(tmp_for "$c")" \
			--sample-match-min-work "$SAMPLE_MATCH_MIN_WORK" --recombination-rate "${REFGEN_RECOMB_RATE:-1e-8}" \
			--mutation-rate "${REFGEN_MUT_RATE:-1.25e-8}" "${extra[@]}"
		python3 "$GU_F/arg.py" check-tsinfer --trees "$out" --sample-map "$OUT_DIR/chr$c.sample_map.tsv" \
			--qc-json "$OUT_DIR/chr$c.arg_qc.json" --input-vcf "$in" --chr "$c"
		python3 "$HERE/arg.py" cache --file "$out" --file "$OUT_DIR/chr$c.sample_map.tsv" --file "$OUT_DIR/chr$c.arg_qc.json" >"$out.outputs.json.next"
		mv -f "$out.outputs.json.next" "$out.outputs.json"
		mv -f "$expected" "$meta"
	}
	check_one() {
		local c=$1 tree=$OUT_DIR/chr$1.trees map=$OUT_DIR/chr$1.sample_map.tsv qc=$OUT_DIR/chr$1.arg_qc.json
		for f in "$tree" "$map" "$qc"; do [[ -s $f ]] || {
			echo "ERROR: missing GU TRACE ARG output for chr$c: $f" >&2
			return 1
		}; done
		if [[ $c == X ]]; then
			(
				: # X validation defined in this driver
				gu_validate_chrx_male_vcf "$(prepared_vcf "$c")" "$REFGEN_GRCH" "$REFGEN_SAMPLE_FILE"
			)
			python3 "$GU_F/arg.py" check-tsinfer --trees "$tree" --sample-map "$map" --qc-json "$qc" --input-vcf "$(prepared_vcf "$c")" --chr "$c"
			return
		fi
		python3 - "$tree" "$map" "$qc" "$c" <<'PY'
import csv,json,sys,tskit
tree,sample_map,qc,chrom=sys.argv[1:]
ts=tskit.load(tree)
with open(sample_map,newline="") as f: n=sum(1 for _ in csv.DictReader(f,delimiter="\t"))
with open(qc) as f: json.load(f)
if min(ts.num_trees,ts.num_sites,ts.num_samples,n)<1: raise SystemExit(f"ERROR: empty GU TRACE ARG for chr{chrom}")
if n != ts.num_samples: raise SystemExit(f"ERROR: sample map rows {n} != tree samples {ts.num_samples} for chr{chrom}")
print(f"tsinfer CHECK PASS chr{chrom} trees={ts.num_trees} samples={ts.num_samples} sites={ts.num_sites}")
PY
	}
	trace_one() {
		local c=$1
		local -a cmd=(python3 "$HERE/arg.py" trace --method tsinfer
			--tree "$OUT_DIR/chr$c.trees" --sample-map "$OUT_DIR/chr$c.sample_map.tsv"
			--out-dir "$TRACE_DIR" --chr "$c")
		[[ $ACTION != check ]] || cmd+=(--check)
		[[ $REPLACE == FALSE ]] || cmd+=(--replace)
		"${cmd[@]}"
	}

	trap 'refgen_stop_jobs; exit 130' INT
	trap 'refgen_stop_jobs; exit 143' TERM
	trap 'refgen_stop_jobs; exit 129' HUP
	build_chr() {
		prep_one "$1"
		build_one "$1"
	}
	read -r -a CHR_ARRAY <<<"$CHRS"

	case "$ACTION" in
		prepare) run_parallel prep_one "${CHR_ARRAY[@]}" ;;
		build)
			run_parallel build_chr "${CHR_ARRAY[@]}"
			cat >"$OUT_DIR/ARG_TSINFER_BUILD.txt" <<META
created=$(date -Is)
producer=$HERE/../1.arg.sh build
method=tsinfer
build=GRCh${REFGEN_GRCH:-38}
vcf_dir=$IN_DIR
chromosomes=$CHRS
META
			;;
		check) run_parallel check_one "${CHR_ARRAY[@]}" ;;
	esac
	if [[ $FORMAT == trace && $ACTION != prepare ]]; then
		run_parallel trace_one "${CHR_ARRAY[@]}"
		if [[ $ACTION != check ]]; then
			printf 'method\ttsinfer\nformat\ttrace\nbuild\tGRCh%s\nchromosomes\t%s\n' \
				"${REFGEN_GRCH:-38}" "$CHRS" >"$TRACE_DIR/ARG_TRACE_BUILD.tsv"
		fi
	fi
	echo "tsinfer ARG data preparation $ACTION complete: $OUT_DIR"

)

arg_prep_vcf() (
	# Prepare phased VCF input for ARG inference.
	set -euo pipefail

	usage() {
		cat <<'USAGE'
Modules:
    prep_vcf  Filter phased VCF with ancestral alleles

Main options:
    --threads N           threads (default: shared --cores)
    --missing-max X       require F_MISSING < X (default: 0.05)
    --mac-min N           require minor allele count >= N (default: 2)
    --dir-tmp-root DIR        temporary work root (default: ${DIR_RUNTIME_TMP}/gu-arg-vcf-$USER)
    --ref-fasta FILE      optional reference FASTA for REF validation/normalization
    --replace TRUE|FALSE  replace an existing output (default: FALSE)
    Input must be phased, indexed and contain INFO/AA.

Examples:
    ./1.arg.sh prep_gen --method tsinfer --target 1kg --grch 38 --chr 22
USAGE
	}

	die() {
		echo "ERROR: $*" >&2
		exit 1
	}
	need() { command -v "$1" >/dev/null 2>&1 || die "required command not found: $1"; }
	ensure_fill_tags() {
		if bcftools plugin -l 2>/dev/null | grep -Fx fill-tags >/dev/null; then return 0; fi
		if env -u BCFTOOLS_PLUGINS bcftools plugin -l 2>/dev/null | grep -Fx fill-tags >/dev/null; then
			unset BCFTOOLS_PLUGINS
			return 0
		fi
		return 1
	}

	in="" out="" threads=4 missing_max=0.05 mac_min=2
	tmp_root=${ARG_TMP_ROOT:-${DIR_RUNTIME_TMP}/gu-arg-vcf-${USER:-user}}
	ref_fasta="" replace=0 chrom="" build=38 x_psam=""
	while (($#)); do
		case "$1" in
			--in)
				[[ $# -ge 2 ]] || die "--in requires a file"
				in=$2
				shift 2
				;;
			--out)
				[[ $# -ge 2 ]] || die "--out requires a file"
				out=$2
				shift 2
				;;
			--threads)
				[[ $# -ge 2 && $2 =~ ^[1-9][0-9]*$ ]] || die "--threads requires a positive integer"
				threads=$2
				shift 2
				;;
			--missing-max)
				[[ $# -ge 2 ]] || die "--missing-max requires a number"
				missing_max=$2
				shift 2
				;;
			--mac-min)
				[[ $# -ge 2 && $2 =~ ^[1-9][0-9]*$ ]] || die "--mac-min requires a positive integer"
				mac_min=$2
				shift 2
				;;
			--tmp-root)
				[[ $# -ge 2 ]] || die "--tmp-root requires a directory"
				tmp_root=$2
				shift 2
				;;
			--ref-fasta)
				[[ $# -ge 2 ]] || die "--ref-fasta requires a file"
				ref_fasta=$2
				shift 2
				;;
			--chr)
				chrom=$2
				shift 2
				;;
			--build)
				build=$2
				[[ $build == 38 ]] || die "Only GRCh38 is supported"
				shift 2
				;;
			--x-psam)
				x_psam=$2
				shift 2
				;;
			--replace)
				[[ $# -ge 2 ]] || die "--replace requires TRUE or FALSE"
				case "${2,,}" in true | 1 | yes) replace=1 ;; false | 0 | no) replace=0 ;; *) die "--replace requires TRUE or FALSE" ;; esac
				shift 2
				;;
			-h | --help)
				usage
				exit 0
				;;
			*) die "unknown option: $1" ;;
		esac
	done

	[[ -n $in && -n $out ]] || {
		usage >&2
		exit 1
	}
	[[ $out == *.vcf.gz ]] || die "output must end in .vcf.gz: $out"
	if [[ -s $out && -s $out.tbi && $replace -eq 0 ]]; then
		echo "SKIP: prepared ARG VCF already exists: $out"
		exit 0
	fi
	[[ -s $in ]] || die "input VCF is missing or empty: $in"
	[[ -z $ref_fasta || -s $ref_fasta ]] || die "reference FASTA is missing: $ref_fasta"
	for cmd in bcftools bgzip tabix awk sed stat; do need "$cmd"; done
	ensure_fill_tags || die "bcftools fill-tags plugin is unavailable"
	ARG_BCFTOOLS_BIN=$(type -P bcftools)
	bcftools() {
		"$ARG_BCFTOOLS_BIN" "$@" 2> >(sed '/^Warning: cannot determine contig names given the \.csi index alone$/d' >&2)
	}
	bcftools view -h "$in" | grep '^##INFO=<ID=AA,' >/dev/null || die "input VCF has no INFO/AA header: $in"
	python3 - "$missing_max" <<'PY' || die "--missing-max must be in [0,1)"
import sys
x=float(sys.argv[1]); assert 0 <= x < 1
PY

	mkdir -p "$(dirname "$out")" "$tmp_root"
	meta=$out.input.meta.tsv
	completion_record() {
		printf 'input\t%s\nmissing_max\t%s\nmac_min\t%s\nref_fasta\t%s\n' \
			"$(stat -c '%n:%s:%Y' "$in")" "$missing_max" "$mac_min" \
			"$([[ -n $ref_fasta ]] && stat -c '%n:%s:%Y' "$ref_fasta" || printf none)"
	}
	lock=$out.lock
	exec 9>"$lock"
	if command -v flock >/dev/null 2>&1; then flock -n 9 || die "another process is preparing $out"; fi
	work=$(mktemp -d "$tmp_root/argvcf.XXXXXX")
	cleanup() {
		rm -rf -- "$work"
		if [[ -n ${out_part:-} ]]; then rm -f -- "$out_part" "$out_part.tbi" "$out_part.csi"; fi
	}
	trap cleanup EXIT
	trap 'exit 130' INT
	trap 'exit 143' TERM

	raw_bcf=$work/pass.bcf
	tagged_bcf=$work/tagged.bcf
	filtered_bcf=$work/filtered.bcf
	aa_tsv=$work/aa.tsv
	aa_tsv_gz=$work/aa.tsv.gz
	aa_hdr=$work/aa.hdr
	info_only_bcf=$work/info-only.bcf
	# Keep the standard .vcf.gz suffix so htslib/bcftools can discover the
	# temporary file's .tbi index during validation.
	out_part=${out%.vcf.gz}.part.$$.vcf.gz
	rm -f "$out_part" "$out_part.tbi"

	echo "[ARG-VCF] PASS + biallelic SNP selection: $in"
	source_vcf=$in
	view_args=(view --threads "$threads" -f PASS -m2 -M2 -v snps -Ob -o "$raw_bcf")
	if [[ $chrom == X ]]; then
		# Keep filtering in bcftools; validate biological ploidy after variant QC,
		# avoiding a Python pass over billions of raw, mostly rare genotypes.
		x_contig=$(bcftools index -s "$in" | awk '$1=="X" || $1=="chrX" || $1=="23" {print $1}')
		[[ -n $x_contig && $x_contig != *$'\n'* ]] || die 'X input must have exactly one X contig'
		x_lo=2781480
		x_hi=155701382
		view_args+=(-t "$x_contig:$x_lo-$x_hi")
	fi
	if [[ -n $ref_fasta ]]; then
		# SNP-only data need no left alignment, but this excludes REF mismatches and
		# removes duplicate records at the same position before downstream filtering.
		bcftools "${view_args[@]}" "$source_vcf"
		bcftools index -f "$raw_bcf"
		bcftools norm --threads "$threads" -f "$ref_fasta" -c x -d all -Ob -o "$work/norm.bcf" "$raw_bcf"
		mv "$work/norm.bcf" "$raw_bcf"
		bcftools index -f "$raw_bcf"
	else
		bcftools "${view_args[@]}" "$source_vcf"
		bcftools index -f "$raw_bcf"
		bcftools norm --threads "$threads" -d all -Ob -o "$work/dedup.bcf" "$raw_bcf"
		mv "$work/dedup.bcf" "$raw_bcf"
		bcftools index -f "$raw_bcf"
	fi

	echo "[ARG-VCF] Recalculate allele counts and missingness from GT"
	# Some bcftools fill-tags versions do not provide MAC. For the biallelic sites
	# selected above, MAC >= N is equivalent to AC >= N and AN - AC >= N.
	bcftools +fill-tags "$raw_bcf" --threads "$threads" -Ob -o "$tagged_bcf" -- -t AC,AN,F_MISSING
	bcftools index -f "$tagged_bcf"
	raw_n=$(bcftools index -n "$raw_bcf")
	rm -f -- "$raw_bcf" "$raw_bcf.csi"
	bcftools view --threads "$threads" \
		-i "INFO/F_MISSING<=${missing_max} && INFO/AC>=${mac_min} && INFO/AN-INFO/AC>=${mac_min} && INFO/AA!='.'" \
		-Ob -o "$filtered_bcf" "$tagged_bcf"
	bcftools index -f "$filtered_bcf"
	rm -f -- "$tagged_bcf" "$tagged_bcf.csi"

	echo "[ARG-VCF] Normalize INFO/AA and retain only AA matching REF or ALT"
	bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AA\n' "$filtered_bcf" |
		awk 'BEGIN{FS=OFS="\t"}
{
	aa=toupper($5); sub(/\|.*/,"",aa); sub(/,.*/,"",aa)
	ref=toupper($3); alt=toupper($4)
	if (aa ~ /^[ACGT]$/ && (aa==ref || aa==alt)) print $1,$2,$3,$4,aa
}' >"$aa_tsv"
	[[ -s $aa_tsv ]] || die "no variants retained after INFO/AA normalization: $in"
	bgzip -c "$aa_tsv" >"$aa_tsv_gz"
	tabix -f -s 1 -b 2 -e 2 "$aa_tsv_gz"
	printf '##INFO=<ID=AA,Number=1,Type=String,Description="Normalized ancestral allele parsed from original INFO/AA">\n' >"$aa_hdr"

	# Apply one documented complement operation per annotation family. This avoids
	# relying on ambiguous parsing of multiple caret-prefixed families in one list.
	bcftools annotate --threads "$threads" -x INFO/AA "$filtered_bcf" -Ou |
		bcftools annotate --threads "$threads" -a "$aa_tsv_gz" -h "$aa_hdr" \
			-c CHROM,POS,REF,ALT,INFO/AA -Ou |
		bcftools view --threads "$threads" -i 'INFO/AA!="."' -Ou |
		bcftools annotate --threads "$threads" -x '^INFO/AA' -Ob -o "$info_only_bcf"
	filtered_n=$(bcftools index -n "$filtered_bcf")
	rm -f -- "$filtered_bcf" "$filtered_bcf.csi"
	format_remove=$(bcftools view -h "$info_only_bcf" | sed -n 's/^##FORMAT=<ID=\([^,>]*\).*/FORMAT\/\1/p' | grep -Fvx FORMAT/GT | paste -sd, - || true)
	if [[ -n $format_remove ]]; then
		bcftools annotate --threads "$threads" -x "$format_remove" -Oz -o "$out_part" "$info_only_bcf"
	else
		bcftools view --threads "$threads" -Oz -o "$out_part" "$info_only_bcf"
	fi
	tabix -f -p vcf "$out_part"

	[[ $(bcftools query -l "$out_part" | wc -l) -gt 0 ]] || die "output has no samples: $out_part"
	final_n=$(bcftools index -n "$out_part")
	[[ $final_n -gt 0 ]] || die "output has no variants: $out_part"
	unexpected_info=$(bcftools view -h "$out_part" | sed -n 's/^##INFO=<ID=\([^,>]*\).*/\1/p' | grep -Fvx AA || true)
	unexpected_format=$(bcftools view -h "$out_part" | sed -n 's/^##FORMAT=<ID=\([^,>]*\).*/\1/p' | grep -Fvx GT || true)
	[[ -z $unexpected_info ]] || die "output retained unexpected INFO annotations: $(tr '\n' ',' <<<"$unexpected_info")"
	[[ -z $unexpected_format ]] || die "output retained unexpected FORMAT annotations: $(tr '\n' ',' <<<"$unexpected_format")"
	bad_aa=$(bcftools query -f '%REF\t%ALT\t%INFO/AA\n' "$out_part" |
		awk 'BEGIN{n=0} $3!=$1 && $3!=$2{n++} END{print n+0}')
	[[ $bad_aa -eq 0 ]] || die "output contains $bad_aa sites with AA not matching REF/ALT"

	validation_args=(--chr "$chrom" --build "$build")
	[[ -z $x_psam ]] || validation_args+=(--x-psam "$x_psam")
	python3 "$HERE/arg.py" validate-vcf "$out_part" "${validation_args[@]}"
	mv -f "$out_part" "$out"
	rm -f "$out.csi"
	mv -f "$out_part.tbi" "$out.tbi"
	completion_record >"$meta"
	sample_n=$(bcftools query -l "$out" | wc -l)
	printf 'metric\tvalue\ninput_pass_biallelic_snp\t%s\npost_mac_missing\t%s\npost_valid_AA\t%s\nsamples\t%s\nmissing_max\t%s\nmac_min\t%s\n' \
		"$raw_n" "$filtered_n" "$final_n" "$sample_n" "$missing_max" "$mac_min" >"${out%.vcf.gz}.qc.tsv"
	echo "[ARG-VCF] DONE: $out variants=$final_n samples=$sample_n"

)

arg_logged() (
	# Persist the whole public invocation, including startup errors and worker output.
	set -euo pipefail
	export PYTHONUNBUFFERED=1
	action=$1
	shift
	[[ $action != prep_gen ]] || export REFGEN_GEN4ARG_ONLY=1
	dir_gen= arg_dir= grch=38 method=tsinfer target=1kg
	args=("$@")
	for ((i = 0; i < ${#args[@]}; i++)); do
		case "${args[i]}" in
			--dir-gen | --dir-target) dir_gen=${args[i + 1]:-} ;;
			--target) target=${args[i + 1]:-} ;;
			--dir-arg) arg_dir=${args[i + 1]:-} ;;
			--grch) grch=${args[i + 1]:-38} ;;
			--method) method=${args[i + 1]:-tsinfer} ;;
		esac
	done
	case "${grch,,}" in 38 | b38 | grch38 | hg38) grch=38 ;; *) echo "Only GRCh38 is supported" >&2; exit 2 ;; esac
	[[ $target =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "invalid --target: $target"
	dir_gen=${dir_gen:-$GU_REF_ROOT/$target/$grch}
	dir_gen=${dir_gen%/}
	case "${dir_gen##*/}" in pfile | hap | typ | vcf | imp | gen) gen_root=$(dirname -- "$dir_gen") ;; *) gen_root=$dir_gen ;; esac
	method=${method,,}
	case "$method" in tsinfer | singer) ;; *)
		echo 'ERROR: --method must be tsinfer or singer' >&2
		exit 2
		;;
	esac
	if [[ -z $arg_dir ]]; then arg_dir=$GU_ANALYSIS_BASE/arg/$(basename -- "$(dirname -- "$gen_root")")/$grch/$method; fi
	log_dir=$arg_dir/logs
	mkdir -p "$log_dir"
	log_dir=$(cd -- "$log_dir" && pwd -P)
	log=$(mktemp "$log_dir/arg.$action.$(date +%Y%m%dT%H%M%S).XXXXXX.log")
	finish() {
		local status=$?
		printf '\n[ARG RUN END] time=%s exit_status=%s\n' "$(date -Is)" "$status" >>"$log"
	}
	trap finish EXIT
	trap 'exit 129' HUP
	trap 'exit 130' INT
	trap 'exit 143' TERM
	{
		printf '[ARG RUN START] time=%s pid=%s cwd=%q\n' "$(date -Is)" "$$" "$PWD"
		printf '[ARG COMMAND] ./1.arg.sh %q' "$action"
		printf ' %q' "$@"
		printf '\n'
	} >>"$log"
	printf 'Full run log: %s\n' "$log"
	set +e
	bash "$HERE/arg.sh" cli "$@" 2>&1 | (
		trap '' HUP
		exec tee --output-error=warn-nopipe -a "$log"
	)
	statuses=("${PIPESTATUS[@]}")
	status=${statuses[0]}
	if ((status == 0 && statuses[1] != 0)); then status=${statuses[1]}; fi
	printf 'Run exit status: %s; log: %s\n' "$status" "$log"
	exit "$status"

)


# 🚩 Public entry-point resource guard
arg_run_guarded() {
	local action=$1
	shift

    # Expand before guarding so each engine receives its own resource policy.
    local -a multi_args=("$@") methods=()
    local method_index=-1 mi selected method_list
    for ((mi=0; mi<${#multi_args[@]}; mi++)); do
        if [[ ${multi_args[mi]} == --method ]]; then method_index=$((mi+1)); fi
    done
    if ((method_index >= 0)) && [[ ${multi_args[method_index]:-} == *,* ]]; then
        method_list=${multi_args[method_index],,}
        [[ $method_list != ,* && $method_list != *, && $method_list != *,,* ]] || {
            echo "ERROR: empty method in --method list" >&2; return 2;
        }
        IFS=, read -r -a methods <<<"$method_list"
        local seen=,
        for selected in "${methods[@]}"; do
            case "$selected" in tsinfer|singer) ;; *)
                echo "ERROR: unknown ARG method: $selected" >&2; return 2 ;;
            esac
            [[ $seen != *,$selected,* ]] || { echo "ERROR: duplicate ARG method: $selected" >&2; return 2; }
            seen+=$selected,
        done
        local -a one=()
        for selected in "${methods[@]}"; do
            one=("${multi_args[@]}")
            one[method_index]=$selected
            for ((mi=0; mi<${#one[@]}; mi++)); do
                case ${one[mi]} in
                    --dir-arg|--dir-gen4arg|--scratch)
                        [[ -n ${one[mi+1]:-} && ${one[mi+1]} != --* ]] || {
                            echo "ERROR: ${one[mi]} requires a directory" >&2; return 2;
                        }
                        one[mi+1]=${one[mi+1]%/}.$selected
                        ;;
                esac
            done
            echo "[ARG] method=$selected (sequential method list)"
            arg_run_guarded "$action" "${one[@]}" || return $?
        done
        return 0
    fi
	local ram=${ARG_MEMORY_LIMIT_GB:-32} swap=${ARG_MEMORY_SWAP_GB:-4}
	local value state status features_set=0 method=tsinfer previous= option
	local guard=${ARG_RESOURCE_GUARD:-${GU_RESOURCE_GUARD:-auto}}
	for option in "$@"; do
		if [[ $previous == --method ]]; then method=$option; fi
		if [[ $previous == --resource-guard ]]; then guard=${option,,}; fi
		previous=$option
	done
	case "$guard" in auto | systemd | scheduler | ulimit) ;; *) echo "ERROR: --resource-guard must be auto, systemd, scheduler or ulimit" >&2; return 2 ;; esac
	if [[ $guard == auto && -n ${LSB_JOBID:-} ]]; then guard=scheduler; fi
	local -a args=()
	while (($#)); do
		case "$1" in
			--resource-guard)
				[[ $# -ge 2 ]] || { echo "ERROR: --resource-guard requires a value" >&2; return 2; }
				shift 2
				;;
			--memory-limit-gb | --memory-swap-gb)
				[[ $# -ge 2 && $2 =~ ^[0-9]{1,6}$ ]] || {
					echo "ERROR: $1 requires an integer between 0 and 999999." >&2
					return 2
				}
				if [[ $1 == --memory-limit-gb ]]; then ram=$2; else swap=$2; fi
				shift 2
				;;
			--jobs)
				[[ $# -ge 2 && $2 =~ ^[0-9]{1,6}$ ]] || {
					echo "ERROR: $1 requires a positive integer." >&2
					return 2
				}
				value=$((10#$2))
				((value > 0)) || {
					echo "ERROR: $1 must be positive." >&2
					return 2
				}

				args+=("$1" "$value")
				shift 2
				;;
			--features)
				features_set=1
				args+=("$1")
				shift
				;;
			*)
				args+=("$1")
				shift
				;;
		esac
	done
	# Preparation does not require BRICS feature anchors; explicit options still win.
	if [[ $action == prep_gen && $features_set == 0 ]]; then args+=(--features FALSE); fi
	[[ $ram =~ ^[0-9]{1,6}$ && $swap =~ ^[0-9]{1,6}$ ]] || {
		echo "ERROR: ARG memory limits must be integers between 0 and 999999 GiB." >&2
		return 2
	}
	ram=$((10#$ram))
	swap=$((10#$swap))
	((ram > 0)) || {
		echo "ERROR: ARG internal working-set budget must be positive." >&2
		return 2
	}
	export ARG_MEMORY_LIMIT_GB=$ram
	export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
	if [[ $action == check ]]; then
		# Validation reads the saved ARG and does not need a systemd user session.
		bash "$ROOT/f/arg.sh" cli "${args[@]}" --action check
		return $?
	fi
	# No additional OS-level memory ceiling; internal working-set budgets remain.
	bash "$ROOT/f/arg.sh" logged "$action" "${args[@]}"
	return $?

}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
	command=${1:---help}
	shift || true
	case "$command" in
		cli | tsinfer | prep_vcf | logged) "arg_$command" "$@" ;;
		-h | --help) exec bash "$HERE/../1.arg.sh" --help ;;
		*)
			echo "ERROR: unknown internal ARG stage: $command" >&2
			exit 2
			;;
	esac

fi
