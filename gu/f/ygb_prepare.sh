#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Usage:
  bash gu/f/ygb_prepare.sh [options]

Modules:
    inspect-pgen / make-panel-pgen / pilot / pgen-vcf
    inspect-hap / make-panel / batches / hap-vcf / hap-arg-vcf / inspect-typed

Main options:
    <PGEN action> --help  Action-specific parameters
    Other actions: options parsed by gu.sh; recipes: 0.README.md

Example:
    ./gu.sh ygb inspect-hap --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap
    ./gu.sh ygb make-panel --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap
    ./gu.sh ygb batches --chr 22 --grch 37 --sample-panel $GU_ANALYSIS_BASE/ygb/ygb.sample_panel.tsv --ygb-batch-size 1000 --ygb-anchors-per-group 1000
    ./gu.sh ygb hap-arg-vcf --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap --ygb-ref-fasta /path/to/human_g1k_v37.fasta --ygb-keep $GU_ANALYSIS_BASE/ygb/batches/ALL.b0001.joint.txt --ygb-1kg-vcf-dir $GU_REF_ROOT/1kg/37/vcf --ygb-vcf-out $GU_ANALYSIS_BASE/ygb/work/ALL.b0001/vcf --ygb-arg-vcf-out $GU_ANALYSIS_BASE/ygb/work/ALL.b0001/vcf.aa

    ./gu.sh ygb inspect-pgen --help
QUICKSTART_HELP
    exit 0
fi

set -euo pipefail
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)/0.common.sh"
gu_load_config


# YGB BGEN/array inspection, VCF export and exact ancestral-allele annotation.
# PGEN preparation is implemented in the companion ygb_prepare.py.

# 🚩 prep_ygb
prep_ygb() (
	# Prepare and inspect UK Biobank raw BGEN/array inputs for GU.
	set -euo pipefail

	ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
	F=$ROOT/f
	ACTION=${1:-help}
	shift || true
	case "$ACTION" in
		inspect-pgen | make-panel-pgen | pilot | pgen-vcf)
			python3 "$F/ygb_prepare.py" "$ACTION" "$@"
			return
			;;
	esac

	HAP=${YGB_HAP_ROOT:-$GU_REF_ROOT/ygb/37/hap}
	TYPED=${YGB_TYPED_ROOT:-$GU_REF_ROOT/ygb/37/typ}
	OUT=${YGB_WORK:-${GU_ANALYSIS_ROOT:-$GU_ANALYSIS_BASE}/ygb}
	CHRS=${GU_CHRS:-22}
	THREADS=${YGB_THREADS:-8}
	REF_FASTA=${YGB_REF_FASTA:-}
	mkdir -p "$OUT"

	need() { command -v "$1" >/dev/null 2>&1 || {
		echo "ERROR: missing command: $1" >&2
		exit 1
	}; }
	die() {
		echo "ERROR: $*" >&2
		exit 1
	}
	bgen_for() { find "$HAP" -maxdepth 1 -type f -name "ygb22438_c${1}_b0_v2.bgen" -print -quit; }
	sample_for() { find "$HAP" -maxdepth 1 -type f -name "ygb22438_c${1}_b0_v2_s*.sample" -print -quit; }

	sample_hash() {
		# Hash IDs in BGEN order. Oxford .sample files have two header/type lines.
		awk 'NR>2 && NF{print $2}' "$1" | sha256sum | awk '{print $1}'
	}

	variant_count() {
		local b=$1
		if command -v sqlite3 >/dev/null 2>&1 && [[ -s $b.bgi ]]; then
			local n
			n=$(sqlite3 "$b.bgi" 'SELECT count(*) FROM Variant;' 2>/dev/null || true)
			[[ $n =~ ^[0-9]+$ ]] && {
				echo "$n"
				return
			}
		fi
		# Fallback is slower but robust.
		bgenix -g "$b" -list 2>/dev/null | awk 'BEGIN{n=0} /^[#]/ {next} NF{n++} END{print n}'
	}

	phase_check_vcf() {
		local vcf=$1
		python3 - "$vcf" <<'PY'
import sys
import pysam
path=sys.argv[1]
v=pysam.VariantFile(path)
samples=list(v.header.samples)[:20]
checked=het=bad=0
examples=[]
for rec in v:
    checked += 1
    for sid in samples:
        call=rec.samples[sid]
        gt=call.get("GT")
        if gt is None or len(gt)!=2 or any(x is None for x in gt):
            continue
        if gt[0] != gt[1]:
            het += 1
            if not call.phased:
                bad += 1
                if len(examples)<5:
                    examples.append(f"{rec.chrom}:{rec.pos}:{sid}:{gt}")
    if checked >= 2000:
        break
if bad:
    for x in examples:
        print("UNPHASED", x, file=sys.stderr)
    raise SystemExit(f"ERROR: {bad} sampled heterozygous GTs were unphased in {path}")
if het == 0:
    print(f"WARNING: phase QC saw no heterozygotes in {checked} records x {len(samples)} samples", file=sys.stderr)
print(f"phase_check records={checked} samples={len(samples)} heterozygotes={het} unphased={bad}")
PY
	}

	usage() {
		cat <<'HELP'
Modules:
    inspect-pgen / make-panel-pgen / pilot / pgen-vcf
    inspect-hap / make-panel / batches / hap-vcf / hap-arg-vcf / inspect-typed

Main options:
    <PGEN action> --help  Action-specific parameters
    Other actions: options parsed by gu.sh; recipes: 0.README.md

Example:
    ./gu.sh ygb inspect-hap --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap
    ./gu.sh ygb make-panel --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap
    ./gu.sh ygb batches --chr 22 --grch 37 --sample-panel $GU_ANALYSIS_BASE/ygb/ygb.sample_panel.tsv --ygb-batch-size 1000 --ygb-anchors-per-group 1000
    ./gu.sh ygb hap-arg-vcf --chr 22 --grch 37 --ygb-hap-root $GU_REF_ROOT/ygb/37/hap --ygb-ref-fasta /path/to/human_g1k_v37.fasta --ygb-keep $GU_ANALYSIS_BASE/ygb/batches/ALL.b0001.joint.txt --ygb-1kg-vcf-dir $GU_REF_ROOT/1kg/37/vcf --ygb-vcf-out $GU_ANALYSIS_BASE/ygb/work/ALL.b0001/vcf --ygb-arg-vcf-out $GU_ANALYSIS_BASE/ygb/work/ALL.b0001/vcf.aa

    ./gu.sh ygb inspect-pgen --help
HELP
	}

	case "$ACTION" in
		inspect-hap)
			need bgenix
			need sha256sum
			inspect_file="$OUT/hap.inspect.tsv"
			printf 'chr\tn_samples\tn_variants\tsample_order_sha256\tbgen\tsample\n' >"$inspect_file"
			first_hash=""
			first_chr=""
			for c in $CHRS; do
				b=$(bgen_for "$c")
				s=$(sample_for "$c")
				[[ -s $b ]] || die "missing chr$c BGEN under $HAP"
				[[ -s $s ]] || die "missing chr$c Oxford .sample under $HAP"
				if [[ ! -s $b.bgi ]]; then
					echo "Indexing chr$c BGEN: $b" >&2
					bgenix -g "$b" -index >/dev/null
				fi
				ns=$(($(wc -l <"$s") - 2))
				((ns > 0)) || die "bad sample count in $s"
				h=$(sample_hash "$s")
				nv=$(variant_count "$b")
				[[ $nv =~ ^[0-9]+$ && $nv -gt 0 ]] || die "could not count variants in $b"
				if [[ -z $first_hash ]]; then
					first_hash=$h
					first_chr=$c
				elif [[ $h != "$first_hash" ]]; then
					die "sample IDs/order differ between chr$first_chr and chr$c; do not use one panel across chromosomes until resolved"
				fi
				printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$ns" "$nv" "$h" "$b" "$s" | tee -a "$inspect_file"
			done
			echo "PASS: selected chromosomes have identical sample ID order. Inspection: $inspect_file"
			;;

		make-panel)
			c=${YGB_PANEL_CHR:-22}
			s=$(sample_for "$c")
			[[ -s $s ]] || die "missing sample file for chr$c under $HAP"
			o=${GU_SAMPLE_PANEL:-$OUT/ygb.sample_panel.tsv}
			mkdir -p "$(dirname "$o")"
			python3 - "$s" "$o" <<'PY'
import sys
from pathlib import Path
src=Path(sys.argv[1]); out=Path(sys.argv[2])
lines=[x.rstrip('\n') for x in src.open() if x.strip()]
if len(lines)<3: raise SystemExit(f"Bad Oxford sample file: {src}")
header=lines[0].split(); rows=[x.split() for x in lines[2:]]
idx={x.lower():i for i,x in enumerate(header)}
id_col=idx.get('id_2', idx.get('id', idx.get('id_1', 1)))
sex_col=idx.get('sex')
seen=set()
with out.open('w') as h:
    h.write('sample\tpop\tsuper_pop\tsex\n')
    for r in rows:
        if id_col >= len(r): continue
        sid=r[id_col]
        if sid in {'0','NA',''}: continue
        if sid in seen: raise SystemExit(f"Duplicate sample ID in {src}: {sid}")
        seen.add(sid)
        sex='unknown'
        if sex_col is not None and sex_col < len(r):
            sex={'1':'male','2':'female'}.get(r[sex_col], 'unknown')
        h.write(f'{sid}\tYGB\tALL\t{sex}\n')
print(f'Wrote {len(seen)} samples to {out}')
PY
			;;

		batches)
			: "${GU_SAMPLE_PANEL:?use --sample-panel FILE; run ./gu.sh ygb make-panel first or supply an ancestry-labelled panel}"
			[[ -s $GU_SAMPLE_PANEL ]] || die "missing GU_SAMPLE_PANEL=$GU_SAMPLE_PANEL"
			args=(--panel "$GU_SAMPLE_PANEL" --outdir "$OUT/batches" --batch-size "${GU_BATCH_SIZE:-1000}" --sample-col "${GU_SAMPLE_COL:-sample}" --group-col "${GU_GROUP_COL:-super_pop}" --anchors-per-group "${GU_ANCHORS_PER_GROUP:-0}")
			[[ -n ${GU_ANCHOR_LIST:-} ]] && args+=(--anchor-list "$GU_ANCHOR_LIST")
			python3 "$F/0.common.py" batches "${args[@]}"
			;;

		hap-vcf)
			need plink2
			need tabix
			need bcftools
			need python3
			: "${YGB_KEEP:?use --ygb-keep FILE; exporting all ~487k samples to VCF is intentionally blocked}"
			[[ -s $YGB_KEEP ]] || die "missing YGB_KEEP=$YGB_KEEP"
			if [[ -z $REF_FASTA || ! -s $REF_FASTA ]]; then
				die "use --ygb-ref-fasta with a build-matched GRCh37 FASTA"
			fi
			[[ -s $REF_FASTA.fai ]] || die "missing $REF_FASTA.fai (samtools faidx)"
			ODIR=${YGB_VCF_OUT:-$OUT/hap_vcf}
			mkdir -p "$ODIR"
			exec 8>"$ODIR/.prepare.lock"
			flock -n 8 || die "another hap-vcf run uses $ODIR"
			keep_tmp=$(mktemp "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-ygb-keep.XXXXXX")
			stage=$(mktemp -d "$ODIR/.export.XXXXXX")
			trap 'rm -f "$keep_tmp"; rm -rf -- "$stage"' EXIT
			trap 'exit 130' INT
			trap 'exit 143' TERM
			trap 'exit 129' HUP
			{
				echo '#IID'
				awk 'NF && $1!~/^#/{print $1}' "$YGB_KEEP"
			} >"$keep_tmp"
			expected=$(awk 'NR>1{n++}END{print n+0}' "$keep_tmp")
			((expected > 0)) || die "YGB_KEEP contains no sample IDs"
			for c in $CHRS; do
				b=$(bgen_for "$c")
				s=$(sample_for "$c")
				[[ -s $b && -s $s ]] || die "missing chr$c BGEN/sample"
				final="$ODIR/chr$c"
				cache=(--receipt "$final.complete.json" --input "$b" --input "$s" --input "$YGB_KEEP" --input "$REF_FASTA" --input "$0" --input "$(command -v plink2)" --value "chr=$c;GRCh=${GU_BUILD:-37};ref-from-fa;phased-biallelic-SNP" --output "$final.vcf.gz" --output "$final.vcf.gz.tbi" --output "$final.qc.tsv")
				if python3 "$F/0.common.py" genetic-cache check "${cache[@]}"; then
					echo "SKIP verified hap-vcf chr$c"
					continue
				fi
				rm -f "$final.complete.json"
				p="$stage/chr$c"
				cmd=(plink2 --threads "$THREADS" --memory "${GU_PREP_MEMORY_MB:-2048}" --bgen "$b" ref-unknown --sample "$s" --oxford-single-chr "$c" --keep "$keep_tmp" --snps-only just-acgt --max-alleles 2)
				if awk -v c="chr$c" '$1==c{ok=1} END{exit !ok}' "$REF_FASTA.fai"; then
					output_chr=chrMT
				elif awk -v c="$c" '$1==c{ok=1} END{exit !ok}' "$REF_FASTA.fai"; then
					output_chr=MT
				else
					die "Missing chromosome $c in $REF_FASTA"
				fi
				cmd+=(--fa "$REF_FASTA" --ref-from-fa force --output-chr "$output_chr")
				cmd+=(--export vcf bgz id-paste=iid --out "$p")
				printf 'Running:' >&2
				printf ' %q' "${cmd[@]}" >&2
				echo >&2
				"${cmd[@]}"
				bcftools norm -N -f "$REF_FASTA" -c e -Ou -o /dev/null "$p.vcf.gz" || die "REF check failed on chr$c"
				tabix -f -p vcf "$p.vcf.gz"
				observed=$(bcftools query -l "$p.vcf.gz" | wc -l)
				[[ $observed -eq $expected ]] || die "chr$c VCF sample count $observed != requested $expected; inspect PLINK keep/sample IDs"
				phase_check_vcf "$p.vcf.gz"
				nv=$(bcftools index -n "$p.vcf.gz")
				printf 'metric\tvalue\nchromosome\t%s\nsamples\t%s\nvariants\t%s\nreference_fasta\t%s\n' "$c" "$observed" "$nv" "${REF_FASTA:-NONE}" >"$p.qc.tsv"
				for suffix in vcf.gz vcf.gz.tbi qc.tsv; do mv -f -- "$p.$suffix" "$final.$suffix"; done
				python3 "$F/0.common.py" genetic-cache record "${cache[@]}"
				echo "chr$c phased VCF: $final.vcf.gz samples=$observed variants=$nv"
			done
			;;

		hap-arg-vcf)
			: "${YGB_KEEP:?use --ygb-keep with the joint target+anchor sample list}"
			: "${YGB_1KG_VCF_DIR:?use --ygb-1kg-vcf-dir with a build-matched 1KG VCF directory containing INFO/AA}"
			AAOUT=${YGB_ARG_VCF_OUT:-$OUT/hap_vcf.aa}
			mkdir -p "$AAOUT"
			exec 9>"$AAOUT/.prepare.lock"
			flock -n 9 || die "another hap-arg-vcf run uses $AAOUT"
			RAW=$(mktemp -d "$AAOUT/.raw.XXXXXX")
			trap 'rm -rf -- "$RAW"' EXIT
			trap 'exit 130' INT
			trap 'exit 143' TERM
			trap 'exit 129' HUP
			for c in $CHRS; do
				ref="$YGB_1KG_VCF_DIR/chr$c.vcf.gz"
				[[ -s $ref ]] || die "missing 1KG AA source: $ref"
				b=$(bgen_for "$c")
				s=$(sample_for "$c")
				final="$AAOUT/chr$c"
				cache=(--receipt "$final.complete.json" --input "$b" --input "$s" --input "$YGB_KEEP" --input "$REF_FASTA" --input "$ref" --input "$0" --input "$F/ygb_prepare.sh" --input "$(command -v plink2)" --value "chr=$c;GRCh=${GU_BUILD:-37};exact-AA" --output "$final.vcf.gz" --output "$final.vcf.gz.tbi" --output "$final.aa_qc.tsv")
				if python3 "$F/0.common.py" genetic-cache check "${cache[@]}"; then
					echo "SKIP verified hap-arg-vcf chr$c"
					continue
				fi
				rm -f "$final.complete.json"
				GU_CHRS="$c" YGB_VCF_OUT="$RAW" bash "$F/ygb_prepare.sh" ygb hap-vcf
				bash "$F/ygb_prepare.sh" ancestral --in "$RAW/chr$c.vcf.gz" --ref "$ref" --out "$final.vcf.gz" --threads "$THREADS"
				python3 "$F/0.common.py" genetic-cache record "${cache[@]}"
				rm -f -- "$RAW/chr$c.vcf.gz" "$RAW/chr$c.vcf.gz.tbi"
			done
			echo "AA-tagged phased VCFs are ready under: $AAOUT"
			echo "Next: bash $GU_CODE_ROOT/gu/1.arg.sh build --method tsinfer --dir-gen ${GU_TARGET_ROOT:-$GU_REF_ROOT/ygb/37} --dir-vcf $AAOUT --chr $CHRS --grch ${GU_BUILD:-37}"
			;;

		inspect-typed)
			printf 'chr\tn_variants\tn_samples\n'
			for bim in "$TYPED"/chr*.bim; do
				[[ -e $bim ]] || continue
				c=$(basename "$bim" .bim | sed 's/^chr//')
				fam="$TYPED/chr$c.fam"
				printf '%s\t%s\t%s\n' "$c" "$(wc -l <"$bim")" "$([[ -s $fam ]] && wc -l <"$fam" || echo NA)"
			done
			;;

		help | -h | --help) usage ;;
		*)
			echo "ERROR: unknown YGB action: $ACTION" >&2
			usage >&2
			exit 2
			;;
	esac
)


# 🚩 prep_ancestral
prep_ancestral() (
	# Transfer exact-match ancestral alleles from 1KG.
	set -euo pipefail

	usage() {
		cat <<'USAGE'
Modules:
    ancestral  Transfer allele-matched INFO/AA

Main options:
    --in FILE --ref FILE --out FILE  Target, reference and output
    --threads N  Worker threads
    -h, --help  Show options and examples below

Example:
    # Optional thread override for exact ancestral-allele transfer:
    bash f/ygb_prepare.sh ancestral --in target.vcf.gz --ref 1kg.chrN.vcf.gz --out out.vcf.gz --threads 8

    bash f/ygb_prepare.sh ancestral --in target.vcf.gz --ref 1kg.chrN.vcf.gz --out out.vcf.gz
USAGE
	}

	IN="" REF="" OUT="" THREADS=4
	while (($#)); do
		case "$1" in
			--in)
				IN=$2
				shift 2
				;;
			--ref)
				REF=$2
				shift 2
				;;
			--out)
				OUT=$2
				shift 2
				;;
			--threads)
				THREADS=$2
				shift 2
				;;
			-h | --help)
				usage
				exit 0
				;;
			*)
				echo "ERROR: unknown option $1" >&2
				exit 2
				;;
		esac
	done
	[[ -s ${IN:-} && -s ${REF:-} && -n ${OUT:-} ]] || {
		usage >&2
		exit 1
	}
	for x in bcftools bgzip tabix awk; do command -v "$x" >/dev/null || {
		echo "ERROR: missing $x" >&2
		exit 1
	}; done
	bcftools view -h "$REF" | grep '^##INFO=<ID=AA,' >/dev/null || {
		echo "ERROR: reference VCF lacks INFO/AA: $REF" >&2
		exit 1
	}
	mkdir -p "$(dirname "$OUT")"
	TMP=$(mktemp -d "${TMPDIR:-$DIR_RUNTIME_TMP}/gu-aa.XXXXXX")
	PART=${OUT%.vcf.gz}.part.$$.vcf.gz
	cleanup() {
		rm -rf -- "$TMP"
		rm -f -- "$PART" "$PART.tbi" "$PART.csi"
	}
	trap cleanup EXIT
	trap 'exit 130' INT
	trap 'exit 143' TERM
	trap 'exit 129' HUP

	AA=$TMP/aa.tsv
	# Normalize contig aliases to the target, but require exact forward REF + ALT.
	tabix -l "$IN" > "$TMP/contigs"
	[[ -s $TMP/contigs ]] || { echo "ERROR: indexed target VCF has no contigs" >&2; exit 1; }
	bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AA\n' "$REF" |
		awk -v names="$TMP/contigs" '
function key(c){sub(/^chr/,"",c);return (c=="M" ? "MT" : c)}
BEGIN{
  FS=OFS="\t"
  while ((getline label < names)>0) {
    k=key(label)
    if (k in target && target[k]!=label) {print "Ambiguous target contigs for " k > "/dev/stderr";exit 2}
    target[k]=label
  }
  close(names)
}
{
  k=key($1);if(!(k in target))next
  aa=toupper($5); sub(/\|.*/,"",aa); sub(/,.*/,"",aa)
  ref=toupper($3); alt=toupper($4)
  if(aa~/^[ACGT]$/ && (aa==ref || aa==alt)) print target[k],$2,ref,alt,aa
}' >"$AA"
	[[ -s $AA ]] || {
		echo "ERROR: no usable INFO/AA records in $REF" >&2
		exit 1
	}
	bgzip -c "$AA" >"$AA.gz"
	tabix -f -s 1 -b 2 -e 2 "$AA.gz"
	printf '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele transferred from build-matched 1000 Genomes INFO/AA by exact CHROM,POS,REF,ALT match">\n' >"$TMP/aa.hdr"

	input_n=$(bcftools index -n "$IN" 2>/dev/null || echo 0)
	PART=${OUT%.vcf.gz}.part.$$.vcf.gz
	rm -f "$PART" "$PART.tbi"

	# Remove any existing AA before annotating, so provenance is unambiguous.
	bcftools annotate --threads "$THREADS" -x INFO/AA "$IN" -Ou 2>/dev/null |
		bcftools annotate --threads "$THREADS" -a "$AA.gz" -h "$TMP/aa.hdr" -c CHROM,POS,REF,ALT,INFO/AA -Ou |
		bcftools view --threads "$THREADS" -i 'INFO/AA!="." && (INFO/AA=REF || INFO/AA=ALT)' -Oz -o "$PART"
	tabix -f -p vcf "$PART"
	N=$(bcftools index -n "$PART")
	if [[ $N -le 0 ]]; then
		echo "ERROR: no variants retained after exact AA transfer." >&2
		echo "Check genome build, chromosome naming (e.g. 22 vs chr22), REF orientation, and the 1KG source VCF." >&2
		exit 1
	fi

	mv -f "$PART" "$OUT"
	mv -f "$PART.tbi" "$OUT.tbi"
	rate=$(awk -v n="$N" -v d="$input_n" 'BEGIN{if(d>0)printf "%.6f",n/d;else print "NA"}')
	printf 'metric\tvalue\ninput_target_variants\t%s\nretained_exact_AA_variants\t%s\nretention_fraction\t%s\nsource_1kg_vcf\t%s\n' \
		"$input_n" "$N" "$rate" "$REF" >"${OUT%.vcf.gz}.aa_qc.tsv"

	echo "AA transfer complete: $OUT retained=$N/$input_n fraction=$rate"
	awk -v r="$rate" 'BEGIN{if(r!="NA" && r+0<0.25) exit 1; exit 0}' ||
		echo "WARNING: <25% of target variants received exact 1KG AA annotation; verify build/REF/chromosome conventions." >&2
)

command=${1:-help}
shift || true
case "$command" in
	ygb) prep_ygb "$@" ;;
	ancestral) prep_ancestral "$@" ;;
	-h | --help | help) cat <<'HELP'
Modules:
    ygb        YGB genotype preparation
    ancestral  Transfer allele-matched INFO/AA

Main options:
    ygb --help / ancestral --help  Subcommand options
    -h, --help  Show options and examples below

Example:
    ./gu.sh ygb inspect-pgen --help
HELP
		;;
	*)
		echo "Unknown preparation command: $command" >&2
		exit 2
		;;
esac
