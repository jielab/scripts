#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Read, validate and index formatted GWAS summary statistics.

Usage (from scripts/):
  source gwas/f/format.f.sh

Functions:
  gwas_index_log, gwas_index_header, gwas_index_col, gwas_index_valid,
  gwas_index_make_sidecar, gwas_index_file, gwas_thin_plot_only, gwas_thin_plot_ready,
  gwas_thin_signature, gwas_thin_complete, gwas_clean_log, gwas_clean_gzip_ok,
  gwas_clean_need_file, gwas_clean_zcat, gwas_clean_compress, gwas_clean_detect_fs,
  gwas_clean_header_line, gwas_clean_col, gwas_clean_load_phef, gwas_clean_header_names,
  std_small, gwas_clean_copy_small_to_final, gwas_clean_liftover_small_to_final,
  gwas_clean_make_cis, run_lead, awk_lead, ref_chr, chr_label, want_chr, ref_clump_pfiles,
  cojo_bfile, run_tool, cat_tables, concat_chr_outputs, gwas_clean_run_core, cleanup,
  merge_trait_batch, gwas_post_log, gwas_post_need_file, gwas_post_zcat,
  gwas_post_has_data_rows, gwas_post_cleanup_tmp, std_format,
  gwas_post_validate_format_columns, gwas_post_fill_missing_fields, gwas_post_prune_magma_dir,
  gwas_post_magma_annotation, gwas_post_magma, gwas_post_pgs_current, gwas_post_prune_pgs_dir,
  gwas_post_prune_empty_pgs_dir, gwas_post_pgs, gwas_post_clump_complete,
  gwas_post_cojo_complete, gwas_post_lead_awk_has_no_rows, gwas_post_lead_done,
  gwas_post_mark_phase_done, gwas_post_prep_lead_inputs, gwas_post_prepare_gcta_bfile,
  gwas_post_match_lead_inputs

Environment:
  GWAS_POST_TMP, GWAS_INDEX_TMP_DIR, DIR_RUNTIME_TMP, GWAS_INDEX_SORT_MEMORY,
  GWAS_CLEAN_COMP_THREADS, GWAS_CLEAN_DECOMP_THREADS, COL_MAP, REFGEN_CLUMP, P_SMALL,
  CIS_BED
QUICKSTART_HELP
    exit 0
fi
# Resolve shared roots from this checkout, independent of the current directory.
_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
source "$_paths_directory/0f/0os.sh"
unset _paths_directory


# Direct CLI help must return before setup, downloads or analysis.
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
	case "${1:-}" in
		-h | --help)
			cat <<'HELP'
Modules:
    Library  Shared functions/configuration; source from the owning entry script

Main options:
    No standalone analysis options. Read the variables/functions below.
    -h, --help  Show this library help

Example:
    source ./format.f.sh
HELP
			exit 0
			;;
	esac
fi


# 馃毄 GWAS coordinate indexing
gwas_index_log() {
	if declare -F gwas_clean_log >/dev/null 2>&1; then
		gwas_clean_log "$*"
	else
		printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2
	fi
}

gwas_index_header() {
	local file="$1"
	if declare -F gwas_clean_zcat >/dev/null 2>&1; then
		(
			set +o pipefail
			gwas_clean_zcat "$file" | head -n 1 | tr -d '\r' || true
		)
	else
		(
			set +o pipefail
			gzip -cd -- "$file" | head -n 1 | tr -d '\r' || true
		)
	fi
}

gwas_index_col() {
	local header="$1" wanted="$2"
	awk -F '\t' -v wanted="$wanted" 'NR==1{for(i=1;i<=NF;i++){x=toupper($i);sub(/^#/,"",x);gsub(/[^A-Z0-9]/,"",x);if(x==wanted){print i;exit}}}' <<<"$header"
}

gwas_index_valid() {
	local file="$1" index=""
	[[ -s "${file}.tbi" ]] && index="${file}.tbi"
	[[ -z "$index" && -s "${file}.csi" ]] && index="${file}.csi"
	[[ -n "$index" && ! "$file" -nt "$index" ]] || return 1
	# Tabix accepts chromosome blocks in arbitrary order (e.g. 1,10,2).
	# Require biological chromosome order as well as a readable index.
	tabix -l "$file" 2>/dev/null | awk '
    function rank(x){x=toupper(x);sub(/^CHR/,"",x);if(x=="X")return 23;if(x=="Y")return 24;if(x=="M"||x=="MT")return 25;if(x~/^[0-9]+$/&&x+0>=1&&x+0<=25)return x+0;return 26}
    {r=rank($0);if(NR>1&&(r<prev||(r==26&&prev==26&&$0<name)))bad=1;prev=r;name=$0}
    END{exit (NR==0||bad)?1:0}'
}

gwas_index_make_sidecar() {
	local file="$1" chr_col="$2" pos_col="$3"
	rm -f -- "${file}.tbi" "${file}.csi"
	if tabix -f -s "$chr_col" -b "$pos_col" -e "$pos_col" -S 1 "$file" >/dev/null 2>&1; then
		return 0
	fi
	rm -f -- "${file}.tbi" "${file}.csi"
	tabix -f -C -s "$chr_col" -b "$pos_col" -e "$pos_col" -S 1 "$file" >/dev/null 2>&1
}

gwas_index_file() {
	local target="$1" header chr_col pos_col tmp index_ext sort_tmp
	[[ -s "$target" ]] || {
		echo "ERROR: cannot index missing/empty GWAS: $target" >&2
		return 1
	}
	command -v bgzip >/dev/null 2>&1 || {
		echo "ERROR: bgzip is required to index GWAS files" >&2
		return 127
	}
	command -v tabix >/dev/null 2>&1 || {
		echo "ERROR: tabix is required to index GWAS files" >&2
		return 127
	}

	header=$(gwas_index_header "$target")
	[[ -n "$header" ]] || {
		echo "ERROR: unreadable GWAS header: $target" >&2
		return 1
	}
	chr_col=$(gwas_index_col "$header" CHR)
	[[ -n "$chr_col" ]] || chr_col=$(gwas_index_col "$header" CHROM)
	pos_col=$(gwas_index_col "$header" POS)
	[[ -n "$pos_col" ]] || pos_col=$(gwas_index_col "$header" BP)
	[[ -n "$chr_col" && -n "$pos_col" ]] || {
		echo "ERROR: GWAS needs CHR and POS columns for tabix: $target" >&2
		return 1
	}

	# Normal gwas_post output is already sorted BGZF, so this only writes the
	# small sidecar. Plain gzip or an unsorted legacy file takes the fallback.
	if gwas_index_make_sidecar "$target" "$chr_col" "$pos_col" && gwas_index_valid "$target"; then
		gwas_index_log "tabix index: $target"
		return 0
	fi
	rm -f -- "${target}.tbi" "${target}.csi"

	tmp="${target%.gz}.index.tmp.${BASHPID:-$$}.gz"
	sort_tmp="${GWAS_POST_TMP:-${GWAS_INDEX_TMP_DIR:-${TMPDIR:-$DIR_RUNTIME_TMP}}}"
	mkdir -p "$sort_tmp"
	rm -f -- "$tmp" "${tmp}.tbi" "${tmp}.csi"
	gwas_index_log "normalize coordinate order/BGZF before tabix: $target"
	if declare -F gwas_clean_zcat >/dev/null 2>&1; then
		gwas_clean_zcat "$target"
	else
		gzip -cd -- "$target"
	fi | {
		IFS= read -r first_header
		printf '%s\n' "$first_header"
		# Decorate with an explicit chromosome rank; keep the original columns.
		awk -v FS='\t' -v OFS='\t' -v cc="$chr_col" -v pc="$pos_col" '
      function rank(x){x=toupper(x);sub(/^CHR/,"",x);if(x=="X")return 23;if(x=="Y")return 24;if(x=="M"||x=="MT")return 25;if(x~/^[0-9]+$/&&x+0>=1&&x+0<=25)return x+0;return 26}
      {print rank($cc),$cc,$pc,$0}' |
			LC_ALL=C sort -s -T "$sort_tmp" -S "${GWAS_INDEX_SORT_MEMORY:-512M}" -t $'\t' -k1,1n -k2,2 -k3,3n |
			cut -f4-
	} | bgzip -@ "${GWAS_CLEAN_COMP_THREADS:-1}" -c >"$tmp"

	bgzip -t "$tmp"
	gwas_index_make_sidecar "$tmp" "$chr_col" "$pos_col"
	gwas_index_valid "$tmp" || {
		echo "ERROR: tabix validation failed: $target" >&2
		rm -f -- "$tmp" "${tmp}.tbi" "${tmp}.csi"
		return 1
	}
	chmod --reference="$target" "$tmp" 2>/dev/null || true
	if [[ -s "${tmp}.tbi" ]]; then index_ext=tbi; else index_ext=csi; fi
	mv -f -- "$tmp" "$target"
	rm -f -- "${target}.tbi" "${target}.csi"
	mv -f -- "${tmp}.${index_ext}" "${target}.${index_ext}"
	gwas_index_valid "$target"
	gwas_index_log "BGZF+$index_ext ready: $target"
}

# LE8 loads only the indexing functions; format workers load the full module.
if [[ ${1:-} == --index ]]; then return 0; fi


# 馃毄 Shared completion checks
# Shared thin completion checks for the coordinator and workers.
# Fingerprints use paths, sizes and nanosecond mtimes; no full GWAS scan.

# Plot-only runs consume an existing artifact, independently of the producer's
# path-sensitive cache marker. Never regenerate data as a plotting side effect.
gwas_thin_plot_only() {
	[[ ",$1," == *,mplot,* && "$1" != all && ! ",$1," =~ ,(format|thin|liftover), ]]
}

gwas_thin_plot_ready() {
	local input="$1" output="$2"
	[[ -s "$input" && -s "$output" && -s "$output.tbi" && ! "$input" -nt "$output" && ! "$output" -nt "$output.tbi" ]] || return 1
	tabix -l "$output" >/dev/null 2>&1
}

gwas_thin_signature() {
	local input="$1" output="$2" grch="$3" cap="$4" hm3="$5" pos="$6" script="$7" phe="$8" f
	local facts
	facts=$(
		printf 'thin_state_v1\t%s\t%s\n' "$grch" "$cap"
		for f in "$input" "$output" "$output.tbi" "$hm3" "$script" "${script%/*}/format.thin.awk" "$phe"; do
			[[ -s "$f" ]] || exit 1
			stat -Lc '%n|%s|%y' -- "$f" || exit 1
		done
		if [[ -n "$pos" ]]; then
			[[ -s "$pos" ]] || exit 1
			stat -Lc '%n|%s|%y' -- "$pos" || exit 1
		fi
	) || return 1
	printf '%s\n' "$facts" | sha256sum | cut -d ' ' -f 1
}

gwas_thin_complete() {
	local input="$1" output="$2" grch="$3" cap="$4" hm3="$5" pos="$6" script="$7" phe="$8"
	local signature saved f
	[[ -s "$input" && -s "$output" && -s "$output.tbi" && "$output" -nt "$input" && ! "$output" -nt "$output.tbi" ]] || return 1
	[[ -s "$output.done" ]] || return 1
	signature=$(gwas_thin_signature "$input" "$output" "$grch" "$cap" "$hm3" "$pos" "$script" "$phe") || return 1
	saved=$(cat -- "$output.done") || return 1
	[[ "$saved" == "$signature" ]] || return 1
	tabix -l "$output" >/dev/null 2>&1
}


# 馃毄 GWAS formatting and tabix helpers


# 馃毄 GWAS logging and file helpers
gwas_clean_log() { echo "[$(date '+%F %T')] [$GWAS] $*"; }
gwas_clean_gzip_ok() { [[ -s "$1" ]] && gzip -t "$1" >/dev/null 2>&1; }
gwas_clean_need_file() { [[ -s "$1" ]] || {
	echo "ERROR: missing or empty file: $1" >&2
	exit 1
}; }

gwas_clean_zcat() {
	local f="$1"
	case "$f" in
		*.gz | *.bgz)
			if command -v pigz >/dev/null 2>&1; then
				pigz -dc -p "${GWAS_CLEAN_DECOMP_THREADS:-1}" "$f"
			else
				gzip -dc "$f"
			fi
			;;
		*.zst)
			if command -v zstdcat >/dev/null 2>&1; then
				zstdcat -- "$f"
			elif command -v zstd >/dev/null 2>&1; then
				zstd -q -dc -- "$f"
			else
				echo "ERROR: zstd or zstdcat is required to read: $f" >&2
				return 127
			fi
			;;
		*)
			cat "$f"
			;;
	esac
}

gwas_clean_compress() {
	if command -v bgzip >/dev/null 2>&1; then
		bgzip -@ "${GWAS_CLEAN_COMP_THREADS:-1}" -c
	elif command -v pigz >/dev/null 2>&1; then
		pigz -c -p "${GWAS_CLEAN_COMP_THREADS:-1}"
	else
		gzip -c
	fi
}

gwas_clean_detect_fs() {
	local f="$1" line
	line=$(
		set +o pipefail
		gwas_clean_zcat "$f" | head -n 1 | tr -d '\r' || true
	)
	case "$line" in
		*$'\t'*) printf '\t' ;;
		*) printf '[ \t]+' ;;
	esac
}

gwas_clean_header_line() {
	local f="$1"
	(
		set +o pipefail
		gwas_clean_zcat "$f" | head -n 1 | tr -d '\r' || true
	)
}

gwas_clean_col() {
	[[ "${1:-}" =~ ^[0-9]+$ ]] && printf '%s\n' "$1" || printf '0\n'
}

gwas_clean_load_phef() {
	gwas_clean_need_file "$PHEF"
	if ! command -v dos2unix >/dev/null 2>&1; then
		dos2unix() { sed 's/\r$//'; }
	fi
	source "$PHEF"
}

gwas_clean_header_names() {
	local src="$1" out="$2" pipefail_on=FALSE errexit_on=FALSE rc=0
	gwas_clean_load_phef
	if set -o | awk '$1=="errexit" && $2=="on"{found=1} END{exit !found}'; then
		errexit_on=TRUE
	fi
	if set -o | awk '$1=="pipefail" && $2=="on"{found=1} END{exit !found}'; then
		pipefail_on=TRUE
	fi
	set +e
	set +o pipefail
	if header_names "$src" "${COL_MAP:-}" >"$out"; then
		rc=0
	else
		rc=$?
	fi
	[[ "$pipefail_on" == "TRUE" ]] && set -o pipefail
	[[ "$errexit_on" == "TRUE" ]] && set -e
	return "$rc"
}


# 馃毄 Small GWAS formatting
std_small() {
	local src="$1" out="$2" header_out="$3" tmp bad_snp cand_raw cand_uniq input_fs t0 n_raw n_uniq
	gwas_clean_need_file "$src"
	gwas_clean_need_file "$HM3"
	t0=$(date +%s)
	gwas_clean_log "Small GWAS: $src -> $out"

	gwas_clean_header_names "$src" "$header_out"
	SNP_col=$(gwas_clean_col "${SNP_col:-}")
	CHR_col=$(gwas_clean_col "${CHR_col:-}")
	POS_col=$(gwas_clean_col "${POS_col:-}")
	EA_col=$(gwas_clean_col "${EA_col:-}")
	NEA_col=$(gwas_clean_col "${NEA_col:-}")
	EAF_col=$(gwas_clean_col "${EAF_col:-}")
	N_col=$(gwas_clean_col "${N_col:-}")
	BETA_col=$(gwas_clean_col "${BETA_col:-}")
	SE_col=$(gwas_clean_col "${SE_col:-}")
	P_col=$(gwas_clean_col "${P_col:-}")
	LOG10P_col=$(gwas_clean_col "${LOG10P_col:-}")

	[[ "$CHR_col" -gt 0 && "$POS_col" -gt 0 ]] || {
		echo "ERROR: CHR/POS not detected: $src" >&2
		exit 1
	}
	[[ "$P_col" -gt 0 || "$LOG10P_col" -gt 0 ]] || {
		echo "ERROR: no P or LOG10P detected: $src" >&2
		exit 1
	}

	tmp="${out}.tmp.$$"
	bad_snp="${out}.bad.snp.$$"
	cand_raw="${out}.candidate.raw.$$"
	cand_uniq="${out}.candidate.uniq.$$"
	: >"$bad_snp"
	if [[ -n "${REFGEN_CLUMP:-}" ]]; then
		while read -r _ _ _ bad; do
			[[ -s "$bad" ]] && cat "$bad" >>"$bad_snp"
		done < <(ref_clump_pfiles "$REFGEN_CLUMP")
	fi

	input_fs=$(gwas_clean_detect_fs "$src")
	gwas_clean_header_line "$src" >"$cand_raw"

	gwas_clean_log "prefilter HM3/P/cis candidates with one-pass awk: $src"
	gwas_clean_zcat "$src" | awk -v FS="$input_fs" \
		-v hm3_file="$HM3" -v pthr="$P_SMALL" \
		-v cis_bed="${CIS_BED:-}" -v cis_name="$GWAS" -v flank="${CIS_FLANK:-0}" \
		-v snp_col="$SNP_col" -v chr_col="$CHR_col" -v pos_col="$POS_col" \
		-v p_col="$P_col" -v logp_col="$LOG10P_col" '
    function get(c, x){x=(c>0 ? $c : "");gsub(/^[[:space:]]+|[[:space:]]+$/,"",x);return x}
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function normchr(x){gsub(/^chr/,"",x); if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2") x="23"; if(x=="Y") x="24"; if(x=="MT"||x=="M") x="25"; return x}
    function keep_p(  p,lp){
      if(pthr=="" || pthr+0<=0) return 0
      if(p_col>0 && isnum(get(p_col))) return get(p_col)+0 <= pthr+0
      if(logp_col>0 && isnum(get(logp_col))) return get(logp_col)+0 >= logpthr
      return 0
    }
    function in_cis(chr,pos,  i){for(i=1;i<=n_cis;i++){if(chr==rchr[i] && pos>=rstart[i] && pos<=rend[i]) return 1} return 0}
    BEGIN{
      logpthr=(pthr+0>0 ? -log(pthr+0)/log(10) : 0)
      while((getline line < hm3_file)>0){
        gsub(/\r/,"",line)
        split(line,a,/[ \t]+/)
        if(a[1]!="" && a[1]!="SNP") hm3[a[1]]=1
      }
      close(hm3_file)
      if(cis_bed!=""){
        while((getline line < cis_bed)>0){
          gsub(/\r/,"",line); if(line=="" || line ~ /^#/) continue
          split(line,a,/[ \t]+/)
          if(a[4]==cis_name){n_cis++; rchr[n_cis]=normchr(a[1]); rstart[n_cis]=a[2]-flank; if(rstart[n_cis]<0) rstart[n_cis]=0; rend[n_cis]=a[3]+flank}
        }
        close(cis_bed)
      }
    }
    NR==1{next}
    {
      snp=get(snp_col)
      if((snp!="" && (snp in hm3)) || keep_p()){
        print
        next
      }
      if(n_cis>0){
        chr=normchr(get(chr_col)); pos=get(pos_col)+0
        if(chr!="" && pos>0 && in_cis(chr,pos)) print
      }
    }' >>"$cand_raw"

	awk 'NR==1{print; next} !seen[$0]++' "$cand_raw" >"$cand_uniq"
	n_raw=$(awk 'END{print (NR>0 ? NR-1 : 0)}' "$cand_raw")
	n_uniq=$(awk 'END{print (NR>0 ? NR-1 : 0)}' "$cand_uniq")
	gwas_clean_log "prefilter candidates: raw=$n_raw unique=$n_uniq"

	awk -v FS="$input_fs" -v OFS='\t' \
		-v hm3_file="$HM3" -v pthr="$P_SMALL" \
		-v bad_snp_file="$bad_snp" \
		-v cis_bed="${CIS_BED:-}" -v cis_name="$GWAS" -v flank="${CIS_FLANK:-0}" \
		-v snp_col="$SNP_col" -v chr_col="$CHR_col" -v pos_col="$POS_col" \
		-v ea_col="$EA_col" -v nea_col="$NEA_col" -v eaf_col="$EAF_col" -v n_col="$N_col" \
		-v beta_col="$BETA_col" -v se_col="$SE_col" -v p_col="$P_col" -v logp_col="$LOG10P_col" '
    function get(c, x){x=(c>0 ? $c : "");gsub(/^[[:space:]]+|[[:space:]]+$/,"",x);return x}
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function raw_p(x,lp, exponent,mantissa){
      # Split very small derived probabilities to avoid floating-point underflow.
      if(derived && lp+0>300){
        exponent=int(lp)
        if(exponent<lp+0)exponent++
        mantissa=sprintf("%.16g",10^(exponent-lp))
        if(mantissa+0>=10){mantissa="1";exponent--}
        return mantissa "e-" exponent
      }
      return derived ? sprintf("%.17g",x) : x
    }
    function normchr(x){gsub(/^chr/,"",x); if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2") x="23"; if(x=="Y") x="24"; if(x=="MT"||x=="M") x="25"; return x}
    function snpid(chr,pos,  s,ea,nea){s=get(snp_col); if(s==""||s=="NA"||s=="."){ea=get(ea_col); nea=get(nea_col); s=chr":"pos; if(ea!="") s=s":"ea; if(nea!="") s=s":"nea} return s}
    function pvalue(){if(p_col>0 && isnum(get(p_col))) return get(p_col)+0; if(logp_col>0 && isnum(get(logp_col))) return 10^(-(get(logp_col)+0)); return ""}
    function in_cis(chr,pos,  i){for(i=1;i<=n_cis;i++){if(chr==rchr[i] && pos>=rstart[i] && pos<=rend[i]) return 1} return 0}
    BEGIN{
      while((getline line < hm3_file)>0){gsub(/\r/,"",line); split(line,a,/[ \t]+/); if(a[1]!="" && a[1]!="SNP") hm3[a[1]]=1}
      close(hm3_file)
      while((getline line < bad_snp_file)>0){gsub(/\r/,"",line); split(line,a,/[ \t]+/); if(a[1]!="") bad_snp[a[1]]=1}
      close(bad_snp_file)
      if(cis_bed!=""){
        while((getline line < cis_bed)>0){
          gsub(/\r/,"",line); if(line=="" || line ~ /^#/) continue
          split(line,a,/[ \t]+/)
          if(a[4]==cis_name){n_cis++; rchr[n_cis]=normchr(a[1]); rstart[n_cis]=a[2]-flank; if(rstart[n_cis]<0) rstart[n_cis]=0; rend[n_cis]=a[3]+flank}
        }
        close(cis_bed)
      }
    }
    NR==1{print "SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P" (logp_col>0 ? OFS "LOG10P" : ""); next}
    {
      chr=normchr(get(chr_col)); pos=get(pos_col)+0
      if(chr=="" || pos<=0) next
      snp=snpid(chr,pos)
      if(snp in bad_snp) next
      p=pvalue(); lp=get(logp_col); derived=(!isnum(get(p_col)) && isnum(lp))
      if((snp in hm3) || (p!="" && p<=pthr) || (n_cis>0 && in_cis(chr,pos))){
        print snp,chr,pos,get(ea_col),get(nea_col),get(eaf_col),get(n_col),get(beta_col),get(se_col),raw_p((derived ? p : get(p_col)),lp) (logp_col>0 ? OFS lp : "")
      }
    }' "$cand_uniq" |
		{
			IFS= read -r format_header
			printf '%s\n' "$format_header"
			sort -s -t $'\t' -k2,2V -k3,3n
		} | gwas_clean_compress >"$tmp"

	gzip -t "$tmp"
	rm -f "$bad_snp" "$cand_raw" "$cand_uniq"
	mv -f "$tmp" "$out"
	gwas_clean_zcat "$out" | awk -v g="$GWAS" 'NR==1{next} END{print g"\t"NR-1}' >"${QC_PREFIX}.small.nrow.tsv"
	gwas_clean_log "Small GWAS done in $(($(date +%s) - t0)) sec"
}

gwas_clean_copy_small_to_final() {
	if [[ "$REPLACE" != "TRUE" ]] && gwas_clean_gzip_ok "$FINAL"; then
		gwas_clean_log "Final clean GWAS exists: $FINAL"
		return 0
	fi
	gwas_clean_need_file "$SMALL"
	gwas_clean_log "No liftOver: $SMALL -> $FINAL"
	tmp="${FINAL}.tmp.$$"
	cp -f "$SMALL" "$tmp"
	gzip -t "$tmp"
	mv -f "$tmp" "$FINAL"
}


# 馃毄 Genome-build conversion
gwas_clean_liftover_small_to_final() {
	local work n_small n_lift n_unmap
	if [[ "$REPLACE" != "TRUE" ]] && gwas_clean_gzip_ok "$FINAL"; then
		gwas_clean_log "Lifted final clean GWAS exists: $FINAL"
		return 0
	fi
	gwas_clean_need_file "$SMALL"
	gwas_clean_need_file "$CHAIN"
	command -v "$LIFTOVER_BIN" >/dev/null 2>&1 || {
		echo "ERROR: liftOver not found: $LIFTOVER_BIN" >&2
		exit 1
	}
	gwas_clean_log "liftOver Small GWAS: $SMALL -> $FINAL"

	work="$(dirname "$FINAL")/.${GWAS}.liftover.$$"
	rm -rf "$work"
	mkdir -p "$work"
	trap 'rm -rf "$work"' EXIT

	gwas_clean_zcat "$SMALL" | awk -v FS='\t' -v OFS='\t' -v bed="$work/to_lift.bed" '
    NR==1{for(i=1;i<=NF;i++) c[$i]=i; print "row_id","SNP","CHR_OLD","POS_OLD","EA","NEA","EAF","N","BETA","SE","P" (("LOG10P" in c) ? OFS "LOG10P" : ""); next}
    NR>1 && ("CHR" in c) && ("POS" in c){
      row=NR-1; chr=$(c["CHR"]); pos=$(c["POS"])+0
      if(chr=="" || pos<=0) next
      print "chr"chr,pos-1,pos,row > bed
      print row,$(c["SNP"]),chr,pos,$(c["EA"]),$(c["NEA"]),$(c["EAF"]),$(c["N"]),$(c["BETA"]),$(c["SE"]),$(c["P"]) (("LOG10P" in c) ? OFS $(c["LOG10P"]) : "")
    }' >"$work/std.old.tsv"

	"$LIFTOVER_BIN" "$work/to_lift.bed" "$CHAIN" "$work/lifted.bed" "$work/unmapped.bed" >"${QC_PREFIX}.liftover.log" 2>&1

	awk -v OFS='\t' '{chr=$1; sub(/^chr/,"",chr); if(chr=="X") chr="23"; if(chr=="Y") chr="24"; if(chr=="MT"||chr=="M") chr="25"; print $4,chr,$3}' "$work/lifted.bed" | sort -k1,1n >"$work/lifted.pos.tsv"
	tail -n +2 "$work/std.old.tsv" | sort -k1,1n >"$work/std.old.sorted.tsv"

	awk 'BEGIN{FS=OFS="\t"}NR==1{print "SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P" (NF==12 ? OFS "LOG10P" : "");exit}' "$work/std.old.tsv"  >"$work/final.tsv"
	join -t $'\t' -1 1 -2 1 "$work/lifted.pos.tsv" "$work/std.old.sorted.tsv" |
		awk 'BEGIN{FS=OFS="\t"}{print $4,$2,$3,$7,$8,$9,$10,$11,$12,$13 (NF==14 ? OFS $14 : "")}' >>"$work/final.tsv"

	{
		IFS= read -r final_header
		printf '%s\n' "$final_header"
		sort -s -t $'\t' -k2,2V -k3,3n
	} <"$work/final.tsv" | gwas_clean_compress >"${FINAL}.tmp.$$"
	gzip -t "${FINAL}.tmp.$$"
	mv -f "${FINAL}.tmp.$$" "$FINAL"

	{
		echo -e "GWAS\tN_SMALL\tN_LIFTED\tN_UNMAPPED"
		n_small=$(awk 'END{print (NR>0 ? NR-1 : 0)}' "$work/std.old.tsv")
		n_lift=$(awk 'END{print NR+0}' "$work/lifted.bed")
		n_unmap=$(grep -vc '^#' "$work/unmapped.bed" 2>/dev/null || echo 0)
		echo -e "$GWAS\t$n_small\t$n_lift\t$n_unmap"
	} >"${QC_PREFIX}.liftover.n.tsv"
}

gwas_clean_make_cis() {
	if [[ -z "${CIS_BED:-}" ]]; then
		echo "ERROR: --cis-bed is required for cis output" >&2
		exit 2
	fi
	if [[ "$REPLACE" != "TRUE" ]] && gwas_clean_gzip_ok "$CIS_OUT"; then
		gwas_clean_log "cis file exists: $CIS_OUT"
		return 0
	fi
	gwas_clean_need_file "$FINAL"
	gwas_clean_need_file "$CIS_BED"
	gwas_clean_log "cis subset: $FINAL -> $CIS_OUT"

	tmp="${CIS_OUT}.tmp.$$"
	gwas_clean_zcat "$FINAL" | awk -v FS='\t' -v OFS='\t' \
		-v cis_bed="$CIS_BED" -v cis_name="$GWAS" -v flank="$CIS_FLANK" '
    function normchr(x){gsub(/^chr/,"",x); if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2") x="23"; if(x=="Y") x="24"; if(x=="MT"||x=="M") x="25"; return x}
    BEGIN{
      while((getline line < cis_bed)>0){
        gsub(/\r/,"",line); if(line=="" || line ~ /^#/) continue
        split(line,a,/[ \t]+/)
        if(a[4]==cis_name){n++; rchr[n]=normchr(a[1]); rstart[n]=a[2]-flank; if(rstart[n]<0) rstart[n]=0; rend[n]=a[3]+flank}
      }
      close(cis_bed)
    }
    NR==1{for(i=1;i<=NF;i++) c[$i]=i; print; next}
    n>0 && NR>1{
      chr=normchr($(c["CHR"])); pos=$(c["POS"])+0; if(chr=="" || pos<=0) next
      ok=0; for(i=1;i<=n;i++){if(chr==rchr[i] && pos>=rstart[i] && pos<=rend[i]){ok=1; break}}
      if(ok) print
    }' | gwas_clean_compress >"$tmp"

	gzip -t "$tmp"
	mv -f "$tmp" "$CIS_OUT"
	gwas_clean_zcat "$CIS_OUT" | awk -v g="$GWAS" 'NR==1{next} END{print g"\t"NR-1}' >"${QC_PREFIX}.cis.nrow.tsv"
}

lead_population() {
	local name="${1^^}" override="${2:-AUTO}"
	if [[ $override != AUTO ]]; then echo "$override"; return; fi
	case "$name" in
		*.HIS) echo AMR ;;
		*.AFA) echo AFR ;;
		*.AFR|*.AMR|*.EAS|*.EUR|*.SAS|*.ALL) echo "${name##*.}" ;;
		*.*) echo "ERROR: unknown ancestry suffix for $1; specify --refgen-pop" >&2; return 2 ;;
		*) echo EUR ;;
	esac
}

run_lead() {
	[[ "$DO_STEP" == "all" || "$DO_STEP" == "lead" ]]
}

awk_lead() {
	cat <<'AWK'
function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
NR==1{
  for(i=1;i<=NF;i++) c[$i]=i
  header=$0
  print header
  next
}
NR>1 && ("SNP" in c) && ("CHR" in c) && ("POS" in c) && ("P" in c) {
  p=$(c["P"])
  if(!isnum(p) || p+0 > pthr) next
  chr=$(c["CHR"])
  pos=$(c["POS"])+0
  if(chr=="" || pos<=0) next
  bin=int((pos-1)/win)
  key=chr SUBSEP bin
  if(!(key in best_p) || p+0 < best_p[key]){
    best_p[key]=p+0
    best_line[key]=$0
    seen[key]=1
  }
}
END{
  for(key in seen) print best_line[key]
}
AWK
}

ref_chr() {
	local x="$1" chr
	x=$(basename "$x")
	if [[ "$x" =~ [Cc][Hh][Rr]([0-9]+|X|XY|Y|MT|M)([^0-9A-Za-z]|$) ]]; then
		chr="${BASH_REMATCH[1]}"
		case "$chr" in
			X) echo 23 ;;
			Y) echo 24 ;;
			MT | M) echo 25 ;;
			*) echo "$chr" ;;
		esac
		return 0
	fi
	return 1
}

chr_label() {
	local chr="$1"
	case "$chr" in
		23) echo chrX ;;
		24) echo chrY ;;
		25) echo chrMT ;;
		*) echo "chr$chr" ;;
	esac
}

want_chr() {
	local chr="${1,,}" spec=",${2:-autosome},"
	spec=${spec,,}
	[[ "$spec" == *",$chr,"* ]] && return 0
	[[ $chr == x && $spec == *,23,* ]] && return 0
	[[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])$ && "$spec" == *",autosome,"* ]] && return 0
	[[ "$chr" == 23 && "$spec" == *",x,"* ]] && return 0
	[[ "$chr" == 24 && "$spec" == *",y,"* ]] && return 0
	[[ "$chr" == 25 && "$spec" == *",mt,"* ]] && return 0
	return 1
}

ref_clump_pfiles() {
	local ref="$1" f prefix label chr found=FALSE
	if [[ -f "${ref}.pgen" && -f "${ref}.psam" ]] &&
		[[ -f "${ref}.pvar" || -f "${ref}.pvar.zst" ]]; then
		label=$(basename "$ref")
		chr=$(ref_chr "$label") || {
			echo "ERROR: cannot infer chromosome from refGen_clump prefix: $ref" >&2
			return 1
		}
		echo "$ref $label $chr ${ref}.bad.snp"
		return 0
	fi
	if [[ -d "$ref" ]]; then
		while read -r f; do
			prefix=${f%.pgen}
			[[ -f "${prefix}.psam" && (-f "${prefix}.pvar" || -f "${prefix}.pvar.zst") ]] || continue
			label=$(basename "$prefix")
			# Directory discovery uses one full reference per chromosome. Sex-only
			# chrX.male/chrX.female subsets would repeat and overwrite chrX outputs;
			# chrXY is a separate PAR reference, not a second chrX reference.
			[[ "$label" =~ ^[Cc][Hh][Rr]([0-9]+|X|XY|Y|MT|M)$ ]] || continue
			chr=$(ref_chr "$label") || {
				echo "ERROR: cannot infer chromosome from refGen_clump prefix: $prefix" >&2
				return 1
			}
			echo "$prefix $label $chr ${prefix}.bad.snp"
			found=TRUE
		done < <(find -L "$ref" -maxdepth 1 -type f -name 'chr*.pgen' | sort -V)
		[[ "$found" == "TRUE" ]] && return 0
	fi
	while read -r f; do
		prefix=${f%.pgen}
		[[ -f "${prefix}.psam" && (-f "${prefix}.pvar" || -f "${prefix}.pvar.zst") ]] || continue
		label=$(basename "$prefix")
		[[ "$label" =~ ^[Cc][Hh][Rr]([0-9]+|X|XY|Y|MT|M)$ ]] || continue
		chr=$(ref_chr "$label") || {
			echo "ERROR: cannot infer chromosome from refGen_clump prefix: $prefix" >&2
			return 1
		}
		echo "$prefix $label $chr ${prefix}.bad.snp"
		found=TRUE
	done < <(compgen -G "${ref}chr*.pgen" | sort -V)
	[[ "$found" == "TRUE" ]] && return 0
	echo "ERROR: no pfile reference found from --refGen_clump: $ref" >&2
	return 1
}

cojo_bfile() {
	local ref="$1" chr="$2" tag
	tag=$(chr_label "$chr")
	if [[ -d "$ref" ]]; then
		echo "${ref%/}/$tag"
	else
		echo "${ref}${tag}"
	fi
}

run_tool() {
	local prefix="$1" tmp log rc
	shift
	tmp="${prefix}.tmp.out.$$"
	log="${prefix}.log"
	rm -f "${prefix}.err"
	gwas_clean_log "CMD: $*"
	if "$@" >"$tmp" 2>&1; then
		if [[ -s "$log" ]]; then
			rm -f "$tmp"
		else
			mv -f "$tmp" "$log"
		fi
		return 0
	else
		rc=$?
	fi
	if [[ -s "$log" ]]; then
		rm -f "$tmp"
	else
		mv -f "$tmp" "$log"
	fi
	{
		echo "ERROR: command failed with exit=$rc"
		echo "ERROR: log=$log"
		grep -Ei 'error|failed|invalid' "$log" || true
	} >"${prefix}.err"
	return "$rc"
}

cat_tables() {
	local out="$1" first=TRUE file
	shift
	[[ "$#" -gt 0 ]] || return 1
	: >"$out"
	for file in "$@"; do
		[[ -s "$file" ]] || continue
		if [[ "$first" == "TRUE" ]]; then
			cat "$file" >>"$out"
			first=FALSE
		else
			tail -n +2 "$file" >>"$out"
		fi
	done
	[[ "$first" == "FALSE" ]]
}

concat_chr_outputs() {
	local chr_dir="$1" out_prefix="$2" labels="$3" suffix label file out files=()
	shift 3
	[[ -s "$labels" ]] || return 0

	for suffix in "$@"; do
		files=()
		while read -r label; do
			[[ -n "$label" ]] || continue
			if [[ -d "$chr_dir" ]]; then
				file="${chr_dir}/${label}.${suffix}"
			else
				file="${chr_dir}.${label}.${suffix}"
			fi
			[[ -s "$file" ]] && files+=("$file")
		done <"$labels"

		[[ "${#files[@]}" -gt 0 ]] || continue
		out="${out_prefix}.${suffix}${LEAD_RESULT_SUFFIX:-}"
		cat_tables "$out" "${files[@]}" || true
	done
}

gwas_clean_run_core() {
	local run_small=FALSE run_liftover=FALSE run_cis=FALSE
	mkdir -p "$(dirname "$SMALL")" "$(dirname "$FINAL")" "$(dirname "$QC_PREFIX")"

	case "$DO_STEP" in
		small) run_small=TRUE ;;
		liftover) run_liftover=TRUE ;;
		cis) run_cis=TRUE ;;
		lead) ;;
		all)
			run_small=TRUE
			[[ "$DO_LIFTOVER" == "TRUE" ]] && run_liftover=TRUE
			[[ -n "${CIS_BED:-}" ]] && run_cis=TRUE
			;;
	esac

	if [[ "$run_small" == "TRUE" ]]; then
		gwas_clean_need_file "$RAW"
		if [[ "$REPLACE" != "TRUE" ]] &&
			{ ! declare -F gwas_post_rsid_current >/dev/null || gwas_post_rsid_current "$SMALL"; } &&
			{ gwas_index_valid "$SMALL" || gwas_clean_gzip_ok "$SMALL"; }; then
			gwas_clean_log "Small GWAS exists: $SMALL"
		else
			std_small "$RAW" "$SMALL" "${QC_PREFIX}.header.small.txt"
		fi

		if [[ "$DO_STEP" == "small" || "$DO_STEP" == "all" ]]; then
			if [[ "$DO_LIFTOVER" == "TRUE" ]]; then
				gwas_clean_log "Final clean GWAS will be generated by liftOver."
			fi
		fi

		if [[ "$DELETE_RAW" == "TRUE" && -n "$RAW" && -f "$RAW" ]]; then
			gzip -t "$SMALL"
			gwas_clean_log "delete raw: $RAW"
			rm -f "$RAW"
		fi
	fi

	if [[ "$run_liftover" == "TRUE" ]]; then
		gwas_clean_liftover_small_to_final
	fi

	if [[ ! -s "$FINAL" && -s "$SMALL" && "$DO_LIFTOVER" != "TRUE" ]]; then
		gwas_clean_copy_small_to_final
	fi

	if [[ "$run_cis" == "TRUE" && "${DEFER_CIS:-FALSE}" != "TRUE" ]]; then
		gwas_clean_make_cis
	fi

	gwas_clean_log "DONE"
}

# The generated worker loads definitions before its run-specific functions.
if [[ ${1:-} == --base ]]; then return 0; fi

if [[ ${1:-} == --worker ]]; then


	# 馃毄 Worker scoring completion
	# A successful COJO run may have no score variants. Never infer this from a
	# missing score file alone: validate the trait, settings and explicit status.
	if declare -F gwas_post_pgs >/dev/null 2>&1 &&
		! declare -F gwas_post_pgs_with_scores >/dev/null 2>&1; then
		eval "$(declare -f gwas_post_pgs | sed '1s/gwas_post_pgs/gwas_post_pgs_with_scores/')"
	fi

	gwas_post_pgs() {
		[[ ",$PGS_STEPS," == *,pgs,* || "$PGS_STEPS" == all ]] || return 0
		local reason=""
		if [[ ! -s "$PGS_SCORE_FILE" ]] &&
			gwas_lead_marker_matches "$COJO_DONE" "$GWAS" cojo "$P_LEAD" "$LEAD_WINDOW" "$CHRS"; then
			reason=$(awk -F '\t' 'NR==2{print $6}' "$COJO_DONE")
			case "$reason" in
				no_significant_variants)
					if [[ ! -s "$AWK_SNP" ]] || ! awk 'NR>1{found=1}END{exit found?1:0}' "$AWK_SNP"; then
						reason=""
					fi
					;;
				no_reference_matched_variants | no_snps_selected | no_usable_variants_after_eaf_qc) ;;
				*) reason="" ;;
			esac
		fi
		if [[ -z "$reason" ]]; then
			gwas_post_pgs_with_scores
			return
		fi
		mkdir -p "$PGS_DIR"
		rm -f -- "$PGS_DONE"
		# Match the established no-matched-variants schema; no invented zero scores.
		printf '#IID\t%s.ALLELE_CT\t%s.SCORE_SUM\n' "$GWAS" "$GWAS" | gzip -c >"${PGS_OUTPUT}.tmp.$$"
		mv -f -- "${PGS_OUTPUT}.tmp.$$" "$PGS_OUTPUT"
		{
			printf 'key\tvalue\ngwas\t%s\nsource\t%s\nmatched_variants\tnone\nreason\t%s\n' "$GWAS" "$PGS_SCORE_FILE" "$reason"
			printf 'pfile_dir\t%s\nchromosomes\tnone\noutput\t%s\nchromosome_intermediates\tnone\n' "$PGS_PFILE_DIR" "$PGS_OUTPUT"
		} >"${PGS_META}.tmp.$$"
		mv -f -- "${PGS_META}.tmp.$$" "$PGS_META"
		printf 'GWAS\tSTATUS\tTIME\n%s\tcomplete_no_score_variants\t%s\n' "$GWAS" "$(date '+%F %T')" >"${PGS_DONE}.tmp.$$"
		mv -f -- "${PGS_DONE}.tmp.$$" "$PGS_DONE"
		gwas_post_log "PGS skipped: $reason (header-only output; no individual scores)"
	}


	# 馃毄 Worker formatting and post-processing
	# Performance overrides for format.sh at multi-thousand-GWAS scale.
	# This file is sourced by each generated per-GWAS command after format.f.sh.

	# Preserve the original fill function so integrated format-time N filling can
	# skip only its redundant rewrite when it has already run.
	if declare -F gwas_post_fill_missing_fields >/dev/null 2>&1 &&
		! declare -F gwas_post_fill_missing_fields_legacy >/dev/null 2>&1; then
		eval "$(declare -f gwas_post_fill_missing_fields | sed '1s/gwas_post_fill_missing_fields/gwas_post_fill_missing_fields_legacy/')"
	fi
	if declare -F gwas_clean_liftover_small_to_final >/dev/null 2>&1 &&
		! declare -F gwas_clean_liftover_small_to_final_legacy >/dev/null 2>&1; then
		eval "$(declare -f gwas_clean_liftover_small_to_final | sed '1s/gwas_clean_liftover_small_to_final/gwas_clean_liftover_small_to_final_legacy/')"
	fi

	: "${GWAS_POST_SORT_MEMORY:=512M}"
	: "${GWAS_CLEAN_COMP_THREADS:=1}"
	GWAS_POST_N_FILLED_DURING_FORMAT=FALSE
	GWAS_POST_VIEWS_READY=FALSE
	GWAS_POST_MAGMA_ROWS=""
	GWAS_POST_MPLOT_INPUT=""
	GWAS_POST_LEAD_VIEW=""

	# Check the indexed input, not just chromosomes that happened to have an LD
	# panel. Missing panels must never produce a whole-GWAS completion marker.
	gwas_post_check_chromosome_coverage() {
		local phase="$1" refs="$2" audit="${QC_PREFIX}.${1}.chromosomes.log"
		local contigs="$GWAS_POST_TMP/${phase}.contigs" label chr row cref ext missing=0 reason
		tabix -l "$FINAL" >"$contigs" || return 1
		if [[ $phase == lead ]] && want_chr XY "$CHRS" && grep -Eqi '^(chr)?(X|23)$' "$contigs" && ! grep -Eqi '^(chr)?XY$' "$contigs"; then
			printf 'chrXY\n' >>"$contigs"
		fi
		printf 'CHR\tSTATUS\tREASON\n' >"$audit"
		while IFS= read -r label; do
			chr=${label#chr}
			chr=${chr^^}
			case "$chr" in X) chr=23 ;; Y) chr=24 ;; M | MT) chr=25 ;; esac
			if [[ "$phase" == lead ]] && ! want_chr "$chr" "$CHRS"; then
				printf '%s\tEXCLUDED\texplicit --chr %s\n' "$label" "$CHRS" >>"$audit"
				continue
			fi
			reason=''
			if [[ "$phase" == lead ]]; then
				row=$(awk -F '\t' -v chr="$chr" '$3==chr{print;exit}' "$refs")
				if [[ -z "$row" ]]; then
					reason="missing clump reference for input chromosome $label"
				else
					cref=$(cut -f6 <<<"$row")
					if [[ ${COJO_FROM_PFILE:-FALSE} == TRUE ]]; then
						[[ -s "$cref.pgen" && -s "$cref.psam" && ( -s "$cref.pvar" || -s "$cref.pvar.zst" ) ]] || reason="missing COJO pfile $cref"
					else
						for ext in bed bim fam; do
							[[ -s "${cref}.${ext}" ]] || reason="missing COJO reference ${cref}.${ext}"
						done
					fi
				fi
			else
				awk -v chr="$chr" '$1==chr{ok=1}END{exit !ok}' "$refs" ||
					reason="missing MAGMA LD reference for input chromosome $label"
				# The current MAGMA annotation path supports chromosomes 1-23. Do not
				# silently drop Y/MT even when a custom LD reference contains them.
				if [[ "$chr" == 24 || "$chr" == 25 ]]; then
					reason="chromosome $label is not supported by the current MAGMA annotation pipeline"
				fi
			fi
			if [[ -n "$reason" ]]; then
				printf '%s\tUNAVAILABLE\t%s\n' "$label" "$reason" >>"$audit"
				gwas_post_log "ERROR: $phase: $reason; see $audit"
				missing=1
			else
				printf '%s\tREFERENCE_AVAILABLE\tinput chromosome included\n' "$label" >>"$audit"
			fi
		done <"$contigs"
		((missing == 0))
	}

	gwas_clean_compress() {
		if command -v bgzip >/dev/null 2>&1; then
			bgzip -@ "$GWAS_CLEAN_COMP_THREADS" -c
		elif command -v pigz >/dev/null 2>&1; then
			pigz -c -p "$GWAS_CLEAN_COMP_THREADS"
		else
			gzip -c
		fi
	}

	gwas_clean_gzip_ok() {
		local file="$1"
		[[ -s "$file" ]] || return 1
		if { [[ -s "${file}.tbi" ]] || [[ -s "${file}.csi" ]]; } &&
			command -v tabix >/dev/null 2>&1; then
			tabix -l "$file" >/dev/null 2>&1
		else
			gzip -t "$file" >/dev/null 2>&1
		fi
	}

	gwas_post_sort_bgzf() {
		local output="$1" chr_col="$2" pos_col="$3" tmp
		tmp="${output}.tmp.$$"
		{
			IFS= read -r header
			printf '%s\n' "$header"
			sort --parallel="${GWAS_SORT_THREADS:-1}" -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -t $'\t' \
				-k"${chr_col}","${chr_col}"n -k"${pos_col}","${pos_col}"n -k1,1
		} | gwas_clean_compress >"$tmp"
		[[ -s "$tmp" ]] || {
			echo "ERROR: empty BGZF output: $output" >&2
			return 1
		}
		mv -f -- "$tmp" "$output"
	}

	# Full-format mode: one raw scan does schema conversion, coordinate filtering,
	# optional N filling, and QC counting. No post-format counting scan is needed.
	std_format() {
		local src="$1" out="$2" header_out="$3" input_fs tmp audit miss_col=0
		gwas_post_need_file "$src"
		gwas_post_log "Format full GWAS (single scan): $src -> $out"
		gwas_clean_header_names "$src" "$header_out"
		SNP_col=$(gwas_clean_col "${SNP_col:-}")
		CHR_col=$(gwas_clean_col "${CHR_col:-}")
		POS_col=$(gwas_clean_col "${POS_col:-}")
		EA_col=$(gwas_clean_col "${EA_col:-}")
		NEA_col=$(gwas_clean_col "${NEA_col:-}")
		EAF_col=$(gwas_clean_col "${EAF_col:-}")
		N_col=$(gwas_clean_col "${N_col:-}")
		BETA_col=$(gwas_clean_col "${BETA_col:-}")
		SE_col=$(gwas_clean_col "${SE_col:-}")
		P_col=$(gwas_clean_col "${P_col:-}")
		LOG10P_col=$(gwas_clean_col "${LOG10P_col:-}")
		[[ "$CHR_col" -gt 0 && "$POS_col" -gt 0 && "$EA_col" -gt 0 &&
			"$NEA_col" -gt 0 && "$BETA_col" -gt 0 && "$SE_col" -gt 0 && ("$P_col" -gt 0 || "$LOG10P_col" -gt 0) ]] || {
			echo "ERROR: required GWAS columns are CHR, POS, EA, NEA, BETA, SE, and P/LOG10P: $src (use --col-map SOURCE:TARGET)" >&2
			return 1
		}
		input_fs=$(gwas_clean_detect_fs "$src")
		if [[ -n "${N_TOTAL:-}" ]]; then
			miss_col=$(gwas_clean_header_line "$src" | awk -v FS="$input_fs" '{for(i=1;i<=NF;i++)if(toupper($i)=="F_MISS"){print i;exit}}')
			[[ "$miss_col" =~ ^[1-9][0-9]*$ ]] || {
				echo 'ERROR: --n-total requires an F_MISS column' >&2
				return 1
			}
		fi
		tmp="${out}.tmp.$$"
		audit="${QC_PREFIX}.format.audit.tsv"
		gwas_post_zcat "$src" | awk -v FS="$input_fs" -v OFS='\t' \
			-v snp_col="$SNP_col" -v chr_col="$CHR_col" -v pos_col="$POS_col" \
			-v ea_col="$EA_col" -v nea_col="$NEA_col" -v eaf_col="$EAF_col" -v n_col="$N_col" \
			-v beta_col="$BETA_col" -v se_col="$SE_col" -v p_col="$P_col" -v logp_col="$LOG10P_col" \
			-v fill_eaf="${FILL_EAF:-FALSE}" -v maf_col="${MAF_col:-0}" -v minor_col="${MINOR_ALLELE_col:-0}" \
			-v add_ref="${ADD_REF_ALLELE:-FALSE}" -v override_nea="${COL_MAP:-}" -v chr_prefix="${CHR_PREFIX:-}" -v fill_n="$FILL_N" -v n_total="${N_TOTAL:-}" -v miss_col="$miss_col" -v audit="$audit" -v gwas="$GWAS" '
    function get(c, x){x=(c>0 ? $c : "");gsub(/^[[:space:]]+|[[:space:]]+$/,"",x);return x}
    function val(c, x){x=get(c);return x=="" ? "NA" : x}
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function raw_p(x,lp, exponent,mantissa){
      # Split very small derived probabilities to avoid floating-point underflow.
      if(derived && lp+0>300){
        exponent=int(lp)
        if(exponent<lp+0)exponent++
        mantissa=sprintf("%.16g",10^(exponent-lp))
        if(mantissa+0>=10){mantissa="1";exponent--}
        return mantissa "e-" exponent
      }
      return derived ? sprintf("%.17g",x) : x
    }
    function validn(x){return x ~ /^[0-9]+([.][0-9]+)?$/ && x+0>0}
    function normchr(x){if(chr_prefix!=""&&index(x,chr_prefix)==1)x=substr(x,length(chr_prefix)+1);gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;sub(/^0+/,"",x);return x}
    NR==1{
      # PLINK GLM may have A1, REF and ALT but no OMITTED column. A1 may equal REF.
      if((add_ref=="TRUE" || fill_eaf=="TRUE") && toupper(override_nea)!~/:NEA(,|$)/ && toupper(get(nea_col))=="REF"){
        for(i=1;i<=NF;i++)if(toupper(get(i))=="ALT")raw_alt_col=i
        if(toupper(get(ea_col))=="ALT")
          print "WARNING: ALT is the assumed effect allele. Verify BETA/EAF coding or use --col-map." > "/dev/stderr"
      }
      print "SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P" (logp_col>0 ? OFS "LOG10P" : "") (fill_eaf=="TRUE" ? OFS "MAF" OFS "MINOR_ALLELE" : "");next
    }
    {
      chr=normchr(get(chr_col));pos=get(pos_col)
      if(chr!~/^[0-9]+$/ || chr+0<1 || chr+0>25 || pos!~/^[0-9]+$/ || pos+0<1){badcoord++;next}
      snp=get(snp_col);ea=get(ea_col);nea=get(nea_col)
      if(raw_alt_col && toupper(ea)==toupper(nea))nea=get(raw_alt_col)
      if(snp==""||snp=="NA"||snp=="."){snp=chr ":" pos;if(ea!="")snp=snp ":" ea;if(nea!="")snp=snp ":" nea}
      p=(p_col>0 ? get(p_col) : "");lp=(logp_col>0 ? get(logp_col) : "")
      derived=(!isnum(p) && isnum(lp));if(derived)p=10^(-lp)
      if(ea=="")ea="NA";if(nea=="")nea="NA";if(p=="")p="NA";if(lp=="")lp="NA"
      n=val(n_col)
      if(n_total!="" && !validn(n)){
        miss=get(miss_col)
        if(!isnum(miss)||miss+0<0||miss+0>=1){print "ERROR: invalid F_MISS at row " NR > "/dev/stderr";exit 2}
        n=int(n_total*(1-miss)+0.5);nfilled++
      }else if(fill_n!="" && !validn(n)){n=fill_n;nfilled++}else if(validn(n))nkept++
      print snp,chr+0,pos+0,ea,nea,val(eaf_col),n,val(beta_col),val(se_col),raw_p(p,lp) (logp_col>0 ? OFS lp : "") (fill_eaf=="TRUE" ? OFS val(maf_col) OFS val(minor_col) : "")
      kept++
    }
    END{
      print "GWAS\tN_OUTPUT\tN_DROPPED_BAD_COORD\tN_EXISTING\tN_FILLED" > audit
      print gwas "\t" kept+0 "\t" badcoord+0 "\t" nkept+0 "\t" nfilled+0 >> audit
    }' | {
			IFS= read -r format_header
			printf '%s\n' "$format_header"
			sort --parallel="${GWAS_SORT_THREADS:-1}" -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -t $'\t' -s -k2,2n -k3,3n
		} | gwas_clean_compress >"$tmp"
		[[ -s "$tmp" && -s "$audit" ]] || {
			echo "ERROR: format failed: $src" >&2
			rm -f -- "$tmp"
			return 1
		}
		mv -f -- "$tmp" "$out"
		rm -f -- "${out}.tbi" "${out}.csi"
		awk -F '\t' 'NR==2{print $1 "\t" $2}' "$audit" >"${QC_PREFIX}.format.nrow.tsv"
		[[ -z "$FILL_N" ]] || GWAS_POST_N_FILLED_DURING_FORMAT=TRUE
	}

	# Use each canonical panel once. chrXY holds diploid PAR, separately
	# from chrX. Skip sex-specific subsets such as chrX.female and chrX.male.
	ref_clump_pfiles() {
		local ref="$1" f prefix label chr found=FALSE
		if [[ -f "${ref}.pgen" && -f "${ref}.psam" && (-f "${ref}.pvar" || -f "${ref}.pvar.zst") ]]; then
			label=$(basename "$ref")
			chr=$(ref_chr "$label") || return 1
			printf '%s %s %s\n' "$ref" "$label" "$chr"
			return 0
		fi
		if [[ -d "$ref" ]]; then
			while IFS= read -r f; do
				prefix=${f%.pgen}
				[[ -f "${prefix}.psam" && (-f "${prefix}.pvar" || -f "${prefix}.pvar.zst") ]] || continue
				label=$(basename "$prefix")
				chr=$(ref_chr "$label") || continue
				[[ "$label" == "$(chr_label "$chr")" ]] || continue
				printf '%s %s %s\n' "$prefix" "$label" "$chr"
				found=TRUE
			done < <(find -L "$ref" -maxdepth 1 -type f -name 'chr*.pgen' | sort -V)
		else
			while IFS= read -r f; do
				prefix=${f%.pgen}
				[[ -f "${prefix}.psam" && (-f "${prefix}.pvar" || -f "${prefix}.pvar.zst") ]] || continue
				label=$(basename "$prefix")
				chr=$(ref_chr "$label") || continue
				[[ "$label" == "$(chr_label "$chr")" ]] || continue
				printf '%s %s %s\n' "$prefix" "$label" "$chr"
				found=TRUE
			done < <(compgen -G "${ref}chr*.pgen" | sort -V)
		fi
		[[ "$found" == TRUE ]] || {
			echo "ERROR: no chromosome pfile reference found: $ref" >&2
			return 1
		}
	}

	# --hm3 TRUE: filter and standardize in one raw scan. Keep exactly the union
	# of HapMap3 IDs/coordinates and variants meeting --p-hm3. Final ID QC
	# handles duplicates after mapping.  Coordinates are the fallback for files whose rsID column is NA.
	std_hm3() {
		local src="$1" out="$2" header_out="$3" input_fs tmp_tsv tmp audit n_out
		gwas_clean_need_file "$src"
		gwas_clean_need_file "$HM3"
		[[ -z "${HM3_POS:-}" ]] || gwas_clean_need_file "$HM3_POS"
		gwas_post_log "HM3 GWAS (single scan): $src -> $out"
		gwas_clean_header_names "$src" "$header_out"
		SNP_col=$(gwas_clean_col "${SNP_col:-}")
		CHR_col=$(gwas_clean_col "${CHR_col:-}")
		POS_col=$(gwas_clean_col "${POS_col:-}")
		EA_col=$(gwas_clean_col "${EA_col:-}")
		NEA_col=$(gwas_clean_col "${NEA_col:-}")
		EAF_col=$(gwas_clean_col "${EAF_col:-}")
		N_col=$(gwas_clean_col "${N_col:-}")
		BETA_col=$(gwas_clean_col "${BETA_col:-}")
		SE_col=$(gwas_clean_col "${SE_col:-}")
		P_col=$(gwas_clean_col "${P_col:-}")
		LOG10P_col=$(gwas_clean_col "${LOG10P_col:-}")
		[[ "$CHR_col" -gt 0 && "$POS_col" -gt 0 && ("$P_col" -gt 0 || "$LOG10P_col" -gt 0) ]] || {
			echo "ERROR: CHR/POS and P/LOG10P are required: $src" >&2
			return 1
		}
		input_fs=$(gwas_clean_detect_fs "$src")
		tmp_tsv="$GWAS_POST_TMP/${GWAS}.hm3.sorted.tsv"
		tmp="${out}.tmp.$$"
		audit="${QC_PREFIX}.hm3.audit.tsv"
		gwas_clean_zcat "$src" | awk -v FS="$input_fs" -v OFS='\t' \
			-v hm3_file="$HM3" -v hm3_pos_file="${HM3_POS:-}" -v pthr="$P_HM3" \
			-v snp_col="$SNP_col" -v chr_col="$CHR_col" -v pos_col="$POS_col" \
			-v ea_col="$EA_col" -v nea_col="$NEA_col" -v eaf_col="$EAF_col" -v n_col="$N_col" \
			-v beta_col="$BETA_col" -v se_col="$SE_col" -v p_col="$P_col" -v logp_col="$LOG10P_col" \
			-v fill_eaf="${FILL_EAF:-FALSE}" -v maf_col="${MAF_col:-0}" -v minor_col="${MINOR_ALLELE_col:-0}" \
			-v add_ref="${ADD_REF_ALLELE:-FALSE}" -v override_nea="${COL_MAP:-}" -v chr_prefix="${CHR_PREFIX:-}" -v fill_n="$FILL_N" -v audit="$audit" -v gwas="$GWAS" '
    function get(c,x){x=(c>0?$c:"");gsub(/^[[:space:]]+|[[:space:]]+$/,"",x);return x}
    function val(c,x){x=get(c);return x==""?"NA":x}
    function isnum(x){return x~/^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function raw_p(x,lp, exponent,mantissa){
      # Split very small derived probabilities to avoid floating-point underflow.
      if(derived && lp+0>300){
        exponent=int(lp)
        if(exponent<lp+0)exponent++
        mantissa=sprintf("%.16g",10^(exponent-lp))
        if(mantissa+0>=10){mantissa="1";exponent--}
        return mantissa "e-" exponent
      }
      return derived ? sprintf("%.17g",x) : x
    }
    function validn(x){return x~/^[0-9]+([.][0-9]+)?$/&&x+0>0}
    function normchr(x){if(chr_prefix!=""&&index(x,chr_prefix)==1)x=substr(x,length(chr_prefix)+1);gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;sub(/^0+/,"",x);return x}
    BEGIN{
      while((getline x<hm3_file)>0){gsub(/\r/,"",x);split(x,a,/[ \t]+/);if(a[1]!=""&&a[1]!="SNP")hm3[a[1]]=1}close(hm3_file)
      if(hm3_pos_file!="")while((getline x<hm3_pos_file)>0){
        gsub(/\r/,"",x);split(x,a,/[ \t]+/);ch=normchr(a[1]);bp=a[4]
        key=ch SUBSEP (bp+0)
        if(ch~/^[0-9]+$/&&bp~/^[0-9]+$/&&bp+0>0&&!(key in hm3pos))hm3pos[key]=a[2]
      }
      if(hm3_pos_file!="")close(hm3_pos_file)
    }
    NR==1{
      # PLINK GLM may have A1, REF and ALT but no OMITTED column. A1 may equal REF.
      if((add_ref=="TRUE" || fill_eaf=="TRUE") && toupper(override_nea)!~/:NEA(,|$)/ && toupper(get(nea_col))=="REF"){
        for(i=1;i<=NF;i++)if(toupper(get(i))=="ALT")raw_alt_col=i
        if(toupper(get(ea_col))=="ALT")
          print "WARNING: ALT is the assumed effect allele. Verify BETA/EAF coding or use --col-map." > "/dev/stderr"
      }
      print "SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P" (logp_col>0 ? OFS "LOG10P" : "") (fill_eaf=="TRUE" ? OFS "MAF" OFS "MINOR_ALLELE" : "");next
    }
    {
      chr=normchr(get(chr_col));pos=get(pos_col);if(chr!~/^[0-9]+$/||chr+0<1||chr+0>25||pos!~/^[0-9]+$/||pos+0<1){badcoord++;next}
      key=chr SUBSEP (pos+0);in_hm3_pos=(key in hm3pos)
      snp=get(snp_col);ea=get(ea_col);nea=get(nea_col)
      if(raw_alt_col && toupper(ea)==toupper(nea))nea=get(raw_alt_col);if(snp==""||snp=="NA"||snp=="."){
        snp=chr ":" pos;if(ea!="")snp=snp ":" ea;if(nea!="")snp=snp ":" nea
      }
      p=(p_col>0?get(p_col):"");lp=(logp_col>0?get(logp_col):"");derived=(!isnum(p) && isnum(lp));if(derived)p=10^(-lp)
      keep=(snp in hm3)||in_hm3_pos||(isnum(p)&&p+0<pthr+0);if(!keep)next
      if(ea=="")ea="NA";if(nea=="")nea="NA";if(p=="")p="NA";if(lp=="")lp="NA"
      n=val(n_col);if(fill_n!=""&&!validn(n)){n=fill_n;nfilled++}else if(validn(n))nkept++
      print snp,chr+0,pos+0,ea,nea,val(eaf_col),n,val(beta_col),val(se_col),raw_p(p,lp) (logp_col>0 ? OFS lp : "") (fill_eaf=="TRUE" ? OFS val(maf_col) OFS val(minor_col) : "");kept++
    }
    END{print "GWAS\tN_OUTPUT\tN_DROPPED_BAD_COORD\tN_EXISTING\tN_FILLED">audit;print gwas "\t" kept+0 "\t" badcoord+0 "\t" nkept+0 "\t" nfilled+0>>audit}
  ' | {
			IFS= read -r header
			printf '%s\n' "$header"
			sort --parallel="${GWAS_SORT_THREADS:-1}" -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -t $'\t' \
				-s -k2,2n -k3,3n
		} >"$tmp_tsv"
		n_out=$(($(wc -l <"$tmp_tsv") - 1))
		((n_out < 0)) && n_out=0
		gwas_clean_compress <"$tmp_tsv" >"$tmp"
		[[ -s "$tmp" ]] || {
			echo "ERROR: HM3 format failed: $src" >&2
			return 1
		}
		mv -f -- "$tmp" "$out"
		rm -f -- "${out}.tbi" "${out}.csi"
		printf '%s\t%s\n' "$GWAS" "$n_out" >"${QC_PREFIX}.hm3.nrow.tsv"
		[[ -z "$FILL_N" ]] || GWAS_POST_N_FILLED_DURING_FORMAT=TRUE
	}

	# Adapter for the unchanged format.f.sh formatter API.
	gwas_post_rsid_signature() {
		local target="$1" f
		{
			printf '%s\n' "rsid-v1|$GRCH|$RSID_UNMATCHED|$HM3_MODE|$P_HM3|$DBSNP|$HM3|$FILL_N|${N_TOTAL:-}"
			printf '%s\n' "columns|${CHR_PREFIX:-}|${COL_MAP:-}"
			printf '%s\n' "frequency|${FILL_EAF:-FALSE}|${REFGEN_CLUMP:-}|${REFGEN_KEEP:-}"
			for f in "$target" "$RAW" "$PHEF" "$PERF_F" "${PERF_F%/*}/format.py" "$DBSNP" "$HM3" "${HM3_POS:-}" "${REFGEN_KEEP:-}"; do
				[[ ! -s "$f" ]] || stat -Lc '%n|%s|%y' -- "$f"
			done
		} | sha256sum | cut -d ' ' -f 1
	}

	gwas_post_rsid_current() {
		[[ "$RSID_MODE" != TRUE ]] && return 0
		local marker="${QC_PREFIX}.rsid.done"
		[[ -s "$marker" && "$(cat "$marker")" == "$(gwas_post_rsid_signature "$1")" ]]
	}

	gwas_post_resolve_ids() {
		local target="$1" signature marker="${QC_PREFIX}.rsid.done"
		local mapped="$GWAS_POST_TMP/$GWAS.rsids.tsv" compressed="$GWAS_POST_TMP/$GWAS.rsids.gz"
		local -a filter_args=()
		[[ "$RSID_MODE" == TRUE ]] || return 0
		signature=$(gwas_post_rsid_signature "$target")
		if [[ "$REPLACE" != TRUE && -s "$marker" && "$(cat "$marker")" == "$signature" ]]; then
			gwas_post_log "rsID conversion is current: $target"
			return 0
		fi
		[[ "$HM3_MODE" != TRUE ]] || filter_args=(--hm3-file "$HM3" --p-hm3 "$P_HM3")
		gwas_post_log "Resolve SNP IDs using GRCh$GRCH coordinates and alleles; unmatched=$RSID_UNMATCHED"
		python3 "${PERF_F%/*}/format.py" format-rsids --input "$target" --output "$mapped" \
			--audit "${QC_PREFIX}.rsid.tsv" --unresolved "${QC_PREFIX}.rsid.unresolved.tsv.gz" \
			--dbsnp "$DBSNP" --cache "$RSID_CACHE" --grch "$GRCH" --unmatched "$RSID_UNMATCHED" \
			"${filter_args[@]}" || return 1
		local count_kind=format
		[[ "$HM3_MODE" != TRUE ]] || count_kind=hm3
		awk -F '\t' -v gwas="$GWAS" '$1=="output"{print gwas "\t" $2}' "${QC_PREFIX}.rsid.tsv" > "${QC_PREFIX}.${count_kind}.nrow.tsv"
		# Preserve an unchanged standardized file (and its downstream artifacts).
		if awk -F '\t' '$1=="mapped"{mapped=$2}$1=="input"{n=$2}$1=="output"{out=$2}END{exit !(mapped>0||out<n)}' "${QC_PREFIX}.rsid.tsv"; then
			gwas_clean_compress < "$mapped" > "$compressed"
			bgzip -t "$compressed" || return 1
			mv -f -- "$compressed" "$target"
			rm -f -- "${target}.tbi" "${target}.csi" "${THIN_OUT}.done" \
				"$CLUMP_DONE" "$COJO_DONE" "${MERGED}.lead.done" "$AWK_SNP" \
				"$MAGMA_DIR/magma.done" "$MH_META"
		fi
		rm -f -- "$mapped"
		gwas_post_rsid_signature "$target" > "${marker}.tmp.$$"
		mv -f -- "${marker}.tmp.$$" "$marker"
	}

	std_small() {
		if [[ "${HM3_MODE:-FALSE}" == TRUE ]]; then
			std_hm3 "$1" "$2" "${QC_PREFIX}.header.hm3.txt"
		else
			std_format "$1" "$2" "${QC_PREFIX}.header.format.txt"
		fi
	}

	gwas_post_fill_missing_fields() {
		local target="$1" saved_fill_n="$FILL_N" before
		# A current rsID receipt describes the file AFTER frequency/N filling.
		# Resuming an unfinished lead/plot must not rewrite it and invalidate rsIDs.
		if [[ "$REPLACE" != TRUE && "$RSID_MODE" == TRUE ]] && gwas_post_rsid_current "$target"; then
			gwas_post_log "Reuse formatted GWAS with current N/EAF/rsID receipt: $target"
			return 0
		fi
		before=$(stat -Lc '%s|%y' -- "$target")
		if [[ "$GWAS_POST_N_FILLED_DURING_FORMAT" == TRUE ]]; then FILL_N=""; fi
		gwas_post_fill_missing_fields_legacy "$target"
		FILL_N="$saved_fill_n"
		if [[ "$(stat -Lc '%s|%y' -- "$target")" != "$before" ]]; then
			rm -f -- "${target}.tbi" "${target}.csi"
		fi
	}

	gwas_post_add_eaf() {
		local target="$1" tmp marker="${QC_PREFIX}.rsid.done"
		[[ "$DO_LIFTOVER" != TRUE ]] || return 0
		if [[ "$FILL_EAF" != TRUE ]]; then
			rm -f -- "${QC_PREFIX}.eaf.tsv" "${QC_PREFIX}.eaf.review.tsv.gz"
			return 0
		fi
		if [[ "$REPLACE" != TRUE && -s "${QC_PREFIX}.eaf.tsv" ]] && gwas_contract check format; then
			return 0
		fi
		tmp=$(mktemp "${target}.eaf.XXXXXXXX.gz") || return 1
		if ! (set -o pipefail
			gwas_post_zcat "$target" | python3 "${PERF_F%/*}/frequency.py" fill | gwas_clean_compress > "$tmp") || ! bgzip -t "$tmp"; then
			rm -f -- "$tmp"
			return 1
		fi
		mv -f -- "$tmp" "$target" || return 1
		rm -f -- "${target}.csi" "${target}.tbi" "${THIN_OUT}.done"
		if [[ "$RSID_MODE" == TRUE ]]; then
			gwas_post_rsid_signature "$target" > "${marker}.tmp.$$"
			mv -f -- "${marker}.tmp.$$" "$marker"
		fi
	}

	gwas_post_add_ref() {
		local target="$1" tmp marker="${QC_PREFIX}.rsid.done"
		# During liftover annotate the target in the mapping pass, before publishing its receipt.
		[[ "$DO_LIFTOVER" != TRUE ]] || return 0
		if [[ "$ADD_REF_ALLELE" != TRUE ]]; then
			rm -f -- "${QC_PREFIX}.ref_allele.tsv" "${QC_PREFIX}.ref_allele.review.tsv.gz"
			return 0
		fi
		if [[ "$REPLACE" != TRUE && -s "${QC_PREFIX}.ref_allele.tsv" ]] && gwas_contract check format; then
			return 0
		fi
		tmp=$(mktemp "${target}.ref.XXXXXXXX.gz") || return 1
		if ! (set -o pipefail
			python3 "$REF_HELPER" --input "$target" --fasta "$REF_FASTA" --build "$REF_BUILD" \
				--qc-prefix "$QC_PREFIX" | gwas_clean_compress > "$tmp") || ! bgzip -t "$tmp"; then
			rm -f -- "$tmp"
			return 1
		fi
		mv -f -- "$tmp" "$target" || return 1
		rm -f -- "${target}.csi" "${target}.tbi" "${THIN_OUT}.done"
		if [[ "$RSID_MODE" == TRUE ]]; then
			gwas_post_rsid_signature "$target" > "${marker}.tmp.$$"
			mv -f -- "${marker}.tmp.$$" "$marker"
		fi
	}

	gwas_clean_liftover_small_to_final() {
		local -a args=()
		if [[ "$ADD_REF_ALLELE" == TRUE ]]; then
			args=(--add-ref-allele --source-fasta "$REF_SOURCE" --target-fasta "$REF_FASTA")
		fi
		if [[ ${EXTERNAL_LIFT_INPUT:-FALSE} == TRUE ]]; then args+=(--read-only-source); fi
		python3 "$LIFTOVER_HELPER" liftover "${args[@]}" --input "$SMALL" --output "$FINAL" \
			--chain "$CHAIN" --liftOver "$LIFTOVER_BIN" --qc-prefix "$QC_PREFIX" \
			--source-build 37 --target-build 38 --replace "$REPLACE"
	}

	gwas_post_ensure_index() {
		local file="$1"
		[[ -s "$file" ]] || return 0
		if ! gwas_index_valid "$file"; then gwas_index_file "$file"; fi
	}

	gwas_post_cis_regions() {
		local output="$1"
		awk -v name="$GWAS" -v flank="$CIS_FLANK" 'BEGIN{OFS="\t"}
    function chr(x){gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;sub(/^0+/,"",x);return x}
    /^[[:space:]]*($|#)/{next}
    $4==name{s=$2-flank;if(s<1)s=1;e=$3+flank;print chr($1),s,e}
  ' "$CIS_BED" | sort -k1,1V -k2,2n -k3,3n | awk 'BEGIN{OFS="\t"}
    NR==1{c=$1;s=$2;e=$3;next}
    $1==c&&$2<=e+1{if($3>e)e=$3;next}
    {print c,s,e;c=$1;s=$2;e=$3}
    END{if(NR)print c,s,e}' >"$output"
	}

	# Indexed cis extraction is proportional to the requested loci, not to the
	# whole GWAS. A full-scan fallback remains for legacy/non-indexable inputs.
	gwas_clean_make_cis() {
		local regions="$GWAS_POST_TMP/${GWAS}.cis.regions.tsv" body="$GWAS_POST_TMP/${GWAS}.cis.body.tsv" tmp header
		[[ -n "${CIS_BED:-}" ]] || {
			echo "ERROR: --cis-bed is required for cis output" >&2
			return 2
		}
		if [[ "$REPLACE" != TRUE && -s "$CIS_OUT" ]]; then
			if gwas_index_valid "$CIS_OUT"; then
				gwas_clean_log "indexed cis file exists: $CIS_OUT"
				return 0
			fi
			gwas_clean_log "repair missing/stale cis BGZF index: $CIS_OUT"
			if gwas_index_file "$CIS_OUT" && gwas_index_valid "$CIS_OUT"; then
				gwas_clean_log "indexed cis file ready: $CIS_OUT"
				return 0
			fi
			echo "ERROR: failed to repair cis BGZF/index: $CIS_OUT" >&2
			return 1
		fi
		gwas_clean_need_file "$FINAL"
		gwas_clean_need_file "$CIS_BED"
		gwas_post_cis_regions "$regions"
		tmp="${CIS_OUT}.tmp.$$"
		header=$(gwas_index_header "$FINAL")
		[[ -n "$header" ]] || {
			echo "ERROR: unreadable GWAS header: $FINAL" >&2
			return 1
		}
		: >"$body"
		if [[ -s "$regions" ]]; then
			gwas_post_ensure_index "$FINAL"
			while IFS=$'\t' read -r chr start end; do
				tabix "$FINAL" "${chr}:${start}-${end}"
			done <"$regions" >"$body"
		fi
		{
			printf '%s\n' "$header"
			sort --parallel="${GWAS_SORT_THREADS:-1}" -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -t $'\t' -k2,2n -k3,3n -k1,1 -u "$body"
		} |
			gwas_clean_compress >"$tmp"
		mv -f -- "$tmp" "$CIS_OUT"
		rm -f -- "${CIS_OUT}.tbi" "${CIS_OUT}.csi"
		gwas_index_file "$CIS_OUT"
		printf '%s\t%s\n' "$GWAS" "$(wc -l <"$body" | tr -d ' ')" >"${QC_PREFIX}.cis.nrow.tsv"
		gwas_clean_log "cis subset via tabix: $FINAL -> $CIS_OUT"
	}

	gwas_post_thin() {
		[[ "${THIN_MODE:-FALSE}" == TRUE ]] || return 0
		[[ "$DO_STEP" == all || ",$DO_STEP," =~ ,(format|thin|mplot|liftover), ]] || return 0
		local signature marker="${THIN_OUT}.done" before after
		if gwas_thin_plot_only "$DO_STEP"; then
			if ! gwas_thin_plot_ready "$FINAL" "$THIN_OUT"; then
				echo "ERROR: mplot requires an existing thin GWAS with a valid, current index: $THIN_OUT" >&2
				echo "ERROR: run thin first (or thin,mplot); mplot does not regenerate thin data." >&2
				return 1
			fi
			gwas_post_log "Reuse existing thin GWAS for plotting: $THIN_OUT"
			return 0
		fi
		if [[ "$REPLACE" != TRUE ]] && gwas_thin_complete "$FINAL" "$THIN_OUT" "$GRCH" "$THIN_CHR_MAX" "$HM3" "${HM3_POS:-}" "$THIN_R" "$PHE_R"; then
			gwas_post_log "SKIP completed thin GWAS: $THIN_OUT"
			return 0
		fi
		# Invalidate legacy plot completion before regenerating the thin data.
		rm -f -- "$marker" "${MH_META}"
		before=$(stat -Lc '%s|%y' -- "$FINAL") || return 1
		"${WORKFLOW_RSCRIPT:-Rscript}" --vanilla "$THIN_R" thin --input "$FINAL" --output "$THIN_OUT" \
			--grch "$GRCH" --chr-max "$THIN_CHR_MAX" --hm3-file "$HM3" --hm3-pos "${HM3_POS:-}" \
			--phe-r "$PHE_R" --replace "$REPLACE" || return $?
		after=$(stat -Lc '%s|%y' -- "$FINAL") || return 1
		[[ "$before" == "$after" ]] || {
			echo "ERROR: source changed while thinning: $FINAL" >&2
			return 1
		}
		signature=$(gwas_thin_signature "$FINAL" "$THIN_OUT" "$GRCH" "$THIN_CHR_MAX" "$HM3" "${HM3_POS:-}" "$THIN_R" "$PHE_R") || return 1
		printf '%s\n' "$signature" >"$marker.tmp.$$"
		mv -f -- "$marker.tmp.$$" "$marker"
	}

	gwas_post_prepare_views() {
		local want_magma=FALSE want_mplot=FALSE want_lead=FALSE raw_plot plot_tsv
		[[ "$GWAS_POST_VIEWS_READY" == TRUE ]] && return 0
		[[ ",${DO_STEP}," == *,magma,* ]] && want_magma=TRUE
		[[ "$DO_STEP" == all || ",${DO_STEP}," == *,mplot,* ]] && want_mplot=TRUE
		[[ "$DO_STEP" == all || ",${DO_STEP}," == *,lead,* ]] && want_lead=TRUE
		if [[ "$want_mplot" == TRUE && "${THIN_MODE:-FALSE}" == TRUE ]]; then
			gwas_post_need_file "$THIN_OUT"
			GWAS_POST_MPLOT_INPUT="$THIN_OUT"
			want_mplot=FALSE
		fi
		[[ "$want_magma" == TRUE || "$want_mplot" == TRUE || "$want_lead" == TRUE ]] || {
			GWAS_POST_VIEWS_READY=TRUE
			return 0
		}
		gwas_post_need_file "$FINAL"
		if [[ "$want_mplot" == TRUE ]]; then
			gwas_post_need_file "$HM3"
			[[ -z "${HM3_POS:-}" ]] || gwas_post_need_file "$HM3_POS"
		fi
		GWAS_POST_MAGMA_ROWS="$GWAS_POST_TMP/${GWAS}.magma.rows.tsv"
		GWAS_POST_LEAD_VIEW="$GWAS_POST_TMP/${GWAS}.lead.tsv"
		raw_plot="$GWAS_POST_TMP/${GWAS}.mplot.tsv"
		plot_tsv="${QC_PREFIX}.mplot.hm3.gz"
		: >"$GWAS_POST_MAGMA_ROWS"
		: >"$GWAS_POST_LEAD_VIEW"
		: >"$raw_plot"
		gwas_post_log "single full-GWAS scan for requested module views: magma=$want_magma mplot=$want_mplot lead=$want_lead"
		gwas_post_zcat "$FINAL" | awk -v FS='\t' -v OFS='\t' \
			-v want_magma="$want_magma" -v want_mplot="$want_mplot" -v want_lead="$want_lead" \
			-v magma_out="$GWAS_POST_MAGMA_ROWS" -v plot_out="$raw_plot" -v lead_out="$GWAS_POST_LEAD_VIEW" \
			-v fill_n="${FILL_N:-}" -v hm3_file="$HM3" -v hm3_pos_file="${HM3_POS:-}" -v plot_p='0.001' -v lead_p="$P_LEAD" '
    function isnum(x){return x~/^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function normchr(x){gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;sub(/^0+/,"",x);return x}
    BEGIN{
      if(want_mplot=="TRUE"){
        while((getline x<hm3_file)>0){split(x,a,/[ \t]+/);if(a[1]!=""&&a[1]!="SNP")hm3[a[1]]=1}close(hm3_file)
        if(hm3_pos_file!="")while((getline x<hm3_pos_file)>0){
          gsub(/\r/,"",x);split(x,a,/[ \t]+/);ch=normchr(a[1]);bp=a[4]
          if(ch~/^[0-9]+$/&&bp~/^[0-9]+$/&&bp+0>0)hm3pos[ch SUBSEP (bp+0)]=1
        }
        if(hm3_pos_file!="")close(hm3_pos_file)
      }
    }
    NR==1{
      for(i=1;i<=NF;i++){h=toupper($i);sub(/^#/,"",h);c[h]=i}
      if(want_magma=="TRUE"&&(!("SNP" in c)||!("P" in c)||!("CHR" in c)||!("POS" in c)||!("EA" in c)||!("NEA" in c))){print "ERROR: MAGMA view requires SNP/P/CHR/POS/EA/NEA" > "/dev/stderr";exit 2}
      if(fill_n!=""&&!("N" in c)){c["N"]=NF+1;$(c["N"])="N"}
      if(want_mplot=="TRUE")print > plot_out
      if(want_lead=="TRUE")print > lead_out
      next
    }
    {
      snp=("SNP" in c?$(c["SNP"]):"");p=("P" in c?$(c["P"]):"");n=("N" in c?$(c["N"]):"NA")
      if(fill_n!=""&&(!isnum(n)||n+0<=0)){n=fill_n;$(c["N"])=n}
      chr=("CHR" in c?normchr($(c["CHR"])):"");pos=("POS" in c?$(c["POS"]):"")
      if(want_magma=="TRUE"&&snp!=""&&snp!="NA"&&snp!="."&&isnum(p)&&p+0>=0&&p+0<=1)print snp,p,n,chr,pos,$(c["EA"]),$(c["NEA"]) > magma_out
      if(want_mplot=="TRUE"&&((snp in hm3)||((chr SUBSEP (pos+0)) in hm3pos)||(isnum(p)&&p+0<plot_p)))print > plot_out
      if(want_lead=="TRUE"&&isnum(p)&&p+0<=lead_p)print > lead_out
    }'
		if [[ "$want_mplot" == TRUE ]]; then
			gwas_clean_compress <"$raw_plot" >"$plot_tsv"
			GWAS_POST_MPLOT_INPUT="$plot_tsv"
		fi
		GWAS_POST_VIEWS_READY=TRUE
	}

	gwas_post_magma_annotation() {
		local ref_tag window_tag cache_key cache_dir annot meta lock_file lock_fd tmp_prefix
		local snploc_raw snploc pvar prefix nloc hash meta_tmp
		ref_tag=$(printf '%s' "$REFGEN_CLUMP" | sha256sum | awk '{print substr($1,1,16)}')
		window_tag=$(printf '%s' "$MAGMA_WINDOW" | tr -c 'A-Za-z0-9._-' '_')
		cache_key="v2.GRCh${GRCH}.window_${window_tag}.ref_${ref_tag}"
		cache_dir="$MAGMA_ANNOT_CACHE/v2/GRCh$GRCH/window_$window_tag/ref_$ref_tag"
		annot="$cache_dir/genes.annot"
		meta="$cache_dir/annotation.meta.tsv"
		mkdir -p "$(dirname "$cache_dir")"
		lock_file="${cache_dir}.lock"
		exec {lock_fd}>"$lock_file"
		flock "$lock_fd"
		if [[ ! -s "$annot" || ! -s "$meta" ]]; then
			mkdir -p "$cache_dir"
			snploc_raw="$GWAS_POST_TMP/reference.snp.loc.raw"
			snploc="$GWAS_POST_TMP/reference.snp.loc"
			: >"$snploc_raw"
			while read -r prefix _rest; do
				if [[ ! -s "${prefix}.pvar" && -s "${prefix}.pvar.zst" ]]; then pvar="${prefix}.pvar.zst"; else pvar="${prefix}.pvar"; fi
				gwas_clean_zcat "$pvar" | awk -v FS='[ \t]+' -v OFS='\t' '
        /^##/{next}
        /^#CHROM/{for(i=1;i<=NF;i++){h=toupper($i);sub(/^#/,"",h);c[h]=i}next}
        {id=$(c["ID"]);ch=$(c["CHROM"]);pos=$(c["POS"]);gsub(/^chr/,"",ch);if(id!=""&&id!="."&&ch~/^([1-9]|1[0-9]|2[0-5])$/&&pos~/^[0-9]+$/)print id,ch,pos}' >>"$snploc_raw"
			done < <(ref_clump_pfiles "$REFGEN_CLUMP")
			sort -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -k1,1 -k2,2n -k3,3n "$snploc_raw" | awk '$1!=last{print;last=$1}' >"$snploc"
			nloc=$(wc -l <"$snploc" | tr -d ' ')
			((nloc > 1000)) || {
				echo "ERROR: too few shared MAGMA reference SNPs: $nloc" >&2
				return 1
			}
			hash=$(sha256sum "$snploc" | awk '{print $1}')
			tmp_prefix="$GWAS_POST_TMP/annotation.$$"
			gwas_post_log "Build shared MAGMA annotation from GRCh$GRCH reference coordinates: $annot"
			if [[ "$MAGMA_WINDOW" == "0,0" || "$MAGMA_WINDOW" == 0 ]]; then
				magma --annotate --snp-loc "$snploc" --gene-loc "$GENE_LOC" --out "$tmp_prefix"
			else
				magma --annotate window="$MAGMA_WINDOW" --snp-loc "$snploc" --gene-loc "$GENE_LOC" --out "$tmp_prefix"
			fi
			gwas_post_need_file "$tmp_prefix.genes.annot"
			mv -f -- "$tmp_prefix.genes.annot" "${annot}.tmp.$$"
			mv -f -- "${annot}.tmp.$$" "$annot"
			meta_tmp="${meta}.tmp.$$"
			printf 'key\tvalue\ngrch\t%s\nwindow_kb\t%s\ngene_loc\t%s\nrefgen_clump\t%s\nsnp_loc_n\t%s\nsnp_loc_sha256\t%s\n' \
				"$GRCH" "$MAGMA_WINDOW" "$GENE_LOC" "$REFGEN_CLUMP" "$nloc" "$hash" >"$meta_tmp"
			mv -f -- "$meta_tmp" "$meta"
		else
			gwas_post_log "Reuse shared MAGMA reference annotation: $annot"
		fi
		MAGMA_ANNOT="$annot"
		MAGMA_ANNOT_KEY="$cache_key"
		MAGMA_SNPLOC_N=$(awk -F '\t' '$1=="snp_loc_n"{print $2;exit}' "$meta")
		MAGMA_SNPLOC_HASH=$(awk -F '\t' '$1=="snp_loc_sha256"{print $2;exit}' "$meta")
		flock -u "$lock_fd"
		exec {lock_fd}>&-
	}

	# Scan a shared reference once, using large reads across Windows mounts.
	gwas_post_magma_reference_chromosomes() {
		local bim="$1" out="$2" key cache lock_fd
		key=$({
			printf '%s\n' "$bim"
			stat -Lc '%s %y' -- "$bim"
		} | sha256sum | cut -d ' ' -f 1)
		cache="${GWAS_POST_TMP_BASE:-${TMPDIR:-$DIR_RUNTIME_TMP}}/shared/magma/${key}.chromosomes"
		mkdir -p "${cache%/*}"
		exec {lock_fd}>"${cache}.lock"
		flock "$lock_fd"
		if [[ ! -s "$cache" ]]; then
			if ! cat -- "$bim" | awk '{ch=$1;sub(/^chr/,"",ch);if(ch=="X")ch=23;if(ch=="Y")ch=24;if(ch=="MT"||ch=="M")ch=25;if(!seen[ch]++)print ch}' >"${cache}.tmp.$$"; then
				rm -f -- "${cache}.tmp.$$"
				flock -u "$lock_fd"
				exec {lock_fd}>&-
				return 1
			fi
			mv -f -- "${cache}.tmp.$$" "$cache"
		fi
		cp -- "$cache" "$out"
		flock -u "$lock_fd"
		exec {lock_fd}>&-
	}

	gwas_post_prepare_magma_rows() {
		[[ "${GWAS_POST_MAGMA_MAPPED_READY:-FALSE}" != TRUE ]] || return 0
		gwas_post_prepare_views || return $?
		local mapped_rows="$GWAS_POST_TMP/$GWAS.magma.rsids.tsv"
		local mapped_loc="$GWAS_POST_TMP/$GWAS.magma.rsids.loc"
		gwas_post_log "Prepare compatible MAGMA rsIDs and GRCh$GRCH annotation coordinates"
		python3 "${PERF_F%/*}/format.py" magma-ids \
			--rows "$GWAS_POST_MAGMA_ROWS" --output "$mapped_rows" --snploc "$mapped_loc.raw" \
			--audit "${QC_PREFIX}.magma.ids.tsv" --bim "${MAGMA_REF}.bim" \
			--dbsnp "$DBSNP" \
			--cache "$MAGMA_ANNOT_CACHE/rsid-map-v1/GRCh$GRCH" || return 1
		sort -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -k1,1 -k2,2n -k3,3n -u "$mapped_loc.raw" >"$mapped_loc" || return $?
		GWAS_POST_MAGMA_ROWS="$mapped_rows"
		GWAS_POST_MAGMA_MAPPED_READY=TRUE
	}

	gwas_post_magma() {
		local pval header narg has_usable_n nloc npval meta_tmp
		[[ ",${DO_STEP}," == *,magma,* ]] || return 0
		local reference_chromosomes="$GWAS_POST_TMP/magma.reference.chromosomes"
		gwas_post_magma_reference_chromosomes "${MAGMA_REF}.bim" "$reference_chromosomes" || return 1
		if ! gwas_post_check_chromosome_coverage magma "$reference_chromosomes"; then
			rm -f "$MAGMA_DIR/magma.done"
			return 1
		fi
		if [[ "$REPLACE" != TRUE && -s "$MAGMA_DIR/magma.done" && -s "$MAGMA_PREFIX.genes.out" && -s "$MAGMA_PREFIX.genes.raw" ]]; then
			gwas_post_prune_magma_dir
			gwas_post_log "MAGMA exists: $MAGMA_PREFIX.genes.out"
			return 0
		fi
		command -v magma >/dev/null 2>&1 || {
			echo "ERROR: magma not found in PATH" >&2
			return 1
		}
		gwas_post_prepare_magma_rows || return $?
		mkdir -p "$MAGMA_DIR"
		rm -f "$MAGMA_DIR/magma.done" "$MAGMA_DIR/magma.meta.tsv"
		local mapped_loc="$GWAS_POST_TMP/$GWAS.magma.rsids.loc"
		narg=$(gwas_magma_n_argument) || return $?
		pval="$GWAS_POST_TMP/$GWAS.pval"
		if [[ "$narg" == ncol=N ]]; then
			{
				printf 'SNP\tP\tN\n'
				sort -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -k1,1 -k2,2g "$GWAS_POST_MAGMA_ROWS" | awk -F '\t' '$1!=last&&$3~/^[0-9]+([.][0-9]+)?$/&&$3+0>=50{print;last=$1}'
			} >"$pval"
		else
			{
				printf 'SNP\tP\n'
				sort -T "$GWAS_POST_TMP" -S "$GWAS_POST_SORT_MEMORY" -k1,1 -k2,2g "$GWAS_POST_MAGMA_ROWS" | awk -F '\t' '$1!=last{print $1 "\t" $2;last=$1}'
			} >"$pval"
		fi
		npval=$(($(wc -l <"$pval") - 1))
		((npval > 1000)) || {
			echo "ERROR: too few MAGMA SNPs: pval=$npval" >&2
			return 1
		}
		gwas_post_magma_annotation "$mapped_loc"
		nloc="$MAGMA_SNPLOC_N"
		magma --bfile "$MAGMA_REF" synonyms="$SYNONYMS" --pval "$pval" "$narg" --gene-annot "$MAGMA_ANNOT" --out "$MAGMA_PREFIX"
		[[ -s "$MAGMA_PREFIX.genes.out" && -s "$MAGMA_PREFIX.genes.raw" ]] || {
			echo "ERROR: MAGMA output missing: $MAGMA_PREFIX" >&2
			return 1
		}
		meta_tmp="$MAGMA_DIR/magma.meta.tsv.tmp.$$"
		printf 'key\tvalue\ngwas\t%s\ngrch\t%s\ngene_loc\t%s\nld_reference\t%s\nsynonyms\t%s\nwindow_kb\t%s\nsnp_loc_n\t%s\npval_n\t%s\nannotation_cache\t%s\nannotation_key\t%s\nsnp_loc_sha256\t%s\n' \
			"$GWAS" "$GRCH" "$GENE_LOC" "$MAGMA_REF" "$SYNONYMS" "$MAGMA_WINDOW" "$nloc" "$npval" "$MAGMA_ANNOT" "$MAGMA_ANNOT_KEY" "$MAGMA_SNPLOC_HASH" >"$meta_tmp"
		mv -f -- "$meta_tmp" "$MAGMA_DIR/magma.meta.tsv"
		gwas_post_prune_magma_dir
		date '+%F %T' >"$MAGMA_DIR/magma.done"
		gwas_post_log "MAGMA done: $MAGMA_PREFIX.genes.out"
	}

	gwas_post_mplot_current() {
		local genes="${MAGMA_PREFIX}.genes.out" signal_input=none
		[[ -z "$ADD_SIGNAL" ]] || signal_input="$ADD_SIGNAL"
		[[ -s "$MH_PNG" && -s "$MH_META" && -s "$MH_FLAG" && "$MH_PNG" -nt "$FINAL" ]] || return 1
		if [[ "${THIN_MODE:-FALSE}" == TRUE ]]; then
			[[ -s "$THIN_OUT" && "$MH_PNG" -nt "$THIN_OUT" ]] || return 1
		fi
		awk -F '\t' -v thin="${THIN_MODE:-FALSE}" -v cap="${THIN_CHR_MAX:-10000}" -v method="$PLOT_METHOD" -v panel="$ADD_PANEL" -v grch="$GRCH" \
			-v signal="$signal_input" -v match_col="$SIGNAL_MATCH_COL" -v match_value="$SIGNAL_MATCH_VALUE" \
			-v locus_pos="$SIGNAL_LOCUS_POS" -v display_col="$SIGNAL_DISPLAY_COL" -v write_sig="$WRITE_SIG" \
			-v prot_names="${PROT_NAMES:-}" -v prot_sha="${PROT_NAMES_SHA256:-}" -v prot_cohort="${PROT_COHORT:-}" \
			-v plot_width="$PLOT_WIDTH" -v plot_height="$PLOT_HEIGHT" -v plot_res="$PLOT_RES" '
    $1=="plot_method"&&$2==method{m=1}
    $1=="add_panel"&&$2==panel{p=1}
    $1=="grch"&&$2==grch{g=1}
    $1=="magma_threshold"&&$2+0==2.5e-6{t=1}
    $1=="mplot_style"&&$2==10{s=1}
    $1=="prot_names"&&$2==prot_names{pn=1}
    $1=="prot_names_sha256"&&$2==prot_sha{ps=1}
    $1=="prot_cohort"&&$2==prot_cohort{pc=1}
    $1=="thin_mode"&&$2==thin{tn=1}
    $1=="thin_chr_max"&&$2==cap{tc=1}
    $1=="plot_width"&&$2+0==plot_width+0{x=1}
    $1=="plot_height"&&$2==plot_height{y=1}
    $1=="plot_res"&&$2+0==plot_res+0{r=1}
    $1=="write_sig"&&$2==write_sig{w=1}
    $1=="signal_input"&&$2==signal{a=1}
    $1=="signal_match_col"&&$2==match_col{b=1}
    $1=="signal_match_value"&&$2==match_value{c=1}
    $1=="signal_locus_pos"&&$2==locus_pos{d=1}
    $1=="signal_display_col"&&$2==display_col{e=1}
    END{exit !(m&&p&&g&&t&&s&&x&&y&&r&&w&&a&&b&&c&&d&&e&&tn&&tc&&pn&&ps&&pc)}' "$MH_META" || return 1
		if [[ "$ADD_PANEL" == magma ]]; then
			[[ -s "$genes" && "$MH_PNG" -nt "$genes" ]] || return 1
		fi
		if [[ -n "$ADD_SIGNAL" ]]; then
			[[ -s "$ADD_SIGNAL" && "$MH_PNG" -nt "$ADD_SIGNAL" ]] || return 1
		fi
		if [[ "$WRITE_SIG" == TRUE ]]; then
			[[ -s "$MH_SIG" && "$MH_SIG" -nt "$FINAL" ]] || return 1
			[[ ! -s "$COJO_FILE" || "$MH_SIG" -nt "$COJO_FILE" ]] || return 1
			[[ "$ADD_PANEL" != magma || "$MH_SIG" -nt "$genes" ]] || return 1
		fi
	}

	gwas_post_append_mplot_flag() {
		local lock_file lock_fd fragment_header aggregate_header
		[[ -s "$MH_FLAG" ]] || {
			echo "ERROR: mplot flag fragment is missing: $MH_FLAG" >&2
			return 1
		}
		mkdir -p "$(dirname "$MH_FLAG")" "$(dirname "$MPLOT_FLAG_FILE")"
		command -v flock >/dev/null 2>&1 || {
			echo "ERROR: flock is required to append $MPLOT_FLAG_FILE" >&2
			return 1
		}
		lock_file="$(dirname "$MPLOT_FLAG_FILE")/.0flag.lock"
		exec {lock_fd}>"$lock_file"
		flock "$lock_fd"

		fragment_header=$(awk 'NR==1 {sub(/\r$/, ""); print; exit}' "$MH_FLAG")
		if [[ "$fragment_header" != $'GWAS\tFLAG' ]]; then
			echo "ERROR: invalid mplot flag fragment header: $MH_FLAG" >&2
			flock -u "$lock_fd"
			exec {lock_fd}>&-
			return 1
		fi

		if [[ -s "$MPLOT_FLAG_FILE" ]]; then
			aggregate_header=$(awk 'NR==1 {sub(/\r$/, ""); print; exit}' "$MPLOT_FLAG_FILE")
			if [[ "$aggregate_header" != $'GWAS\tFLAG' ]]; then
				echo "ERROR: invalid mplot flag header; refusing to overwrite or append: $MPLOT_FLAG_FILE" >&2
				flock -u "$lock_fd"
				exec {lock_fd}>&-
				return 1
			fi
		else
			printf 'GWAS\tFLAG\n' >>"$MPLOT_FLAG_FILE"
		fi

		# Append only rows whose GWAS is not already present.  The aggregate is never
		# rebuilt, truncated, renamed over, or rewritten, so completed reruns preserve it.
		if ! awk -F '\t' '
    FNR==NR {if (FNR>1 && $1!="") seen[$1]=1; next}
    FNR>1 && $1!="" && $2!="" && !seen[$1]++ {print $1 "\t" $2}
  ' "$MPLOT_FLAG_FILE" "$MH_FLAG" >>"$MPLOT_FLAG_FILE"; then
			echo "ERROR: failed to append mplot flag: $MPLOT_FLAG_FILE" >&2
			flock -u "$lock_fd"
			exec {lock_fd}>&-
			return 1
		fi
		flock -u "$lock_fd"
		exec {lock_fd}>&-
	}

	gwas_post_mplot() {
		local genes="${MAGMA_PREFIX}.genes.out" meta_tmp panel_input signal_input sig_input cojo_input
		[[ "$DO_STEP" == all || ",${DO_STEP}," == *,mplot,* ]] || return 0
		if [[ -n "${PROT_NAMES:-}" ]]; then
			gwas_post_need_file "$PROT_NAMES"
			PROT_NAMES_SHA256=$(sha256sum -- "$PROT_NAMES" | cut -d ' ' -f 1)
		fi
		if [[ "$REPLACE" != TRUE ]] && gwas_post_mplot_current; then
			gwas_post_append_mplot_flag
			gwas_post_log "Manhattan plot exists and is current: $MH_PNG"
			return 0
		fi
		if [[ "$ADD_PANEL" == magma && ! -s "$genes" ]]; then
			echo "ERROR: --add-panel magma requires MAGMA output: $genes" >&2
			echo "ERROR: run the magma,mplot modules together, or create MAGMA output first" >&2
			return 1
		fi
		gwas_post_prepare_views
		[[ -s "$GWAS_POST_MPLOT_INPUT" ]] || {
			echo "ERROR: Manhattan subset missing" >&2
			return 1
		}
		mkdir -p "$(dirname "$MH_PNG")" "$(dirname "$MH_META")"
		rm -f -- "$MH_META" "${MH_PNG}.meta.tsv"
		[[ "$WRITE_SIG" != TRUE ]] || rm -f -- "$MH_SIG"
		gwas_post_log "Manhattan plot method=$PLOT_METHOD panel=$ADD_PANEL write-sig=$WRITE_SIG: $GWAS_POST_MPLOT_INPUT -> $MH_PNG"
		GWAS_FULL="$FINAL" GWAS_THIN="${THIN_MODE:-FALSE}" GWAS_PROT_COHORT="${PROT_COHORT:-}" \
			"${WORKFLOW_RSCRIPT:-Rscript}" "$MPLOT_R" mplot "$GWAS_POST_MPLOT_INPUT" "$MH_PNG" "$GWAS" "$PLOT_METHOD" "$ADD_PANEL" \
			"$genes" "$PLOT_F" "${PROT_NAMES:-}" "$MH_PLOT_BED" "$GRCH" "$MH_FLAG" \
			"$ADD_SIGNAL" "$SIGNAL_MATCH_COL" "$SIGNAL_MATCH_VALUE" "$SIGNAL_LOCUS_POS" "$SIGNAL_DISPLAY_COL" \
			"$WRITE_SIG" "$MH_SIG" "$COJO_FILE" "$PLOT_WIDTH" "$PLOT_HEIGHT" "$PLOT_RES"
		[[ -s "$MH_PNG" && -s "$MH_FLAG" ]] || {
			echo "ERROR: Manhattan plot or flag fragment was not created: $MH_PNG $MH_FLAG" >&2
			return 1
		}
		[[ "$WRITE_SIG" != TRUE || -s "$MH_SIG" ]] || {
			echo "ERROR: significant-hit summary was not created: $MH_SIG" >&2
			return 1
		}
		gwas_post_append_mplot_flag
		panel_input=none
		[[ "$ADD_PANEL" != magma ]] || panel_input="$genes"
		meta_tmp="${MH_META}.tmp.$$"
		signal_input=none
		[[ -z "$ADD_SIGNAL" ]] || signal_input="$ADD_SIGNAL"
		sig_input=none
		cojo_input=none
		if [[ "$WRITE_SIG" == TRUE ]]; then
			sig_input="$MH_SIG"
			[[ ! -s "$COJO_FILE" ]] || cojo_input="$COJO_FILE"
		fi
		printf 'key\tvalue\nplot_method\t%s\nadd_panel\t%s\ngrch\t%s\nmagma_threshold\t2.5e-6\nmplot_style\t10\nplot_width\t%s\nplot_height\t%s\nplot_res\t%s\nwrite_sig\t%s\nsig_output\t%s\ncojo_input\t%s\nsignal_input\t%s\nsignal_match_col\t%s\nsignal_match_value\t%s\nsignal_locus_pos\t%s\nsignal_display_col\t%s\ngwas\t%s\ngwas_input\t%s\nmagma_input\t%s\nflag_fragment\t%s\ncreated\t%s\n' \
			"$PLOT_METHOD" "$ADD_PANEL" "$GRCH" "$PLOT_WIDTH" "$PLOT_HEIGHT" "$PLOT_RES" "$WRITE_SIG" "$sig_input" "$cojo_input" \
			"$signal_input" "$SIGNAL_MATCH_COL" "$SIGNAL_MATCH_VALUE" "$SIGNAL_LOCUS_POS" \
			"$SIGNAL_DISPLAY_COL" "$GWAS" "$FINAL" "$panel_input" "$MH_FLAG" "$(date '+%F %T')" >"$meta_tmp"
		printf 'thin_mode\t%s\nthin_chr_max\t%s\ndisplay_input\t%s\n' "${THIN_MODE:-FALSE}" "${THIN_CHR_MAX:-10000}" "$GWAS_POST_MPLOT_INPUT" >>"$meta_tmp"
		printf 'prot_names\t%s\nprot_names_sha256\t%s\nprot_cohort\t%s\n' \
			"${PROT_NAMES:-}" "${PROT_NAMES_SHA256:-}" "${PROT_COHORT:-}" >>"$meta_tmp"
		mv -f -- "$meta_tmp" "$MH_META"
	}

	# Lead extraction now reads the tiny P-threshold view made by the shared scan.
	gwas_post_prep_lead_inputs() {
		local refs="$1" suffix=".tmp.$$" assoc ma source="${GWAS_POST_LEAD_VIEW:-$FINAL}"
		rm -f -- "${QC_PREFIX}".*.cojo_skip.log
		while IFS=$'\t' read -r _ _ _ assoc ma _; do rm -f "${assoc}${suffix}" "${ma}${suffix}"; done <"$refs"
		gwas_post_zcat "$source" | awk -v FS='\t' -v OFS='\t' -v refs="$refs" -v suffix="$suffix" -v default_n="$GWAS_N" '
    function isnum(x){return x~/^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    function normchr(x){gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;return x}
    function get(x){return x in c?$(c[x]):"NA"}
    BEGIN{while((getline line<refs)>0){split(line,a,"\t");chr=a[3];if(chr=="")continue;assoc[chr]=a[4] suffix;ma[chr]=a[5] suffix;print "SNP","CHR","POS","EA","NEA","P">assoc[chr];print "SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P","N">ma[chr]}close(refs)}
    NR==1{for(i=1;i<=NF;i++){h=toupper($i);sub(/^#/,"",h);c[h]=i}next}
    {s=get("SNP");ch=normchr(get("CHR"));pos=get("POS");ea=get("EA");nea=get("NEA");p=get("P");if(!(ch in assoc)||pos!~/^[0-9]+$/||s=="NA"||!isnum(p))next;print s,ch,pos,ea,nea,p>assoc[ch];b=get("BETA");se=get("SE");if(!isnum(b)||!isnum(se))next;n=get("N");if(!isnum(n))n=default_n;print s,ch,pos,ea,nea,get("EAF"),b,se,p,n>ma[ch]}
  '
		while IFS=$'\t' read -r _ _ _ assoc ma _; do
			mv -f "${assoc}${suffix}" "$assoc"
			mv -f "${ma}${suffix}" "$ma"
		done <"$refs"
	}

	# Use one implementation for both index construction and matching. Keeping
	# these out of the generated heredoc prevents legacy scans overriding them.
	GWAS_STORAGE_HELPER="${BASH_SOURCE[0]%/*}/format.storage.py"
	# shellcheck source=format.lead.sh
	source "${BASH_SOURCE[0]%/*}/format.lead.sh"

else


	# 馃毄 Coordinator validation and discovery
	# Sourced by format.sh: validation, completion checks, discovery and execution.
	# Configuration comes from the entry point; sourcing only defines functions.

	need_arg_value() {
		local opt="$1" val="${2-}"
		if [[ -z "$val" || "$val" == --* ]]; then
			echo "ERROR: missing value for $opt" >&2
			usage >&2
			exit 2
		fi
	}

	upper() { echo "$1" | tr '[:lower:]' '[:upper:]'; }
	has_step() { [[ ",$step," == *",$1,"* || "$step" == "all" ]]; }
	wants_magma() { [[ ",$step," == *",magma,"* ]]; }

	# Use the exact requested ancestry name. Never substitute an alternate ID.
	gwas_require_canonical_name() {
		local id=$1 dir bad
		shift
		if [[ .$id. == *.AFA.* ]]; then
			echo "ERROR: invalid GWAS name '$id'. Use .AFR instead of .AFA." >&2
			return 2
		fi
		[[ $id == *.AFR ]] || return 0
		for dir in "$@"; do
			[[ -d $dir ]] || continue
			for bad in "$dir/${id%.AFR}.AFA" "$dir/${id%.AFR}.AFA."*; do
				[[ -e $bad || -L $bad ]] || continue
				echo "ERROR: invalid GWAS file '$bad'. Expected the '$id' prefix. Resolve the name before continuing." >&2
				return 2
			done
		done
	}

	gwas_format_validate_options() {
		local selected_id
		local -a selected_ids
		if [[ $step != check ]]; then
			IFS=, read -r -a selected_ids <<< "$gwas_arg"
			for selected_id in "${selected_ids[@]}"; do
				gwas_require_canonical_name "$selected_id" "$dir_raw_arg" "$dir_clean_arg" || return 2
			done
			if [[ -n $raw_file_arg ]]; then
				gwas_require_canonical_name "${raw_file_arg##*/}" || return 2
			fi
		fi
		[[ "$chr_prefix" != *[!a-zA-Z0-9_.-]* ]] || { echo 'ERROR: --chr-prefix accepts letters, digits, dots, underscores, and hyphens' >&2; exit 2; }
		add_ref_allele=$(upper "$add_ref_allele")
		[[ "$add_ref_allele" == TRUE || "$add_ref_allele" == FALSE ]] || { echo 'ERROR: --add-ref-allele must be TRUE or FALSE' >&2; exit 2; }
		if [[ -n "$ref_fasta_arg" ]]; then
			[[ "$add_ref_allele" == TRUE ]] || { echo 'ERROR: --ref-fasta requires --add-ref-allele TRUE' >&2; exit 2; }
			ref_fasta_arg=$(realpath -m -- "$ref_fasta_arg")
		fi
		rsid_mode=$(upper "$rsid_mode")
		[[ "$rsid_mode" == TRUE || "$rsid_mode" == FALSE ]] || { echo 'ERROR: --rsid must be TRUE or FALSE' >&2; exit 2; }
		[[ "$rsid_unmatched" == drop || "$rsid_unmatched" == keep ]] || { echo 'ERROR: --rsid-unmatched must be drop or keep' >&2; exit 2; }
		[[ -z "$sample_info" || ( -z "$fill_n" && -z "$n_total" ) ]] || { echo 'ERROR: --sample-info cannot be combined with --fill-n or --n-total' >&2; exit 2; }
		replace=$(upper "$replace")
		fill_eaf=$(upper "$fill_eaf")
		if [[ "$fill_eaf" == TRUE ]]; then
			has_step format || has_step liftover || { echo 'ERROR: --fill-eaf requires format or liftover' >&2; exit 2; }
			raf_root=$(realpath -m -- "$raf_root")
		fi
		run_cmd=$(upper "$run_cmd")
		refGen_pop=$(upper "$refGen_pop")
		if [[ -z "$refGen_pop" || "$refGen_pop" == *[!A-Z0-9_-]* ]]; then
			echo "ERROR: --refgen-pop must be a simple population label: $refGen_pop" >&2
			exit 2
		fi
		foreground=$(upper "$foreground")
		liftOver=$(upper "$liftOver")
		delete_raw=$(upper "$delete_raw")
		hm3_mode=$(upper "$hm3_mode")
		thin=$(upper "$thin")
		write_sig=$(upper "$write_sig")
		step=$(echo "$step" | tr '[:upper:]' '[:lower:]')
		if [[ "$add_ref_allele" == TRUE ]] && ! has_step format && ! has_step liftover; then
			echo 'ERROR: use --add-ref-allele TRUE with format, liftover or run.' >&2
			exit 2
		fi
		category=$(echo "$category" | tr '[:upper:]' '[:lower:]')
		add_panel=$(echo "$add_panel" | tr '[:upper:]' '[:lower:]')
		plot_height=$(echo "$plot_height" | tr '[:upper:]' '[:lower:]')
		[[ "$add_panel" == none || "$add_panel" == magma ]] || {
			echo "ERROR: --add-panel must be none or magma: $add_panel" >&2
			exit 2
		}

		[[ "$hm3_mode" == "TRUE" || "$hm3_mode" == "FALSE" ]] || {
			echo "ERROR: --hm3 must be TRUE or FALSE; use --hm3-file FILE for the reference list" >&2
			exit 2
		}
		[[ "$thin" == TRUE || "$thin" == FALSE ]] || {
			echo "ERROR: --thin must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$thin_chr_max" =~ ^[1-9][0-9]*$ ]] || {
			echo "ERROR: --thin-chr-max must be a positive integer" >&2
			exit 2
		}
		[[ "$replace" == "TRUE" || "$replace" == "FALSE" ]] || {
			echo "ERROR: --replace must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$fill_eaf" == "TRUE" || "$fill_eaf" == "FALSE" ]] || {
			echo "ERROR: --fill-eaf must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$run_cmd" == "TRUE" || "$run_cmd" == "FALSE" ]] || {
			echo "ERROR: --run-cmd must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$foreground" == "TRUE" || "$foreground" == "FALSE" ]] || {
			echo "ERROR: --foreground must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$liftOver" == "TRUE" || "$liftOver" == "FALSE" ]] || {
			echo "ERROR: --liftover must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$delete_raw" == "TRUE" || "$delete_raw" == "FALSE" ]] || {
			echo "ERROR: --delete-raw must be TRUE or FALSE" >&2
			exit 2
		}
		[[ "$write_sig" == "TRUE" || "$write_sig" == "FALSE" ]] || {
			echo "ERROR: --write-sig must be TRUE or FALSE" >&2
			exit 2
		}
		[[ -n "$category" && "$category" != "." && "$category" != ".." && "$category" != *[!a-z0-9._-]* ]] || {
			echo "ERROR: --category must be a simple folder name such as common or rare: $category" >&2
			exit 2
		}
		if [[ -n "$fill_n" ]]; then
			awk -v n="$fill_n" 'BEGIN{exit !(n ~ /^[0-9]+([.][0-9]+)?$/ && n+0>0)}' || {
				echo "ERROR: --fill-n must be a positive number: $fill_n" >&2
				exit 2
			}
		fi
		IFS=',' read -r -a requested_steps <<<"$step"
		for requested_step in "${requested_steps[@]}"; do
			case "$requested_step" in
				format | thin | magma | liftover | cis | lead | mplot | h2 | pgs | check | dedup | add-eaf | all) ;;
				*)
					echo "ERROR: step/module must contain format|thin|magma|liftover|cis|lead|mplot|h2|pgs|check|dedup|add-eaf, or all" >&2
					exit 2
					;;
			esac
		done

		[[ -z "$raw_file_arg" || (-f "$raw_file_arg" && -s "$raw_file_arg" && -n "$gwas_arg" && "$gwas_arg" != *,*) ]] || {
			echo 'ERROR: --raw-file requires an existing file and one --gwas NAME' >&2
			exit 2
		}
		[[ -z "$n_total" || "$n_total" =~ ^[1-9][0-9]*$ ]] || {
			echo 'ERROR: --n-total must be a positive integer' >&2
			exit 2
		}
		[[ -z "$n_total" || "$hm3_mode" == FALSE ]] || {
			echo 'ERROR: --n-total currently requires --hm3 FALSE' >&2
			exit 2
		}
		case "$h2_sex" in unknown | male | female | mixed) ;; *)
			echo 'ERROR: invalid --h2-sex' >&2
			exit 2
			;;
		esac
		if has_step liftover && [[ "$liftOver" == TRUE ]]; then
			[[ "$step" == liftover || "$step" == format,liftover ]] || {
				echo 'ERROR: inconsistent liftover stage' >&2
				exit 2
			}
		fi

		if ! [[ "$jobs" =~ ^[1-9][0-9]*$ ]]; then
			echo "ERROR: --jobs must be a positive integer: $jobs" >&2
			exit 2
		fi
		if ! [[ "$pgs_threads" =~ ^[1-9][0-9]*$ ]]; then
			echo "ERROR: --pgs-threads must be a positive integer: $pgs_threads" >&2
			exit 2
		fi
		awk -v x="$plot_width" 'BEGIN{exit !(x ~ /^[0-9]*[.]?[0-9]+$/ && x+0>0)}' || {
			echo "ERROR: --plot-width must be a positive number of inches: $plot_width" >&2
			exit 2
		}
		if [[ "$plot_height" != auto ]]; then
			awk -v x="$plot_height" 'BEGIN{exit !(x ~ /^[0-9]*[.]?[0-9]+$/ && x+0>0)}' || {
				echo "ERROR: --plot-height must be auto or a positive number of inches: $plot_height" >&2
				exit 2
			}
		fi
		if ! [[ "$plot_res" =~ ^[1-9][0-9]*$ ]]; then
			echo "ERROR: --plot-res must be a positive integer: $plot_res" >&2
			exit 2
		fi
		awk -v p="$p_lead" 'BEGIN{exit !(p ~ /^[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$/ && p+0>0 && p+0<=1)}' || {
			echo "ERROR: --p-lead must be a number in (0,1]: $p_lead" >&2
			exit 2
		}
		awk -v p="$p_hm3" 'BEGIN{exit !(p ~ /^[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$/ && p+0>0 && p+0<=1)}' || {
			echo "ERROR: --p-hm3 must be a number in (0,1]: $p_hm3" >&2
			exit 2
		}
		if has_step format && [[ "$hm3_mode" == TRUE && "$thin" == TRUE ]]; then
			awk -v p="$p_hm3" 'BEGIN{exit !(p+0>=0.001)}' || {
				echo 'ERROR: --hm3 TRUE --thin TRUE requires --p-hm3 >= 1e-3 so formatting retains all thin candidates.' >&2
				exit 2
			}
		fi
		if ! [[ "$lead_window" =~ ^[1-9][0-9]*$ ]]; then
			echo "ERROR: --lead-window must be a positive integer: $lead_window" >&2
			exit 2
		fi

	}

	label_from_dir_raw() {
		local p="$1" b
		p="${p%/}"
		b=$(basename "$p")
		[[ "$b" != "raw" ]] || b=$(basename "$(dirname "$p")")
		echo "$b"
	}

	label_from_dir_clean() {
		local p="$1"
		p="${p%/}"
		basename "$(dirname "$(dirname "$(dirname "$p")")")"
	}

	gwas_format_maybe_background() {
		if [[ "$run_cmd" == "TRUE" && "$foreground" != "TRUE" ]]; then
			background_log="$dir_cmd/gwas_post.background.log"
			[[ -s "$phef" ]] || {
				echo "ERROR: missing or empty file: $phef" >&2
				exit 1
			}
			# shellcheck source=${SCRIPTS_ROOT}/0f/pheno.sh
			source "$phef"
			if declare -F phe_check_existing_tasks >/dev/null 2>&1; then
				# Only reject another run of the same module set.  Different modules use
				# separate coordinator files, generated commands, and per-module logs.
				phe_check_existing_tasks "format.sh $step"
			fi
			phe_run_background --title "background gwas_post $label/$category/$step" "$background_log" bash "$SCRIPT_PATH" "${ORIGINAL_ARGS[@]}" --foreground TRUE
			exit 0
		fi

	}

	log() { echo "[$(date '+%F %T')] $*" >&2; }
	need_file() { [[ -s "$1" ]] || {
		echo "ERROR: missing or empty file: $1" >&2
		exit 1
	}; }
	need_dir() { [[ -d "$1" ]] || {
		echo "ERROR: missing directory: $1" >&2
		exit 1
	}; }
	# Thousands of traits share these immutable input panels in one invocation.
	# Validate each path once before dispatch instead of repeating mounted-drive
	# directory scans and population-file reads for every generated command.
	declare -A gwas_clump_refs_checked=() gwas_cojo_refs_checked=() gwas_keep_files_checked=()
	need_refgen_clump() {
		[[ -z "${gwas_clump_refs_checked[$1]:-}" ]] || return 0
		need_refgen_clump_uncached "$1" || return
		gwas_clump_refs_checked["$1"]=1
	}
	need_refgen_cojo() {
		[[ -z "${gwas_cojo_refs_checked[$1]:-}" ]] || return 0
		need_refgen_cojo_uncached "$1" || return
		gwas_cojo_refs_checked["$1"]=1
	}
	need_refgen_keep() {
		[[ -z "${gwas_keep_files_checked[$1]:-}" ]] || return 0
		awk 'BEGIN{FS="[ \t]+"}{a=$1;b=$2;gsub(/\r/,"",a);gsub(/\r/,"",b);if(NF!=2||a!=b)bad=1;n++}END{exit bad||n==0?2:0}' "$1" || {
			echo "ERROR: invalid PLINK two-column keep file: $1" >&2; return 1;
		}
		gwas_keep_files_checked["$1"]=1
	}
	need_refgen_clump_uncached() {
		local d="$1"
		if [[ -f "${d}.pgen" && -f "${d}.psam" ]] &&
			[[ -f "${d}.pvar" || -f "${d}.pvar.zst" ]]; then
			return 0
		fi
		if [[ -d "$d" ]]; then
			compgen -G "$d/chr*.pgen" >/dev/null || {
				echo "ERROR: no chr*.pgen files found in refGen_clump: $d" >&2
				exit 1
			}
			{ compgen -G "$d/chr*.pvar" >/dev/null || compgen -G "$d/chr*.pvar.zst" >/dev/null; } || {
				echo "ERROR: no chr*.pvar[.zst] files found in refGen_clump: $d" >&2
				exit 1
			}
			compgen -G "$d/chr*.psam" >/dev/null || {
				echo "ERROR: no chr*.psam files found in refGen_clump: $d" >&2
				exit 1
			}
			return 0
		fi
		compgen -G "${d}chr*.pgen" >/dev/null || {
			echo "ERROR: no chr*.pgen files found in refGen_clump prefix: $d" >&2
			exit 1
		}
		{ compgen -G "${d}chr*.pvar" >/dev/null || compgen -G "${d}chr*.pvar.zst" >/dev/null; } || {
			echo "ERROR: no chr*.pvar[.zst] files found in refGen_clump prefix: $d" >&2
			exit 1
		}
		compgen -G "${d}chr*.psam" >/dev/null || {
			echo "ERROR: no chr*.psam files found in refGen_clump prefix: $d" >&2
			exit 1
		}
	}

	need_refgen_cojo_uncached() {
		local d="$1"
		if [[ -f "${d}.bed" && -f "${d}.bim" && -f "${d}.fam" ]]; then
			return 0
		fi
		if [[ -d "$d" ]]; then
			compgen -G "$d/chr*.bed" >/dev/null || {
				echo "ERROR: no chr*.bed files found in refGen_cojo: $d" >&2
				exit 1
			}
			compgen -G "$d/chr*.bim" >/dev/null || {
				echo "ERROR: no chr*.bim files found in refGen_cojo: $d" >&2
				exit 1
			}
			compgen -G "$d/chr*.fam" >/dev/null || {
				echo "ERROR: no chr*.fam files found in refGen_cojo: $d" >&2
				exit 1
			}
			return 0
		fi
		compgen -G "${d}chr*.bed" >/dev/null || {
			echo "ERROR: no chr*.bed files found in refGen_cojo prefix: $d" >&2
			exit 1
		}
		compgen -G "${d}chr*.bim" >/dev/null || {
			echo "ERROR: no chr*.bim files found in refGen_cojo prefix: $d" >&2
			exit 1
		}
		compgen -G "${d}chr*.fam" >/dev/null || {
			echo "ERROR: no chr*.fam files found in refGen_cojo prefix: $d" >&2
			exit 1
		}
	}

	need_pgs_pfiles() {
		local d="${1%/}"
		[[ -d "$d" ]] || {
			echo "ERROR: missing PGS pfile directory: $d" >&2
			exit 1
		}
		compgen -G "$d/chr*.pgen" >/dev/null || {
			echo "ERROR: no chr*.pgen files found in PGS pfile directory: $d" >&2
			exit 1
		}
		{ compgen -G "$d/chr*.pvar" >/dev/null || compgen -G "$d/chr*.pvar.zst" >/dev/null; } || {
			echo "ERROR: no chr*.pvar[.zst] files found in PGS pfile directory: $d" >&2
			exit 1
		}
		compgen -G "$d/chr*.psam" >/dev/null || {
			echo "ERROR: no chr*.psam files found in PGS pfile directory: $d" >&2
			exit 1
		}
	}

	ensure_magma_resources() {
		for ext in bed bim fam; do need_file "${magma_ref}.${ext}"; done
		if [[ -n "$gene_loc" ]]; then
			need_file "$gene_loc"
		elif [[ "$grch" == auto ]]; then
			need_file "$gene_files_root/NCBI.37.gene.loc"
			need_file "$gene_files_root/NCBI.38.gene.loc"
		else
			echo "ERROR: no MAGMA gene-location file resolved for GRCh$grch" >&2
			exit 1
		fi
		need_file "$synonyms"
	}
	q() { printf '%q' "$1"; }

	# A result is reusable only for the requested trait, phase and lead settings.
	# In particular, an autosome-only marker must not satisfy all chromosomes.
	gwas_lead_marker_matches() {
		local marker="$1" trait="$2" phase="$3" p="$4" window="$5" chromosomes="$6"
		[[ -s "$marker" ]] || return 1
		awk -F '\t' -v trait="$trait" -v phase="$phase" -v p="$p" \
			-v window="$window" -v chromosomes="$chromosomes" '
    NR==1 {header=($0=="GWAS\tPHASE\tP_LEAD\tLEAD_WINDOW\tCHRS\tSTATUS")}
    NR==2 {ok=(header && NF==6 && $1==trait && $2==phase &&
      $3==p && $4==window && $5==chromosomes &&
      ($6=="complete" || $6=="no_significant_variants" || $6=="no_reference_matched_variants" ||
       (phase=="cojo" && ($6=="no_snps_selected" || $6=="no_usable_variants_after_eaf_qc"))))}
    END {exit !(NR==2 && ok)}
  ' "$marker"
	}

	# Filter only COJO candidates; the standardized GWAS and clump/plot inputs
	# retain these rows. Do this BEFORE collapsing repeated reference IDs so a
	# more significant row with no frequency cannot displace a usable row.
	gwas_post_prepare_cojo_ma() {
		local matched="$1" ma="$2" audit="$3" tmp="${2}.tmp.$$" audit_tmp="${3}.tmp.$$" removed
		if ! awk -v FS='\t' -v OFS='\t' -v audit="$audit_tmp" '
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    BEGIN{print "STATUS","REASON","SNP","A1","A2","EAF","P" > audit}
    NR==1{next}
    !isnum($6)||$6+0<0||$6+0>1 {
      print "EXCLUDE_COJO","missing_or_invalid_EAF_after_reference_match",$1,$4,$5,$6,$9 > audit
      next
    }
    !(($1) in best) || ($9+0)<best[$1] {
      best[$1]=$9+0;line[$1]=$1 OFS $4 OFS $5 OFS $6 OFS $7 OFS $8 OFS $9 OFS $10
    }
    END{print "SNP","A1","A2","freq","b","se","p","N";for(snp in line)print line[snp]}
  ' "$matched" >"$tmp"; then
			rm -f -- "$tmp" "$audit_tmp"
			return 1
		fi
		mv -f -- "$tmp" "$ma"
		removed=$(awk 'END{print NR-1}' "$audit_tmp")
		if (( removed > 0 )); then
			mv -f -- "$audit_tmp" "$audit"
			gwas_post_log "COJO EAF QC: excluded $removed candidate rows with missing/invalid EAF; see $audit"
		else
			rm -f -- "$audit_tmp" "$audit"
		fi
	}

	# Embedded in each worker. GCTA reports an empty reference-QC intersection as
	# exit 1; retain that evidence without treating an empty chromosome as a crash.
	gwas_post_run_cojo() {
		local prefix="$1" audit="$2" rc ext empty_reason=""
		shift 2
		GCTA_COJO_HAS_MATCH=FALSE
		GCTA_COJO_NO_SNPS_SELECTED=FALSE
		mkdir -p "$(dirname "$audit")"
		rm -f -- "${audit}.tsv" "${audit}.log" "${audit}.freq.badsnps" "${audit}.badsnps"
		rm -f -- "${prefix}.freq.badsnps" "${prefix}.badsnps"
		if run_tool "$prefix" "$@"; then
			GCTA_COJO_HAS_MATCH=TRUE
			# GCTA can finish selection successfully without producing a .jma.cojo.
			# Require both the explicit empty result and normal completion; missing
			# output alone must never turn a truncated or broken run into success.
			if grep -Fxq 'No SNPs have been selected.' "${prefix}.log" &&
				grep -Eq '^Analysis finished at ' "${prefix}.log"; then
				cp -- "${prefix}.log" "${audit}.log"
				printf 'STATUS\tREASON\tSELECTED_SNPS\nEMPTY\tno_snps_selected\t0\n' >"${audit}.tsv"
				rm -f -- "${prefix}.jma.cojo" "${prefix}.cma.cojo" "${prefix}.ldr.cojo"
				GCTA_COJO_NO_SNPS_SELECTED=TRUE
				gwas_post_log "COJO completed with no SNPs selected: $prefix; evidence: ${audit}.tsv"
			elif [[ ! -s "${prefix}.jma.cojo" && ! -s "${prefix}.ldr.cojo" ]]; then
				echo "ERROR: COJO returned success without results or an explicit completed empty selection: ${prefix}.log" >&2
				return 1
			fi
			return 0
		else
			rc=$?
		fi

		# Recognize only explicit empty results from known QC stages. In a small
		# chromosome subset every candidate can be fixed in the reference, causing
		# the MAF filter to stop before GCTA even reads the summary statistics.
		if [[ "$rc" == 1 ]] &&
			grep -Fxq 'Error: none of the SNPs in the GWAS summary data can be found in the genotype data.' "${prefix}.log" &&
			grep -Fxq 'Matching the GWAS meta-analysis results to the genotype data ...' "${prefix}.log" &&
			grep -Eq '^GWAS summary statistics of [1-9][0-9]* SNPs read from ' "${prefix}.log"; then
			empty_reason=no_reference_matched_variants_after_gcta_qc
		elif [[ "$rc" == 1 ]] && awk '
    /^Genotype data for [1-9][0-9]* individuals and [1-9][0-9]* SNPs to be included from / {loaded=1}
    /^Calculating allele frequencies \.\.\.$/ {frequencies=loaded}
    $0=="Error: no SNP is retained for analysis." && frequencies &&
      previous ~ /^Filtering SNPs with MAF > [0-9.eE+-]+ \.\.\.$/ {empty=1}
    {previous=$0}
    END {exit !empty}
  ' "${prefix}.log"; then
			empty_reason=no_reference_variants_after_gcta_maf_filter
		fi
		if [[ -n "$empty_reason" ]]; then
			cp -- "${prefix}.log" "${audit}.log"
			for ext in freq.badsnps badsnps; do
				if [[ -s "${prefix}.${ext}" ]]; then cp -- "${prefix}.${ext}" "${audit}.${ext}"; fi
			done
			printf 'STATUS\tREASON\tUSABLE_SNPS\nEMPTY\t%s\t0\n' "$empty_reason" >"${audit}.tsv"
			rm -f -- "${prefix}.err" "${prefix}.jma.cojo" "${prefix}.cma.cojo" "${prefix}.ldr.cojo"
			gwas_post_log "COJO has no usable reference SNPs after GCTA QC: $prefix; evidence: ${audit}.tsv"
			return 0
		fi
		return "$rc"
	}

	write_pgs_step2_cmd() {
		local root="$dir_out/pgs" script="$dir_out/pgs/pgs.step2.cmd"
		local names_file="$1" trait
		mkdir -p "$root"
		rm -f -- "$root/pgs.step.cmd"
		{
			cat <<'PGS_STEP_HEADER'
#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
PGS_STEP_HEADER
			printf 'export DIR_RUNTIME_TMP=%q\n' "$DIR_RUNTIME_TMP"
			printf 'DEFAULT_PROJECT=%q\nDEFAULT_CATEGORY=%q\nDEFAULT_LABEL=%q\n' "$dir_out" "$category" "$label"
			# Snapshot discovery before resume filtering or deletion of names_tmp.
			# Unrelated COJO files must not expand this run's merge scope.
			printf 'SELECTED_TRAITS=(' 
			while IFS= read -r trait; do
				[[ -n "$trait" ]] || continue
				printf ' %q' "$trait"
			done < "$names_file"
			printf ' )\n'
			cat <<'PGS_STEP_BODY'
PROJECT=${1:-$DEFAULT_PROJECT}
CATEGORY=${2:-$DEFAULT_CATEGORY}
LABEL=${3:-$DEFAULT_LABEL}
BATCH_SIZE=${4:-32}
[[ "$BATCH_SIZE" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: batch size must be a positive integer: $BATCH_SIZE" >&2; exit 2; }
ROOT="$PROJECT/pgs"
OUTPUT="$ROOT/$LABEL.pgs.gz"
ALLELE_OUTPUT="$ROOT/$LABEL.ALLELE_CT.tsv"
DONE="$ROOT/$LABEL.pgs.done"
MANIFEST="$ROOT/$LABEL.pgs.files.tsv"
TMP_ROOT="$ROOT/.tmp"

mkdir -p "$ROOT" "$TMP_ROOT"
TMP_DIR=$(mktemp -d "$TMP_ROOT/merge.XXXXXX")
case "$TMP_DIR" in "$TMP_ROOT"/merge.*) ;; *) echo "ERROR: unsafe temporary directory: $TMP_DIR" >&2; exit 1;; esac
FIFO_ROOT=
declare -a ACTIVE_STREAM_DIRS=()
cleanup(){
  local d
  for d in "${ACTIVE_STREAM_DIRS[@]}"; do
    case "$d" in "${FIFO_ROOT}/"gwas-post-pgs-streams.*)
      [[ ! -d "$d" ]] || { rm -f -- "$d"/*; rmdir -- "$d" 2>/dev/null || true; }
      ;;
    esac
  done
  rm -rf -- "$TMP_DIR"
  rmdir -- "$TMP_ROOT" 2>/dev/null || true
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

for tool in awk cp find gzip head mkfifo mktemp mv paste rm rmdir sort; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: required command not found: $tool" >&2; exit 1; }
done
# Probe filesystem support before starting any background producers.
# Windows mounts may support scratch files but reject named pipes.
for candidate in "$DIR_RUNTIME_TMP" /tmp; do
  [[ -d "$candidate" ]] || continue
  probe=$(mktemp -d "${candidate}/gwas-post-pgs-streams.XXXXXX") || continue
  if mkfifo -- "$probe/probe" 2>/dev/null; then
    rm -f -- "$probe/probe"
    rmdir -- "$probe"
    FIFO_ROOT="$candidate"
    break
  fi
  rmdir -- "$probe"
done
[[ -n "$FIFO_ROOT" ]] || { echo "ERROR: no FIFO-capable temporary directory available (tried $DIR_RUNTIME_TMP and /tmp)" >&2; exit 1; }
if [[ "$FIFO_ROOT" != "$DIR_RUNTIME_TMP" ]]; then
  echo "PGS merge: $DIR_RUNTIME_TMP does not support named pipes; using $FIFO_ROOT for streams." >&2
fi
compress=(gzip -c)
if command -v pigz >/dev/null 2>&1; then compress=(pigz -c -p 4); fi

manifest_tmp="$TMP_DIR/files.tsv"
allele_tmp="$TMP_DIR/$LABEL.ALLELE_CT.tsv"
printf 'GWAS\tSTATUS\tPGS\n' > "$manifest_tmp"
printf 'trait\tALLELE_CT\n' > "$allele_tmp"
declare -a inputs=() preview=()
missing=0
empty=0
expected=0

for trait in "${SELECTED_TRAITS[@]}"; do
  trait_dir="$PROJECT/$CATEGORY/$trait"
  pgs_file="$trait_dir/pgs/$trait.pgs.gz"
  done_file="$trait_dir/pgs/$trait.pgs.done"
  err_file="$trait_dir/$trait.pgs.err"
  ((expected+=1))

  if [[ ! -s "$pgs_file" || ! -s "$done_file" || -s "$err_file" ]]; then
    printf '%s\tincomplete\t%s\n' "$trait" "$pgs_file" >> "$manifest_tmp"
    echo "ERROR: incomplete PGS for $trait: output=$pgs_file done=$done_file err=$err_file" >&2
    ((missing+=1))
    continue
  fi
  gzip -t -- "$pgs_file"
  preview=()
  mapfile -t preview < <(set +o pipefail; gzip -cd -- "$pgs_file" | head -n 2)
  expected_header=$(printf '#IID\t%s.ALLELE_CT\t%s.SCORE_SUM' "$trait" "$trait")
  [[ "${preview[0]:-}" == "$expected_header" ]] || {
    echo "ERROR: unexpected PGS header for $trait: ${preview[0]:-<empty>}" >&2
    exit 1
  }
  if [[ -z "${preview[1]:-}" ]]; then
    printf '%s\tempty_no_matched_variants\t%s\n' "$trait" "$pgs_file" >> "$manifest_tmp"
    ((empty+=1))
  else
    IFS=$'\t' read -r first_iid allele_ct first_score extra <<< "${preview[1]}"
    [[ -n "$first_iid" && "$allele_ct" =~ ^[0-9]+$ && -n "$first_score" && -z "${extra:-}" ]] || {
      echo "ERROR: invalid first PGS data row for $trait: ${preview[1]}" >&2
      exit 1
    }
    printf '%s\t%s\n' "$trait" "$allele_ct" >> "$allele_tmp"
    printf '%s\tincluded\t%s\n' "$trait" "$pgs_file" >> "$manifest_tmp"
    inputs+=("$pgs_file")
  fi
done

(( expected > 0 )) || { echo "ERROR: no GWAS selected for PGS merge" >&2; exit 1; }
if (( missing > 0 )); then
  echo "ERROR: $missing of $expected expected PGS files are incomplete; merge not written." >&2
  exit 1
fi
(( ${#inputs[@]} > 0 )) || { echo "ERROR: every completed PGS is empty; merge not written." >&2; exit 1; }

merge_trait_batch(){
  local out="$1"; shift
  local n=$# f fifo pid rc producer_rc=0 i=0
  local stream_dir
  local -a fifos=() producer_pids=()
  stream_dir=$(mktemp -d "${FIFO_ROOT}/gwas-post-pgs-streams.XXXXXX")
  case "$stream_dir" in "${FIFO_ROOT}/"gwas-post-pgs-streams.*) ;; *) echo "ERROR: unsafe stream directory: $stream_dir" >&2; return 1;; esac
  ACTIVE_STREAM_DIRS+=("$stream_dir")
  for f in "$@"; do
    fifo="$stream_dir/in.$(printf '%04d' "$i")"
    mkfifo -- "$fifo"
    fifos+=("$fifo")
    gzip -cd -- "$f" > "$fifo" &
    producer_pids+=("$!")
    ((i+=1))
  done
  set +e
  paste "${fifos[@]}" | awk -v FS='\t' -v OFS='\t' -v n="$n" '
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?$/}
    {
      expected=3*n
      if(NF!=expected){print "ERROR: batch field count mismatch at row " NR ": expected " expected ", got " NF > "/dev/stderr";exit 2}
      if(NR==1){
        printf "eid"
        for(i=0;i<n;i++){
          base=3*i
          if($(base+1)!="#IID" || $(base+3)!~ /[.]SCORE_SUM$/){print "ERROR: invalid PGS header in batch input " i+1 > "/dev/stderr";exit 2}
          printf "%s%s",OFS,$(base+3)
        }
        printf "\n"
        next
      }
      eid=$1
      printf "%s",eid
      for(i=0;i<n;i++){
        base=3*i
        if($(base+1)!=eid){print "ERROR: IID mismatch in batch at row " NR ", input " i+1 > "/dev/stderr";exit 2}
        score=$(base+3)
        if(!isnum(score)){print "ERROR: non-numeric SCORE_SUM in batch at row " NR ", input " i+1 ": " score > "/dev/stderr";exit 2}
        # Preserve the native SCORE_SUM exactly; never quantize weak PGSs.
        printf "%s%s",OFS,score
      }
      printf "\n"
    }
  ' | "${compress[@]}" > "$out"
  rc=$?
  for pid in "${producer_pids[@]}"; do wait "$pid" || producer_rc=1; done
  set -e
  rm -f -- "${fifos[@]}"
  rmdir -- "$stream_dir"
  (( rc == 0 && producer_rc == 0 )) || return 1
  gzip -t -- "$out"
}

declare -a chunks=() chunk_counts=() batch=()
chunk_index=0
for f in "${inputs[@]}"; do
  batch+=("$f")
  if (( ${#batch[@]} == BATCH_SIZE )); then
    chunk="$TMP_DIR/chunk.$(printf '%04d' "$chunk_index").gz"
    merge_trait_batch "$chunk" "${batch[@]}"
    chunks+=("$chunk"); chunk_counts+=("${#batch[@]}")
    batch=(); ((chunk_index+=1))
  fi
done
if (( ${#batch[@]} > 0 )); then
  chunk="$TMP_DIR/chunk.$(printf '%04d' "$chunk_index").gz"
  merge_trait_batch "$chunk" "${batch[@]}"
  chunks+=("$chunk"); chunk_counts+=("${#batch[@]}")
fi

final_tmp="$TMP_DIR/$LABEL.pgs.gz"
if (( ${#chunks[@]} == 1 )); then
  cp -- "${chunks[0]}" "$final_tmp"
else
  stream_dir=$(mktemp -d "${FIFO_ROOT}/gwas-post-pgs-streams.XXXXXX")
  case "$stream_dir" in "${FIFO_ROOT}/"gwas-post-pgs-streams.*) ;; *) echo "ERROR: unsafe stream directory: $stream_dir" >&2; exit 1;; esac
  ACTIVE_STREAM_DIRS+=("$stream_dir")
  fifos=(); producer_pids=(); i=0; producer_rc=0
  for f in "${chunks[@]}"; do
    fifo="$stream_dir/in.$(printf '%04d' "$i")"
    mkfifo -- "$fifo"
    fifos+=("$fifo")
    gzip -cd -- "$f" > "$fifo" &
    producer_pids+=("$!")
    ((i+=1))
  done
  counts=$(IFS=,; echo "${chunk_counts[*]}")
  set +e
  paste "${fifos[@]}" | awk -v FS='\t' -v OFS='\t' -v counts="$counts" '
    BEGIN{nchunk=split(counts,n,","); expected=0; for(j=1;j<=nchunk;j++)expected+=1+n[j]}
    {
      if(NF!=expected){print "ERROR: final field count mismatch at row " NR ": expected " expected ", got " NF > "/dev/stderr";exit 2}
      eid=$1; pos=1
      printf "%s",eid
      for(j=1;j<=nchunk;j++){
        if($(pos)!=eid){print "ERROR: IID mismatch between chunks at row " NR ", chunk " j > "/dev/stderr";exit 2}
        for(k=1;k<=n[j];k++)printf "%s%s",OFS,$(pos+k)
        pos+=1+n[j]
      }
      printf "\n"
    }
  ' | "${compress[@]}" > "$final_tmp"
  rc=$?
  for pid in "${producer_pids[@]}"; do wait "$pid" || producer_rc=1; done
  set -e
  rm -f -- "${fifos[@]}"
  rmdir -- "$stream_dir"
  (( rc == 0 && producer_rc == 0 )) || { echo "ERROR: final PGS merge pipeline failed" >&2; exit 1; }
fi
gzip -t -- "$final_tmp"
mv -f -- "$final_tmp" "$OUTPUT"
mv -f -- "$allele_tmp" "$ALLELE_OUTPUT"
mv -f -- "$manifest_tmp" "$MANIFEST"
done_tmp="$TMP_DIR/$LABEL.pgs.done"
printf 'LABEL\tSTATUS\tEXPECTED\tINCLUDED\tEMPTY\tTIME\n%s\tcomplete\t%s\t%s\t%s\t%s\n' \
  "$LABEL" "$expected" "${#inputs[@]}" "$empty" "$(date '+%F %T')" > "$done_tmp"
mv -f -- "$done_tmp" "$DONE"
echo "PGS merge done: $OUTPUT; allele counts: $ALLELE_OUTPUT (expected=$expected included=${#inputs[@]} empty=$empty)"
PGS_STEP_BODY
		} >"$script"
		# This merge command is invoked with bash, including on mounted drives.
		log "Wrote $label PGS merge command: $script"
	}

	# A tabix sidecar makes completion checks O(1). Legacy gzip files retain the
	# full integrity fallback until the one-time migration creates their index.
	gzip_ok() {
		local file="$1"
		[[ -s "$file" ]] || return 1
		if { [[ -s "${file}.tbi" ]] || [[ -s "${file}.csi" ]]; } && command -v tabix >/dev/null 2>&1; then
			tabix -l "$file" >/dev/null 2>&1
		else
			gzip -t "$file" >/dev/null 2>&1
		fi
	}

	cis_output_complete() {
		local file="$1" index=""
		[[ -s "$file" ]] || return 1
		[[ -s "${file}.tbi" ]] && index="${file}.tbi"
		[[ -z "$index" && -s "${file}.csi" ]] && index="${file}.csi"
		[[ -n "$index" && ! "$file" -nt "$index" ]] || return 1
		tabix -l "$file" >/dev/null 2>&1
	}

	magma_output_complete() {
		local magma_dir="$1" magma_prefix="$2"
		[[ -s "$magma_dir/magma.done" && -s "$magma_prefix.genes.out" && -s "$magma_prefix.genes.raw" &&
			-s "${magma_dir%/*}/qc/$(basename "$magma_prefix").magma.chromosomes.log" ]]
	}

	mplot_output_complete() {
		local png="$1" final="$2" genes="$3" meta="$4" expected_grch="$5" flag="$6" aggregate="$7" sig="$8" cojo="$9"
		local signal_input=none thin_output="${final%.gz}.thin.gz"
		if [[ "${thin:-FALSE}" == TRUE ]]; then
			if gwas_thin_plot_only "$step"; then
				gwas_thin_plot_ready "$final" "$thin_output" || return 1
			else
				gwas_thin_complete "$final" "$thin_output" "$expected_grch" "$thin_chr_max" "$hm3_file" "${hm3_pos//\{grch\}/$expected_grch}" "$thin_r" "$phe_r" "$meta" || return 1
			fi
			[[ "$png" -nt "$thin_output" ]] || return 1
		fi
		[[ -z "$add_signal" ]] || signal_input="$add_signal"
		[[ -s "$png" && -s "$meta" && -s "$flag" && -s "$aggregate" && "$png" -nt "$final" ]] || return 1
		awk -F '\t' -v panel="$add_panel" -v grch="$expected_grch" -v signal="$signal_input" \
			-v match_col="$signal_match_col" -v match_value="$signal_match_value" \
			-v locus_pos="$signal_locus_pos" -v display_col="$signal_display_col" -v write_sig="$write_sig" \
			-v thin="${thin:-FALSE}" -v cap="${thin_chr_max:-10000}" \
			-v prot_names="${prot_names:-}" -v prot_sha="${prot_names_sha256:-}" -v prot_cohort="${prot_cohort:-}" \
			-v plot_width="$plot_width" -v plot_height="$plot_height" -v plot_res="$plot_res" '
    $1=="plot_method"&&$2=="self"{m=1}
    $1=="add_panel"&&$2==panel{p=1}
    $1=="grch"&&$2==grch{g=1}
    $1=="magma_threshold"&&$2+0==2.5e-6{t=1}
    $1=="mplot_style"&&$2==10{s=1}
    $1=="prot_names"&&$2==prot_names{pn=1}
    $1=="prot_names_sha256"&&$2==prot_sha{ps=1}
    $1=="prot_cohort"&&$2==prot_cohort{pc=1}
    $1=="thin_mode"&&$2==thin{tn=1}
    $1=="thin_chr_max"&&$2==cap{tc=1}
    $1=="plot_width"&&$2+0==plot_width+0{x=1}
    $1=="plot_height"&&$2==plot_height{y=1}
    $1=="plot_res"&&$2+0==plot_res+0{r=1}
    $1=="write_sig"&&$2==write_sig{w=1}
    $1=="signal_input"&&$2==signal{a=1}
    $1=="signal_match_col"&&$2==match_col{b=1}
    $1=="signal_match_value"&&$2==match_value{c=1}
    $1=="signal_locus_pos"&&$2==locus_pos{d=1}
    $1=="signal_display_col"&&$2==display_col{e=1}
    END{exit !(m&&p&&g&&t&&s&&x&&y&&r&&w&&a&&b&&c&&d&&e&&tn&&(thin!="TRUE"||tc)&&pn&&ps&&pc)}' "$meta" || return 1
		if [[ "$add_panel" == magma ]]; then
			[[ -s "$genes" && "$png" -nt "$genes" ]] || return 1
		fi
		if [[ -n "$add_signal" ]]; then [[ -s "$add_signal" && "$png" -nt "$add_signal" ]] || return 1; fi
		if [[ "$write_sig" == TRUE ]]; then
			[[ -s "$sig" && "$sig" -nt "$final" ]] || return 1
			[[ ! -s "$cojo" || "$sig" -nt "$cojo" ]] || return 1
			[[ "$add_panel" != magma || "$sig" -nt "$genes" ]] || return 1
		fi
	}

	pgs_output_complete() {
		local output="$1" done_file="$2"
		[[ -s "$output" && -s "$done_file" ]]
	}

	prune_pgs_dir() {
		local d="$1" gwas="$2" f keep_logs=FALSE meta="$1/$2.pgs.meta.tsv"
		[[ -d "$d" ]] || return 0
		if [[ -s "$meta" ]] && awk -F '\t' '$1=="matched_variants"&&$2=="none"{found=1} END{exit !found}' "$meta"; then
			keep_logs=TRUE
		fi
		for f in "$d/${gwas}.chr"*; do
			[[ -f "$f" ]] || continue
			if [[ "$keep_logs" == TRUE && "$f" == *.log ]]; then continue; fi
			rm -f -- "$f"
		done
	}

	prune_magma_dir() {
		local d="$1"
		[[ -d "$d" ]] || return 0
		find "$d" -mindepth 1 -maxdepth 1 -type f \
			! -name '*.genes.out' ! -name '*.genes.raw' ! -name '*.log' \
			! -name 'magma.meta.tsv' ! -name 'magma.done' -delete
	}

	cleanup_failed_output_dirs() {
		[[ "$step" == "all" ]] || return 0
		log "Automatic failed-folder deletion is disabled for the category-first layout."
	}

	# Strip common GWAS file extensions without destroying phenotype names containing dots.
	gwas_name_from_file() {
		local b
		b=$(basename "$1")
		b=${b%.gz}
		b=${b%.bgz}
		b=${b%.tsv}
		b=${b%.txt}
		b=${b%.sumstats}
		b=${b%.assoc}
		echo "$b"
	}

	list_raw_files() {
		[[ -d "$dir_raw" ]] || return 0
		# Bash globbing is more reliable than find on /mnt/* (DrvFS) immediately
		# after a Windows-side download/rename becomes visible to WSL.
		(
			shopt -s nullglob
			local f
			find "$dir_raw" -mindepth 4 -maxdepth 4 -type f -path "*/$category/*/raw/*" \
				\( -name '*.gz' -o -name '*.bgz' -o -name '*.tsv' -o -name '*.txt' -o -name '*.sumstats' -o -name '*.assoc' \) \
				-size +0c 2>/dev/null
			for f in "$dir_raw"/*.gz "$dir_raw"/*.bgz "$dir_raw"/*.tsv "$dir_raw"/*.txt "$dir_raw"/*.sumstats "$dir_raw"/*.assoc; do
				[[ -f "$f" && -s "$f" && "$f" != *.aria2 ]] && printf '%s\n' "$f"
			done
		) | while IFS= read -r f; do
			# CKB keeps decryption audit reports beside raw GWAS files. Exclude
			# those reports in both layouts while retaining genuine TSV inputs.
			case "${f##*/}" in
				decryption_report_*.tsv|decryption_report_*.tsv.gz|decryption_report_*.tsv.bgz) continue ;;
			esac
			printf '%s\n' "$f"
		done | sort -u -V
	}

	list_names_from_dir() {
		local d="$1"
		[[ -d "$d" ]] || return 0
		find "$d" -type f \( -name '*.gz' -o -name '*.bgz' \) \
			! -name '*.small.gz' ! -name '*.hm3.gz' ! -name '*.thin.gz' ! -name '*.cis.gz' ! -name '*.sig.tsv.gz' ! -name '*.lead.tsv.gz' \
			-size +0c 2>/dev/null |
			while read -r f; do
				[[ "$(basename "$(dirname "$f")")" == "gwas" ]] || continue
				gwas_name_from_file "$f"
			done | sort -u -V
	}

	list_liftover_names() {
		[[ -d "$dir_clean" ]] || return 0
		find "$dir_clean" -type f \( -name '*.hm3.gz' -o -name '*.small.gz' -o -name '*.source.grch37.gz' \) -size +0c 2>/dev/null |
			while read -r f; do
				[[ "$(basename "$(dirname "$f")")" == "gwas" || "$(basename "$(dirname "$f")")" == qc ]] || continue
				b=$(basename "$f")
				b=${b%.gz}
				b=${b%.hm3}
				b=${b%.small}
				b=${b%.source.grch37}
				echo "$b"
			done | sort -u -V
	}

	list_pgs_names() {
		[[ -d "$dir_clean" ]] || return 0
		find "$dir_clean" -type f -name '*.jma.cojo' -size +0c 2>/dev/null |
			while read -r f; do
				[[ "$(basename "$(dirname "$f")")" == "gwas" ]] || continue
				b=$(basename "$f")
				echo "${b%.jma.cojo}"
			done | sort -u -V
	}

	raw_file_for_name() {
		local g="$1" f
		for f in \
			"$dir_out/$category/$g/raw/$g.gz" "$dir_out/$category/$g/raw/$g.bgz" \
			"$dir_out/$category/$g/raw/$g.tsv.gz" "$dir_out/$category/$g/raw/$g.txt.gz" \
			"$dir_raw/$g.gz" "$dir_raw/$g.bgz" "$dir_raw/$g.tsv.gz" "$dir_raw/$g.txt.gz" \
			"$dir_raw/$g.sumstats.gz" "$dir_raw/$g.assoc.gz" "$dir_raw/$g.tsv" "$dir_raw/$g.txt" \
			"$dir_raw/$g.sumstats" "$dir_raw/$g.assoc" "$dir_raw/$g"; do
			[[ -s "$f" ]] && {
				echo "$f"
				return 0
			}
		done
		list_raw_files | while read -r f; do [[ "$(gwas_name_from_file "$f")" == "$g" ]] && {
			echo "$f"
			break
		}; done
	}

	collect_gwas_names() {
		if [[ -n "$gwas_arg" ]]; then
			tr ',' '\n' <<<"$gwas_arg" | sed '/^[[:space:]]*$/d' | sort -u -V
		elif has_step format; then
			# Extract names in one process rather than spawning basename once per
			# trait before the batch completion check (thousands of WSL processes).
			list_raw_files | awk -F / '{
				n=$NF; sub(/\.gz$/, "", n); sub(/\.bgz$/, "", n)
				sub(/\.tsv$/, "", n); sub(/\.txt$/, "", n)
				sub(/\.sumstats$/, "", n); sub(/\.assoc$/, "", n)
				print n
			}' | sort -u -V
		elif [[ "$step" == "liftover" ]]; then
			list_liftover_names
		elif [[ "$step" == "pgs" ]]; then
			list_pgs_names
		else
			list_names_from_dir "$dir_clean"
		fi
	}

	run_cmds() {
		local list="$1" n rc=0 base joblog
		[[ -s "$list" ]] || {
			log "No command files in $list"
			return 0
		}
		n=$(wc -l <"$list" | tr -d ' ')

		log "Running $n command files locally (jobs=$jobs); per-GWAS logs: $dir_log/$category/<GWAS>/<GWAS>.$step_key.log"
		run_one_cmd() {
			local cmd="$1" base log_dir log_file err_file tool_err rc
			[[ -s "$cmd" ]] || return 0
			base=$(basename "$cmd" .cmd)
			log_dir="$dir_log/$category/$base"
			log_file="$log_dir/$base.$step_key.log"
			err_file="$log_dir/$base.$step_key.err"
			mkdir -p "$log_dir"
			echo "[$(date '+%F %T')] START [$step_key] $base" >&2
			rm -f "$err_file"
			if bash "$cmd" >"$log_file" 2>&1; then
				echo "[$(date '+%F %T')] DONE  [$step_key] $base" >&2
			else
				rc=$?
				{
					echo "ERROR: [$step_key] $base failed with exit=$rc"
					echo "ERROR: log=$log_file"
					while IFS= read -r tool_err; do
						[[ -s "$tool_err" ]] || continue
						echo "ERROR: detail=$tool_err"
						grep -Ei 'error|failed|invalid' "$tool_err" || true
					done < <(find "$log_dir" -mindepth 2 -type f -name '*.err' -size +0c 2>/dev/null | sort -V)
				} >"$err_file"
				echo "[$(date '+%F %T')] FAIL  [$step_key] $base exit=$rc log=$err_file" >&2
				return "$rc"
			fi
		}
		export -f run_one_cmd
		export dir_log
		export category
		export step_key
		if command -v parallel >/dev/null 2>&1; then
			joblog=$(mktemp "$list.joblog.XXXXXXXX") || return 1
			log "Parallel job log: $joblog"
			parallel --line-buffer -j "$jobs" --joblog "$joblog" run_one_cmd {} :::: "$list" || rc=$?
			if [[ "$rc" -ne 0 ]]; then
				log "ERROR: [$step_key] one or more command files failed. First failed jobs from $joblog:"
				awk -F '\t' 'NR>1 && $7 != 0 {print "  exit="$7" cmd="$9; n++; if(n>=10) exit}' "$joblog" >&2 || true
				return "$rc"
			fi
		else
			xargs -I{} -P "$jobs" bash -c 'run_one_cmd "$1"' _ {} <"$list" || rc=$?
			return "$rc"
		fi
	}

	gwas_format_check_resources() {
		need_file "$phef"
		need_file "$perf_f"
		command -v bgzip >/dev/null 2>&1 || {
			echo "ERROR: bgzip not found; install htslib" >&2
			exit 1
		}
		command -v tabix >/dev/null 2>&1 || {
			echo "ERROR: tabix not found; install htslib" >&2
			exit 1
		}
		if wants_magma; then
			ensure_magma_resources
			command -v magma >/dev/null 2>&1 || {
				echo "ERROR: magma not found in PATH ($PATH)" >&2
				exit 1
			}
		fi
		if has_step pgs; then
			command -v plink2 >/dev/null 2>&1 || {
				echo "ERROR: plink2 not found in PATH ($PATH)" >&2
				exit 1
			}
		fi
		if [[ "$step" == "all" ]]; then
			cleanup_failed_output_dirs
		fi
		if has_step mplot; then
			need_file "$mplot_r"
			need_file "$plot_f"
			[[ -z "$add_signal" ]] || need_file "$add_signal"
		fi
		if [[ "$thin" == TRUE ]] && { has_step format || has_step thin || has_step mplot || has_step liftover; }; then
			need_file "$thin_r"
			need_file "$phe_r"
			need_file "$hm3_file"
			command -v Rscript >/dev/null 2>&1 || {
				echo "ERROR: Rscript is required for --thin TRUE" >&2
				exit 1
			}
		fi
		if { has_step format && [[ "$hm3_mode" == "TRUE" ]]; } || has_step mplot; then
			need_file "$hm3_file"
		fi
		if [[ "$liftOver" == "TRUE" ]] && has_step liftover; then
			need_file "$chain"
		fi
		if has_step cis && [[ -z "$cis_bed" ]]; then
			echo "ERROR: --cis-bed is required for the cis module" >&2
			exit 2
		fi
		if [[ -n "$cis_bed" ]] && has_step cis; then
			need_file "$cis_bed"
		fi
		if has_step mplot; then
			# Create project-level plot destinations before the potentially long
			# per-GWAS command-generation pass, so background progress is visible at once.
			mkdir -p "$dir_out/mplot" "$project_work/$category/mplot/flag"
			[[ -z "$prot_names" ]] || need_file "$prot_names"
			if [[ -n "$mh_plot_bed" ]]; then
				need_file "$mh_plot_bed"
			else
				need_file "$gene_files_root/glist.37.bed"
				need_file "$gene_files_root/glist.38.bed"
			fi
		fi
		if { has_step lead || wants_magma; } && [[ "$grch" != auto ]]; then
			need_refgen_clump "$refGen_clump"
		fi

	}


	# 馃毄 Worker command generation
	# Sourced by format.sh: build one self-contained worker command per GWAS.
	# Uses entry-point configuration and the helpers in format.f.sh.
	# Keep the worker heredoc literal/escaped as written: expansion happens at plan time.

	write_gwas_cmd() {
		local gwas="$1" raw trait_dir gwas_dir source_gwas final cmd awk_snp cis_out qc_prefix clump_dir cojo_dir merged_prefix clump_done cojo_done mh_png mh_meta mh_flag mh_sig mplot_flag_file magma_dir magma_prefix clump_kb
		local gwas_fill_n="${sample_sizes[$1]:-$fill_n}"
		local refGen_pop="$refGen_pop" cojo_from_pfile=FALSE
		if has_step lead; then
			refGen_pop=$(lead_population "$gwas" "$refGen_pop") || return 2
		elif [[ $refGen_pop == AUTO ]]; then
			refGen_pop=EUR
		fi
		if [[ -z "$gwas_fill_n" && -n "${GWAS_H2_SAMPLE_SIZES:-}" ]]; then
			gwas_fill_n=$(python3 -c 'import json,os,sys; n=json.loads(os.environ["GWAS_H2_SAMPLE_SIZES"]).get(sys.argv[1]); print(format(n,".15g") if n is not None else "")' "$gwas")
		fi
		local pgs_dir pgs_score_file pgs_output pgs_done pgs_meta gwas_pgs_pfile_dir
		local gwas_grch gwas_grch_cache gwas_refGen_clump gwas_refGen_cojo gwas_refGen_id_dir gwas_refGen_keep gwas_gene_loc gwas_mh_plot_bed gwas_hm3_pos detection_input cached_grch rc
		raw=""
		# Only formatting consumes the raw GWAS.  Downstream-only steps use files in
		# the trait's gwas directory, so resolving raw here would rescan the entire
		# project once per trait when no matching raw file exists.
		if has_step format; then
			if [[ -n "$raw_file_arg" ]]; then raw="$raw_file_arg"; else raw=$(raw_file_for_name "$gwas" || true); fi
		fi
		if [[ -n "$dir_clean_arg" ]]; then
			gwas_dir="$dir_clean"
			trait_dir=$(dirname "$gwas_dir")
		else
			trait_dir="$dir_out/$category/$gwas"
			gwas_dir="$trait_dir/gwas"
		fi
		final="$gwas_dir/$gwas.gz"
		gwas_require_canonical_name "$gwas" "$gwas_dir" || return 2
		if [[ $delete_raw == TRUE && -n $raw && -f $raw ]]; then
			delete_sources+=("$raw")
			delete_targets+=("$final")
			delete_stamps+=("$(stat -Lc '%d:%i:%s:%y' -- "$raw")")
		fi
		if [[ "$liftOver" == "TRUE" ]]; then
			if [[ "$hm3_mode" == FALSE ]]; then source_gwas="$trait_dir/qc/$gwas.source.grch37.gz"; else source_gwas="$gwas_dir/$gwas.hm3.gz"; fi
		else
			source_gwas="$final"
		fi
		# Existing liftOver inputs may still have the old suffix.
		if [[ "$liftOver" == TRUE && "$hm3_mode" == TRUE && ! -s "$source_gwas" ]] &&
			! has_step format && [[ -s "$gwas_dir/$gwas.small.gz" ]]; then
			source_gwas="$gwas_dir/$gwas.small.gz"
		fi
		local external_lift_input=FALSE
		if [[ $step == liftover && -n $raw_file_arg$dir_raw_arg ]]; then
			external_lift_input=TRUE
			source_gwas=$raw_file_arg
			if [[ -z $source_gwas ]]; then
				# A trait directory selects the nested layout, even if its primary
				# file is missing. Do not silently switch to another copy.
				if [[ -d $dir_raw_arg/$gwas ]]; then
					gwas_require_canonical_name "$gwas" "$dir_raw_arg/$gwas/gwas" || return 2
					source_gwas="$dir_raw_arg/$gwas/gwas/$gwas.gz"
					if [[ -e $dir_raw_arg/$gwas.gz ]]; then
						echo "ERROR: ambiguous input for $gwas in $dir_raw_arg. Select one --raw-file." >&2
						return 2
					fi
				else
					source_gwas="$dir_raw_arg/$gwas.gz"
				fi
			fi
			need_file "$source_gwas"
			if [[ $source_gwas -ef $final || $(realpath -m -- "$source_gwas") == "$(realpath -m -- "$final")" ]]; then
				echo "Use a separate output directory for liftOver: $source_gwas" >&2
				return 2
			fi
		fi
		awk_snp="$gwas_dir/$gwas.awk.snp"
		cis_out="$gwas_dir/$gwas.cis.gz"
		qc_prefix="$trait_dir/qc/$gwas"
		gwas_grch_cache="${qc_prefix}.grch"
		clump_dir="$gwas_dir/clump"
		cojo_dir="$gwas_dir/cojo"
		merged_prefix="$gwas_dir/$gwas"
		clump_done="$gwas_dir/$gwas.clump.done"
		cojo_done="$gwas_dir/$gwas.cojo.done"
		mh_png="$dir_out/mplot/$gwas.png"
		mh_meta="$project_work/$category/mplot/$gwas.state"
		mh_flag="$project_work/$category/mplot/flag/$gwas.tsv"
		mh_sig="$dir_out/mplot/$gwas.sig.txt"
		mplot_flag_file="$dir_out/mplot/0flag.tsv"
		pgs_dir="$trait_dir/pgs"
		pgs_score_file="${merged_prefix}.jma.cojo"
		pgs_output="$pgs_dir/$gwas.pgs.gz"
		pgs_done="$pgs_dir/$gwas.pgs.done"
		pgs_meta="$pgs_dir/$gwas.pgs.meta.tsv"
		if [[ -n "$dir_magma" ]]; then magma_dir="$dir_magma"; else magma_dir="$trait_dir/magma"; fi
		magma_prefix="$magma_dir/$gwas"
		clump_kb=$(((lead_window + 999) / 1000))
		cmd="$dir_cmd/$gwas.cmd"
		mkdir -p "$gwas_dir" "$trait_dir/qc" "$(dirname "$mh_meta")"

		# Keep the standalone PGS fast path intentionally minimal: the two non-empty
		# result/marker files alone define completion.  Skip build detection, pfile
		# validation, gzip tests, metadata reads, and timestamp comparisons.
		if [[ "$replace" != "TRUE" && "$step" == pgs ]] &&
			pgs_output_complete "$pgs_output" "$pgs_done"; then
			prune_pgs_dir "$pgs_dir" "$gwas"
			log "SKIP completed PGS: $gwas"
			rm -f "$cmd"
			return 0
		fi

		# Lead reuse is validated in the worker against current input/reference receipts.
		# Standalone thin does not need source indexing or any plotting setup.
		# Resolve builds in workers so an uncached input cannot serialize planning.
		if [[ "$step" == thin ]]; then
			cat >"$cmd" <<THIN_CMD
#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
export GWAS_DATA_ROOT=$(q "$GWAS_DATA_ROOT") GWAS_FILES_ROOT=$(q "$GWAS_FILES_ROOT")
export GWAS_SOFTWARE_ROOT=$(q "$GWAS_SOFTWARE_ROOT")
export CHECK_GRCH_SNP_LIST=$(q "$CHECK_GRCH_SNP_LIST")
export GWAS_TOOL_THREADS=$(q "$GWAS_TOOL_THREADS") GWAS_PLINK_MEMORY_MB=$(q "$GWAS_PLINK_MEMORY_MB")
export PGS_PLINK_MEMORY_MB=$(q "$PGS_PLINK_MEMORY_MB")
FINAL=$(q "$final")
THIN_OUT=$(q "${final%.gz}.thin.gz")
GRCH=$(q "$grch")
GRCH_CACHE=$(q "$gwas_grch_cache")
HM3=$(q "$hm3_file")
HM3_POS_TEMPLATE=$(q "$hm3_pos")
THIN_R=$(q "$thin_r")
PHE_R=$(q "$phe_r")
THIN_CHR_MAX=$(q "$thin_chr_max")
THIN_MODE=$(q "$thin")
REPLACE=$(q "$replace")
MH_META=$(q "$mh_meta")
DO_STEP=thin
source $(q "$phef")
source $(q "$perf_f") --worker
gwas_post_log(){ printf '[thin] %s\n' "\$*" >&2; }
[[ "\$THIN_MODE" == TRUE ]] || exit 0
[[ -s "\$FINAL" ]] || { echo "ERROR: missing GWAS: \$FINAL" >&2; exit 1; }
if [[ "\$GRCH" == auto ]]; then
  cached=""
  if [[ -s "\$GRCH_CACHE" && "\$GRCH_CACHE" -nt "\$FINAL" ]]; then
    cached=\$(awk 'NR==1 && (\$1==37 || \$1==38){print \$1}' "\$GRCH_CACHE")
  fi
  if [[ -n "\$cached" ]]; then
    GRCH="\$cached"
  else
    check_GRCH "\$FINAL" >&2
    GRCH="\$CHECK_GRCH_RESULT"
    printf '%s\n' "\$GRCH" > "\$GRCH_CACHE.tmp.\$\$"
    mv -f "\$GRCH_CACHE.tmp.\$\$" "\$GRCH_CACHE"
  fi
fi
HM3_POS=\${HM3_POS_TEMPLATE//\{grch\}/\$GRCH}
gwas_post_thin
THIN_CMD
			# Workers run via bash; do not require chmod on mounted project drives.
			printf '%s\n' "$cmd"
			return 0
		fi

		gwas_grch="$grch"
		if [[ "$gwas_grch" == auto && -n "${sample_builds[$gwas]:-}" ]]; then
			gwas_grch="${sample_builds[$gwas]}"
			log "Use sample-info GRCh$gwas_grch: $gwas"
		fi
		# With no fixed build (omitted or --grch auto), resolve every GWAS independently
		# from the 39 sentinel rsIDs.  Use RAW before format, SMALL before a standalone
		# liftOver, and the standardized FINAL for downstream-only requests.
		if [[ "$gwas_grch" == auto ]]; then
			if has_step format; then
				detection_input="$raw"
				[[ -s "$detection_input" ]] || {
					echo "ERROR: missing raw GWAS for GRCh detection: $gwas" >&2
					exit 1
				}
			elif [[ "$step" == liftover ]]; then
				detection_input="$source_gwas"
				[[ -s "$detection_input" ]] || {
					echo "ERROR: missing source GWAS for GRCh detection: $gwas" >&2
					exit 1
				}
			else
				detection_input="$final"
				[[ -s "$detection_input" ]] || {
					echo "ERROR: missing standardized GWAS for GRCh detection: $gwas" >&2
					exit 1
				}
			fi
			cached_grch=""
			# A previous lifted result's .grch is not evidence about the original raw file.
			if [[ "$liftOver" != TRUE && "$add_ref_allele" != TRUE && "$fill_eaf" != TRUE && -s "$gwas_grch_cache" && "$gwas_grch_cache" -nt "$detection_input" ]]; then
				cached_grch=$(awk 'NR==1 && ($1==37 || $1==38){print $1}' "$gwas_grch_cache")
			fi
			if [[ -n "$cached_grch" ]]; then
				gwas_grch="$cached_grch"
				log "Reuse cached GRCh$gwas_grch: $gwas"
			elif check_GRCH "$detection_input" >&2; then
				gwas_grch="$CHECK_GRCH_RESULT"
				printf '%s\n' "$gwas_grch" >"${gwas_grch_cache}.tmp.$$"
				mv -f "${gwas_grch_cache}.tmp.$$" "$gwas_grch_cache"
			else
				rc=$?
				echo "ERROR: automatic GRCh detection failed for $gwas; the input must contain usable rsIDs from ${CHECK_GRCH_SNP_LIST:-$dir0/ygb/common/snp.lst}, or specify --grch 37/38." >&2
				return "$rc"
			fi
		fi
		local ref_build=$gwas_grch ref_fasta="" ref_source=""
		if [[ "$liftOver" == TRUE ]]; then ref_build=38; fi
		if [[ "$fill_eaf" == TRUE ]]; then
			if has_step format && [[ -f "$raw" && ( "$raw" -ef "$final" || "$raw" -ef "$source_gwas" ) ]]; then
				echo "ERROR: choose separate input and output paths for $gwas" >&2; return 2
			fi
			REF_BUILD="$ref_build" RAF_ROOT="$raf_root" EAF_SOURCE="$eaf_source" GNOMAD_AF="$gnomad_af" \
				EAF_MAX_DIFF="$eaf_max_diff" EAF_MIN_MARGIN="$eaf_min_margin" \
				python3 "${perf_f%/*}/frequency.py" check || return 1
		fi
		if [[ "$add_ref_allele" == TRUE ]]; then
			if [[ "$liftOver" == TRUE ]]; then
				ref_build=38
				ref_source="${IMP_FASTA37:-$GWAS_DATA_ROOT/gen/1hgp/37/fasta/GRCH37.fasta.gz}"
			fi
			case "$ref_build" in
				37) ref_fasta="${IMP_FASTA37:-$GWAS_DATA_ROOT/gen/1hgp/37/fasta/GRCH37.fasta.gz}" ;;
				38) ref_fasta="${IMP_FASTA38:-$GWAS_DATA_ROOT/gen/1hgp/38/fasta/GRCH38.fasta.gz}" ;;
				*) echo "ERROR: no final GRCh build for $gwas" >&2; return 2 ;;
			esac
			ref_fasta="${ref_fasta_arg:-$ref_fasta}"
			if has_step format && [[ -f "$raw" && ( "$raw" -ef "$final" || "$raw" -ef "$source_gwas" ) ]]; then
				echo "ERROR: separate raw and formatted GWAS files. Choose a distinct --dir-out." >&2
				return 2
			fi
			local fa
			for fa in "$ref_fasta" "$ref_source"; do
				[[ -n "$fa" ]] || continue
				if [[ ! -s "$fa" || ! -s "$fa.fai" || ( "$fa" =~ \.(gz|bgz|bgzf)$ && ! -s "$fa.gzi" ) ]]; then
					echo "ERROR: need indexed FASTA $fa (.fai, plus .gzi for BGZF). Run samtools faidx on the login node." >&2
					return 2
				fi
			done
		fi
		gwas_hm3_pos=${hm3_pos//\{grch\}/$gwas_grch}
		gwas_pgs_pfile_dir="${pgs_pfile_dir:-$GWAS_DATA_ROOT/gen/ygb/${gwas_grch}/imp}"
		if has_step pgs; then
			need_pgs_pfiles "$gwas_pgs_pfile_dir"
		fi
		gwas_gene_loc="$gene_loc"
		if [[ -z "$gwas_gene_loc" ]]; then
			[[ "$gwas_grch" == 37 ]] && gwas_gene_loc="$gene_files_root/NCBI.37.gene.loc" || gwas_gene_loc="$gene_files_root/NCBI.38.gene.loc"
		fi
		gwas_mh_plot_bed=""
		gwas_mh_plot_bed="$mh_plot_bed"
		[[ -n "$gwas_mh_plot_bed" ]] || gwas_mh_plot_bed="$gene_files_root/glist.${gwas_grch}.bed"
		if [[ "$liftOver" == TRUE && "$gwas_grch" != 37 ]]; then
			echo "ERROR: --liftover TRUE uses the GRCh37-to-GRCh38 chain, but $gwas was detected/configured as GRCh$gwas_grch" >&2
			exit 1
		fi
		gwas_refGen_clump="${refGen_clump:-$GWAS_DATA_ROOT/gen/1kg/${gwas_grch}/pfile/}"
		gwas_refGen_cojo="${refGen_cojo:-$GWAS_DATA_ROOT/gen/1kg/${gwas_grch}/pfile/${refGen_pop}/}"
		gwas_refGen_id_dir="${refGen_id_dir:-$GWAS_DATA_ROOT/gen/1kg/${gwas_grch}/id}"
		gwas_refGen_keep=""
		if has_step lead || wants_magma; then
			local panel_dir="$GWAS_DATA_ROOT/gen/1kg/${gwas_grch}/pfile/$refGen_pop"
			if has_step lead && [[ $refGen_pop != ALL && $refGen_pop != EUR &&
				${gwas_refGen_clump%/} == "${panel_dir%/*}" && -s "$panel_dir/chr1.pgen" ]]; then
				gwas_refGen_clump="$panel_dir/"
			elif [[ "$refGen_pop" != ALL ]]; then
				gwas_refGen_keep="${gwas_refGen_id_dir%/}/${refGen_pop}.id.2col"
				need_refgen_keep "$gwas_refGen_keep" || return 1
			fi
			need_refgen_clump "$gwas_refGen_clump"
		fi
		if has_step lead; then
			if [[ -z $refGen_cojo && $refGen_pop != EUR ]]; then
				cojo_from_pfile=TRUE
				gwas_refGen_cojo=$gwas_refGen_clump
			else
				need_refgen_cojo "$gwas_refGen_cojo"
			fi
			echo "[lead] $gwas 1KG=$refGen_pop pfile=$gwas_refGen_clump keep=${gwas_refGen_keep:-all} COJO_from_pfile=$cojo_from_pfile" >&2
		fi

		if [[ "$replace" != "TRUE" ]]; then
			case "$step" in
				mplot | thin,mplot | mplot,thin)
					if mplot_output_complete "$mh_png" "$final" "$magma_prefix.genes.out" "$mh_meta" "$gwas_grch" "$mh_flag" "$mplot_flag_file" "$mh_sig" "${merged_prefix}.jma.cojo"; then
						log "SKIP completed Manhattan plot: $gwas panel=$add_panel"
						rm -f "$cmd"
						return 0
					fi
					;;
				cis)
					if cis_output_complete "$cis_out"; then
						log "SKIP completed indexed cis GWAS: $gwas"
						rm -f "$cmd"
						return 0
					fi
					;;

			esac
		fi

		cat >"$cmd" <<CMD_TOP
#!/bin/bash
set -euo pipefail
export LC_ALL=C
export GWAS_DATA_ROOT=$(q "$GWAS_DATA_ROOT") GWAS_FILES_ROOT=$(q "$GWAS_FILES_ROOT")
export GWAS_SOFTWARE_ROOT=$(q "$GWAS_SOFTWARE_ROOT")
export CHECK_GRCH_SNP_LIST=$(q "$CHECK_GRCH_SNP_LIST")
export GWAS_TOOL_THREADS=$(q "$GWAS_TOOL_THREADS") GWAS_PLINK_MEMORY_MB=$(q "$GWAS_PLINK_MEMORY_MB")
export PGS_PLINK_MEMORY_MB=$(q "$PGS_PLINK_MEMORY_MB")
export PATH=$(q "$GWAS_SOFTWARE_ROOT/bin"):\$PATH

gwas_post_need_file(){
  [[ -s "\$1" ]] || { echo "ERROR: missing or empty file: \$1" >&2; exit 1; }
}
gwas_post_log(){
  printf '[%s] %s\n' "\$(date '+%F %T')" "\$*"
}
gwas_post_zcat(){
  case "\$1" in *.gz|*.bgz) gzip -cd -- "\$1";; *) cat -- "\$1";; esac
}
gwas_post_has_data_rows(){
  [[ -s "\$1" ]] && awk 'NR>1{found=1; exit} END{exit found ? 0 : 1}' "\$1"
}

GWAS=$(q "$gwas")
GWAS_DIR=$(q "$gwas_dir")
# Persist the coordinator's local scratch choice in standalone/bsub workers.
GWAS_POST_TMP_BASE=$(q "${GWAS_POST_TMP_BASE:-}")
if [[ -n "\${GWAS_POST_TMP_BASE:-}" ]]; then
  GWAS_POST_TMP_ROOT="\${GWAS_POST_TMP_BASE%/}/\$GWAS"
else
  GWAS_POST_TMP_ROOT="\$GWAS_DIR/.tmp"
fi
mkdir -p "\$GWAS_POST_TMP_ROOT"
# Isolate temporary files per process and remove them on exit.
GWAS_POST_TMP=\$(mktemp -d "\$GWAS_POST_TMP_ROOT/run.\$(hostname -s).XXXXXX")
export TMPDIR="\$GWAS_POST_TMP"
gwas_post_cleanup_tmp(){
  rm -rf -- "\$GWAS_POST_TMP"
  rmdir -- "\$GWAS_POST_TMP_ROOT" 2>/dev/null || true
}
trap gwas_post_cleanup_tmp EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
RAW=$(q "$raw")
# SMALL and DO_STEP=small are the unchanged format.f.sh API.
# The project uses --hm3/HM3_MODE and std_hm3 for the filtering choice.
SMALL=$(q "$source_gwas")
EXTERNAL_LIFT_INPUT=$(q "$external_lift_input")
FINAL=$(q "$final")
AWK_SNP=$(q "$awk_snp")
CIS_OUT=$(q "$cis_out")
QC_PREFIX=$(q "$qc_prefix")
CLUMP=$(q "$clump_dir")
COJO=$(q "$cojo_dir")
MERGED=$(q "$merged_prefix")
CLUMP_DONE=$(q "$clump_done")
COJO_DONE=$(q "$cojo_done")
REF_BAD_DIR=$(q "$project_work/$category/qc/ref_bad")

PHEF=$(q "$phef")
PERF_F=$(q "$perf_f")
PLOT_F=$(q "$plot_f")
MPLOT_R=$(q "$mplot_r")
PLOT_METHOD=self
ADD_PANEL=$(q "$add_panel")
PLOT_WIDTH=$(q "$plot_width")
PLOT_HEIGHT=$(q "$plot_height")
PLOT_RES=$(q "$plot_res")
WRITE_SIG=$(q "$write_sig")
ADD_SIGNAL=$(q "$add_signal")
SIGNAL_MATCH_COL=$(q "$signal_match_col")
SIGNAL_MATCH_VALUE=$(q "$signal_match_value")
SIGNAL_LOCUS_POS=$(q "$signal_locus_pos")
SIGNAL_DISPLAY_COL=$(q "$signal_display_col")
PGS_STEPS=$(q "$step")
LEAD_REF_CACHE=$(q "$lead_ref_cache")
GWAS_LOCAL_IO=$(q "$local_io")
GWAS_LOCAL_CACHE=$(q "${local_cache_root:-}")
MH_PLOT_BED=$(q "$gwas_mh_plot_bed")
HM3=$(q "$hm3_file")
HM3_POS=$(q "$gwas_hm3_pos")
P_HM3=$(q "$p_hm3")
HM3_MODE=$(q "$hm3_mode")
THIN_MODE=$(q "$thin")
THIN_CHR_MAX=$(q "$thin_chr_max")
THIN_R=$(q "$thin_r")
PHE_R=$(q "$phe_r")
THIN_OUT=$(q "${final%.gz}.thin.gz")
MH_PNG=$(q "$mh_png")
MH_META=$(q "$mh_meta")
MH_FLAG=$(q "$mh_flag")
MH_SIG=$(q "$mh_sig")
COJO_FILE=$(q "${merged_prefix}.jma.cojo")
MPLOT_FLAG_FILE=$(q "$mplot_flag_file")
MAGMA_DIR=$(q "$magma_dir")
MAGMA_PREFIX=$(q "$magma_prefix")
MAGMA_ANNOT_CACHE=$(q "$magma_annot_cache")
# The shared formatter can delete raw immediately after formatting. Defer it
# until all requested modules in this worker have returned successfully.
DELETE_RAW=FALSE

DO_STEP=$(q "$step")
REPLACE=$(q "$replace")
export GWAS_YGB_EAF=$(q "$GWAS_YGB_EAF") GWAS_YGB_STRAND=$(q "$GWAS_YGB_STRAND")
export GWAS_YGB_PVAR=$(q "$GWAS_YGB_PVAR") GWAS_YGB_CACHE=$(q "$GWAS_YGB_CACHE")
export GWAS_DATA_ROOT=$(q "$GWAS_DATA_ROOT")
export FILL_EAF=$(q "$fill_eaf") EAF_SOURCE=$(q "$eaf_source") RAF_ROOT=$(q "$raf_root")
export GNOMAD_AF=$(q "$gnomad_af") EAF_MAX_DIFF=$(q "$eaf_max_diff") EAF_MIN_MARGIN=$(q "$eaf_min_margin")
export GWAS_ANALYSIS_ROOT=$(q "$GWAS_ANALYSIS_ROOT") QC_PREFIX
FILL_N=$(q "$gwas_fill_n")
RSID_MODE=$(q "$rsid_mode")
ADD_REF_ALLELE=$(q "$add_ref_allele")
export REF_BUILD=$(q "$ref_build")
REF_FASTA=$(q "$ref_fasta")
REF_SOURCE=$(q "$ref_source")
REF_HELPER=$(q "$SCRIPTS_ROOT/0f/ref_alleles.py")
RSID_UNMATCHED=$(q "$rsid_unmatched")
RSID_CACHE=$(q "$rsid_cache")
CHR_PREFIX=$(q "$chr_prefix")
COL_MAP=$(q "$col_map")
DBSNP=$(q "${dbsnp:-$GWAS_DATA_ROOT/annot/dbsnp/rsids-v154-hg${gwas_grch/37/19}.tsv.gz}")
N_TOTAL=$(q "$n_total")
H2_HELPER=$(q "${SCRIPT_PATH%/*}/f/format.py")
LIFTOVER_HELPER=$(q "${SCRIPT_PATH%/*}/f/format.py")
H2_SEX=$(q "$h2_sex")
H2_REF_LD=$(q "$h2_ref_ld")
H2_W_LD=$(q "$h2_w_ld")
H2_MERGE_ALLELES=$(q "$h2_merge_alleles")
H2_PYTHON=$(q "$h2_python")
H2_CONDA_ENV=$(q "$h2_conda_env")
H2_REQUESTED=$(q "$step")
DO_LIFTOVER=$(q "$liftOver")
CHAIN=$(q "$chain")
LIFTOVER_BIN=$(q "$liftover_bin")

CIS_BED=$(q "$cis_bed")
CIS_FLANK=$(q "$cis_flank")
PROT_NAMES=$(q "$prot_names")
PROT_NAMES_SHA256=$(q "$prot_names_sha256")
PROT_COHORT=$(q "$prot_cohort")

P_LEAD=$(q "$p_lead")
LEAD_WINDOW=$(q "$lead_window")
CLUMP_KB=$(q "$clump_kb")
CHRS=$(q "$chrs")
REFGEN_CLUMP=$(q "$gwas_refGen_clump")
REFGEN_POP=$(q "$refGen_pop")
COJO_FROM_PFILE=$cojo_from_pfile
REFGEN_KEEP=$(q "$gwas_refGen_keep")
REFGEN_COJO=$(q "$gwas_refGen_cojo")

GRCH=$(q "$gwas_grch")
MAGMA_REF=$(q "$magma_ref")
GENE_LOC=$(q "$gwas_gene_loc")
SYNONYMS=$(q "$synonyms")
MAGMA_WINDOW=$(q "$magma_window")
MAGMA_N=$(q "$magma_N")
GWAS_N=$(q "$gwas_N")
PGS_DIR=$(q "$pgs_dir")
PGS_SCORE_FILE=$(q "$pgs_score_file")
PGS_OUTPUT=$(q "$pgs_output")
PGS_DONE=$(q "$pgs_done")
PGS_META=$(q "$pgs_meta")
PGS_PFILE_DIR=$(q "${gwas_pgs_pfile_dir%/}")
PGS_THREADS=$(q "$pgs_threads")

# Do not delete trait-wide error files here: another module may be using the
# same trait concurrently.  Each coordinator now owns a module-specific error.

if [[ ",\$DO_STEP," == *,format,* || "\$DO_STEP" == "all" ]]; then
  if [[ ! -s "\$RAW" ]]; then
    echo "ERROR: missing/empty raw GWAS for \$GWAS: \$RAW" >&2
    echo "Previous outputs were left in place." >&2
    exit 1
  fi
fi

source "\$PERF_F" --base

# Format every raw data row into the standard 11-column schema.  Unlike
# std_hm3(), this intentionally performs no variant filtering.
std_format(){
  local src="\$1" out="\$2" header_out="\$3" tmp input_fs
  gwas_post_need_file "\$src"
  gwas_post_log "Format full GWAS: \$src -> \$out"
  gwas_clean_header_names "\$src" "\$header_out"
  SNP_col=\$(gwas_clean_col "\${SNP_col:-}"); CHR_col=\$(gwas_clean_col "\${CHR_col:-}")
  POS_col=\$(gwas_clean_col "\${POS_col:-}"); EA_col=\$(gwas_clean_col "\${EA_col:-}")
  NEA_col=\$(gwas_clean_col "\${NEA_col:-}"); EAF_col=\$(gwas_clean_col "\${EAF_col:-}")
  N_col=\$(gwas_clean_col "\${N_col:-}"); BETA_col=\$(gwas_clean_col "\${BETA_col:-}")
  SE_col=\$(gwas_clean_col "\${SE_col:-}"); P_col=\$(gwas_clean_col "\${P_col:-}")
  LOG10P_col=\$(gwas_clean_col "\${LOG10P_col:-}")
  [[ "\$SNP_col" -gt 0 && "\$CHR_col" -gt 0 && "\$POS_col" -gt 0 && "\$EA_col" -gt 0 && "\$NEA_col" -gt 0 && "\$BETA_col" -gt 0 && "\$SE_col" -gt 0 && "\$P_col" -gt 0 ]] || {
    echo "ERROR: required GWAS columns are SNP, CHR, POS, EA, NEA, BETA, SE, and P: \$src" >&2
    exit 1
  }
  input_fs=\$(gwas_clean_detect_fs "\$src"); tmp="\${out}.tmp.\$\$"
  gwas_post_zcat "\$src" | awk -v FS="\$input_fs" -v OFS='\t' \
    -v snp_col="\$SNP_col" -v chr_col="\$CHR_col" -v pos_col="\$POS_col" \
    -v ea_col="\$EA_col" -v nea_col="\$NEA_col" -v eaf_col="\$EAF_col" -v n_col="\$N_col" \
    -v beta_col="\$BETA_col" -v se_col="\$SE_col" -v p_col="\$P_col" -v logp_col="\$LOG10P_col" '
    function get(c, x){x=(c>0 ? \$c : "");gsub(/^[[:space:]]+|[[:space:]]+\$/,"",x);return x}
    function val(c, x){x=get(c); return x=="" ? "NA" : x}
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?\$/}
    function raw_p(x,lp, exponent,mantissa){
      # Split very small derived probabilities to avoid floating-point underflow.
      if(derived && lp+0>300){
        exponent=int(lp)
        if(exponent<lp+0)exponent++
        mantissa=sprintf("%.16g",10^(exponent-lp))
        if(mantissa+0>=10){mantissa="1";exponent--}
        return mantissa "e-" exponent
      }
      return derived ? sprintf("%.17g",x) : x
    }
    function normchr(x){gsub(/^chr/,"",x); if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x="23"; if(x=="Y")x="24"; if(x=="MT"||x=="M")x="25"; return x}
    NR==1{print "SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P" (logp_col>0 ? OFS "LOG10P" : ""); next}
    {chr=normchr(get(chr_col)); pos=get(pos_col); snp=get(snp_col); ea=get(ea_col); nea=get(nea_col)
     if(snp==""||snp=="NA"||snp=="."){snp=chr":"pos; if(ea!="")snp=snp":"ea; if(nea!="")snp=snp":"nea}
     p=(p_col>0 ? get(p_col) : ""); lp=(logp_col>0 ? get(logp_col) : "")
     derived=(!isnum(p) && isnum(lp));if(derived)p=10^(-lp)
     if(snp=="")snp="NA"; if(chr=="")chr="NA"; if(pos=="")pos="NA"; if(ea=="")ea="NA"; if(nea=="")nea="NA"
     if(p=="")p="NA"; if(lp=="")lp="NA"
     print snp,chr,pos,ea,nea,val(eaf_col),val(n_col),val(beta_col),val(se_col),raw_p(p,lp) (logp_col>0 ? OFS lp : "")}' | \
    { IFS= read -r format_header; printf '%s\n' "\$format_header"; sort -s -t \$'\t' -k2,2n -k3,3n; } | \
    gwas_clean_compress > "\$tmp"
  gzip -t "\$tmp"; mv -f "\$tmp" "\$out"
  gwas_post_zcat "\$out" | awk -v g="\$GWAS" 'NR==1{next} END{print g"\t"NR-1}' > "\${QC_PREFIX}.format.nrow.tsv"
}

gwas_post_validate_format_columns(){
  local src="\$1" header_out="\${QC_PREFIX}.header.required.txt"
  gwas_clean_header_names "\$src" "\$header_out"
  SNP_col=\$(gwas_clean_col "\${SNP_col:-}"); CHR_col=\$(gwas_clean_col "\${CHR_col:-}")
  POS_col=\$(gwas_clean_col "\${POS_col:-}"); EA_col=\$(gwas_clean_col "\${EA_col:-}")
  NEA_col=\$(gwas_clean_col "\${NEA_col:-}"); BETA_col=\$(gwas_clean_col "\${BETA_col:-}")
  SE_col=\$(gwas_clean_col "\${SE_col:-}"); P_col=\$(gwas_clean_col "\${P_col:-}"); LOG10P_col=\$(gwas_clean_col "\${LOG10P_col:-}")
  [[ "\$CHR_col" -gt 0 && "\$POS_col" -gt 0 && "\$EA_col" -gt 0 && "\$NEA_col" -gt 0 && "\$BETA_col" -gt 0 && "\$SE_col" -gt 0 && ("\$P_col" -gt 0 || "\$LOG10P_col" -gt 0) ]] || {
    echo "ERROR: required raw GWAS columns are CHR, POS, EA, NEA, BETA, SE, and P/LOG10P: \$src (use --col-map SOURCE:TARGET)" >&2
    exit 1
  }
  gwas_post_log "format column map: SNP=\$SNP_col CHR=\$CHR_col POS=\$POS_col EA=\$EA_col NEA=\$NEA_col BETA=\$BETA_col SE=\$SE_col P=\$P_col"
}

gwas_post_fill_missing_fields(){
  local target="\$1" tmp
  [[ -s "\$target" ]] || { echo "ERROR: formatted GWAS is missing: \$target" >&2; return 1; }

  if [[ -n "\$FILL_N" ]]; then
    tmp="\${target}.fill_n.tmp.\$\$"
    gwas_post_log "fill missing/invalid N with \$FILL_N: \$target"
    gwas_post_zcat "\$target" | awk -v FS='\t' -v OFS='\t' -v fill_n="\$FILL_N" -v audit="\${QC_PREFIX}.fill_n.tsv" '
      function isnum(x){return x ~ /^[0-9]+([.][0-9]+)?\$/ && x+0>0}
      NR==1{for(i=1;i<=NF;i++){h=toupper(\$i);sub(/^#/,"",h);c[h]=i}if(!("N" in c)){print "ERROR: standardized GWAS lacks N" > "/dev/stderr";exit 2}print;next}
      {if(isnum(\$(c["N"])))kept++;else{\$(c["N"])=fill_n;filled++}print}
      END{print "STATUS\tN" > audit;print "existing\t" kept+0 >> audit;print "filled\t" filled+0 >> audit}
    ' | gzip -c > "\$tmp"
    gzip -t "\$tmp"
    if awk -F '\t' '\$1=="filled"&&\$2>0{found=1}END{exit !found}' "\${QC_PREFIX}.fill_n.tsv"; then
      mv -f "\$tmp" "\$target"
    else
      rm -f "\$tmp"
    fi
  fi

}

gwas_post_prune_magma_dir(){
  [[ -d "\$MAGMA_DIR" ]] || return 0
  find "\$MAGMA_DIR" -mindepth 1 -maxdepth 1 -type f \
    ! -name '*.genes.out' ! -name '*.genes.raw' ! -name '*.log' \
    ! -name 'magma.meta.tsv' ! -name 'magma.done' -delete
}

gwas_post_magma_annotation(){
  local snploc="\${1:-}" cache_key window_tag resource_tag cache_dir annot meta coordinate_tag
  local lock_file lock_fd tmp_prefix annot_tmp meta_tmp nloc snploc_hash
  command -v flock >/dev/null 2>&1 || { echo "ERROR: flock not found; required for the shared MAGMA annotation cache" >&2; exit 1; }

  window_tag=\$(printf '%s' "\$MAGMA_WINDOW" | tr -c 'A-Za-z0-9._-' '_')
  resource_tag=\$({
    printf '%s\n%s\n' "\$MAGMA_REF" "\$GENE_LOC"
    stat -Lc '%n|%s|%y' -- "\$GENE_LOC"
  } | sha256sum | awk '{print substr(\$1,1,16)}')
  # Include the actual annotation input: a project can contain different SNP
  # sets, and v2 may contain coordinate IDs incompatible with the MAGMA BIM.
  if [[ -n "\$snploc" ]]; then
    coordinate_tag=\$(sha256sum "\$snploc" | awk '{print \$1}')
  else
    coordinate_tag=\$(stat -c '%n:%s:%y' "\$FINAL" | sha256sum | awk '{print \$1}')
  fi
  cache_key="v4.GRCh\${GRCH}.window_\${window_tag}.magma_\${resource_tag}.\${coordinate_tag}"
  cache_dir="\$MAGMA_ANNOT_CACHE/v4/GRCh\$GRCH/window_\$window_tag/magma_\$resource_tag/\$coordinate_tag"
  annot="\$cache_dir/genes.annot"
  meta="\$cache_dir/annotation.meta.tsv"
  mkdir -p "\$(dirname "\$cache_dir")"

  lock_file="\${cache_dir}.lock"
  exec {lock_fd}> "\$lock_file"
  flock "\$lock_fd"
  if [[ ! -s "\$annot" || ! -s "\$meta" ]]; then
    mkdir -p "\$cache_dir"
    if [[ -z "\$snploc" ]]; then
      snploc="\$GWAS_POST_TMP/\$GWAS.snp.loc"
      gwas_post_log "Prepare MAGMA annotation coordinates from \$FINAL"
      gwas_post_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
        NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}
        {s=\$(c["SNP"]);ch=\$(c["CHR"]);pos=\$(c["POS"]);gsub(/^chr/,"",ch)
         if(s!=""&&s!="NA"&&s!="."&&ch~/^([1-9]|1[0-9]|2[0-3])\$/&&pos~/^[0-9]+\$/)print s,ch,pos}' |
        sort -T "\$GWAS_POST_TMP" -k1,1 -k2,2n -k3,3n -u > "\$snploc"
    fi
    gwas_post_need_file "\$snploc"
    nloc=\$(wc -l < "\$snploc" | tr -d ' ')
    (( nloc > 1000 )) || { echo "ERROR: too few MAGMA annotation SNPs: \$nloc" >&2; return 1; }
    snploc_hash=\$(sha256sum "\$snploc" | awk '{print \$1}')
    tmp_prefix="\$GWAS_POST_TMP/annotation.\$\$"
    rm -f -- "\${tmp_prefix}"*
    gwas_post_log "Build shared MAGMA annotation from GWAS rsID coordinates: \$annot"
    if [[ "\$MAGMA_WINDOW" == "0,0" || "\$MAGMA_WINDOW" == 0 ]]; then
      magma --annotate --snp-loc "\$snploc" --gene-loc "\$GENE_LOC" --out "\$tmp_prefix"
    else
      magma --annotate window="\$MAGMA_WINDOW" --snp-loc "\$snploc" --gene-loc "\$GENE_LOC" --out "\$tmp_prefix"
    fi
    gwas_post_need_file "\$tmp_prefix.genes.annot"
    annot_tmp="\${annot}.tmp.\$\$"
    mv -f "\$tmp_prefix.genes.annot" "\$annot_tmp"
    mv -f "\$annot_tmp" "\$annot"
    meta_tmp="\${meta}.tmp.\$\$"
    {
      printf 'key\tvalue\n'
      printf 'grch\t%s\nwindow_kb\t%s\ngene_loc\t%s\nld_reference\t%s\nsource_gwas\t%s\nsnp_loc_n\t%s\nsnp_loc_sha256\t%s\n' \
        "\$GRCH" "\$MAGMA_WINDOW" "\$GENE_LOC" "\$MAGMA_REF" "\$GWAS" "\$nloc" "\$snploc_hash"
    } > "\$meta_tmp"
    mv -f "\$meta_tmp" "\$meta"
  else
    gwas_post_log "Reuse shared MAGMA annotation: \$annot"
  fi
  flock -u "\$lock_fd"
  exec {lock_fd}>&-

  MAGMA_ANNOT="\$annot"
  MAGMA_ANNOT_KEY="\$cache_key"
  MAGMA_SNPLOC_N=\$(awk -F '\t' '\$1=="snp_loc_n"{print \$2;exit}' "\$meta")
  MAGMA_SNPLOC_HASH=\$(awk -F '\t' '\$1=="snp_loc_sha256"{print \$2;exit}' "\$meta")
}

gwas_post_magma(){
  [[ ",\$DO_STEP," == *,magma,* ]] || return 0
  [[ -s "\$FINAL" ]] || { echo "ERROR: missing or empty file: \$FINAL" >&2; exit 1; }

  if [[ "\$GRCH" == "38" ]]; then
    echo " [\$GWAS] GRCh build 38" >&2
  else
    echo "[\$GWAS] GRCh build 37" >&2
  fi
  echo "   gene location : \$GENE_LOC" >&2
  echo "   LD reference  : \$MAGMA_REF" >&2

  if [[ "\$REPLACE" != TRUE && -s "\$MAGMA_DIR/magma.done" && -s "\$MAGMA_PREFIX.genes.out" && -s "\$MAGMA_PREFIX.genes.raw" ]]; then
    gwas_post_prune_magma_dir
    echo "[\$(date '+%F %T')] MAGMA exists: \$MAGMA_PREFIX.genes.out (GRCh\$GRCH)" >&2
    return 0
  fi
  command -v magma >/dev/null 2>&1 || { echo "ERROR: magma not found in PATH" >&2; exit 1; }
  for ext in bed bim fam; do [[ -s "\$MAGMA_REF.\$ext" ]] || { echo "ERROR: missing or empty file: \$MAGMA_REF.\$ext" >&2; exit 1; }; done
  [[ -s "\$GENE_LOC" ]] || { echo "ERROR: missing or empty file: \$GENE_LOC" >&2; exit 1; }
  [[ -s "\$SYNONYMS" ]] || { echo "ERROR: missing or empty file: \$SYNONYMS" >&2; exit 1; }
  mkdir -p "\$MAGMA_DIR"
  # Never leave an old completion marker/meta file behind during a rerun.
  rm -f "\$MAGMA_DIR/magma.done" "\$MAGMA_DIR/magma.meta.tsv"

  if [[ -z "\$MAGMA_N" && -s "\$GWAS_DIR/\$GWAS.magma.N" ]]; then
    MAGMA_N=\$(awk 'NF{print \$1; exit}' "\$GWAS_DIR/\$GWAS.magma.N")
  fi
  if [[ -z "\$MAGMA_N" && ! "\$GWAS_N" =~ ^[1-9][0-9]*\$ ]]; then
    echo "ERROR: invalid default gwas_N: \$GWAS_N" >&2; exit 1
  fi
  if [[ -n "\$MAGMA_N" && ! "\$MAGMA_N" =~ ^[1-9][0-9]*\$ ]]; then
    echo "ERROR: invalid MAGMA sample size for \$GWAS: \$MAGMA_N" >&2; exit 1
  fi

  header=\$(set +o pipefail; gwas_clean_zcat "\$FINAL" | head -1)
  for col in SNP CHR POS P; do
    awk -F '\t' -v c="\$col" '{for(i=1;i<=NF;i++)if(\$i==c)exit 0;exit 1}' <<< "\$header" ||
      { echo "ERROR: \$FINAL lacks required column \$col" >&2; exit 1; }
  done
  snploc="\$GWAS_POST_TMP/\$GWAS.snp.loc"; pval="\$GWAS_POST_TMP/\$GWAS.pval"
  gwas_clean_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
    NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}
    {s=\$(c["SNP"]);ch=\$(c["CHR"]);pos=\$(c["POS"]);gsub(/^chr/,"",ch)
     if(s!=""&&s!="NA"&&s!="."&&ch~/^([1-9]|1[0-9]|2[0-3])\$/&&pos~/^[0-9]+\$/)print s,ch,pos}' |
    sort -k1,1 -k2,2n -k3,3n -u > "\$snploc"

  has_n=FALSE
  awk -F '\t' '{for(i=1;i<=NF;i++)if(\$i=="N")exit 0;exit 1}' <<< "\$header" && has_n=TRUE || true
  if [[ -n "\$MAGMA_N" ]]; then
    { printf 'SNP\tP\n'; gwas_clean_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
      NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}{s=\$(c["SNP"]);p=\$(c["P"]);if(s!=""&&s!="NA"&&s!="."&&p+0>0&&p+0<=1)print s,p}' |
      sort -k1,1 -k2,2g | awk -F '\t' '!seen[\$1]++'; } > "\$pval"
    narg="N=\$MAGMA_N"
  elif [[ "\$has_n" == TRUE ]]; then
    { printf 'SNP\tP\tN\n'; gwas_clean_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
      NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}{s=\$(c["SNP"]);p=\$(c["P"]);n=\$(c["N"]);if(s!=""&&s!="NA"&&s!="."&&p+0>0&&p+0<=1&&n+0>=50)print s,p,n}' |
      sort -k1,1 -k2,2g | awk -F '\t' '!seen[\$1]++'; } > "\$pval"
    narg='ncol=N'
  else
    MAGMA_N="\$GWAS_N"
    { printf 'SNP\tP\n'; gwas_clean_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
      NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}{s=\$(c["SNP"]);p=\$(c["P"]);if(s!=""&&s!="NA"&&s!="."&&p+0>0&&p+0<=1)print s,p}' |
      sort -k1,1 -k2,2g | awk -F '\t' '!seen[\$1]++'; } > "\$pval"
    narg="N=\$MAGMA_N"
  fi
  nloc=\$(wc -l < "\$snploc" | tr -d ' '); npval=\$((\$(wc -l < "\$pval" | tr -d ' ')-1))
  if (( npval <= 1000 )) && [[ "\$narg" == ncol=N ]]; then
    echo "WARNING: no usable per-SNP N for \$GWAS; falling back to gwas_N=\$GWAS_N" >&2
    MAGMA_N="\$GWAS_N"
    { printf 'SNP\tP\n'; gwas_clean_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' '
      NR==1{for(i=1;i<=NF;i++)c[\$i]=i;next}{s=\$(c["SNP"]);p=\$(c["P"]);if(s!=""&&s!="NA"&&s!="."&&p+0>0&&p+0<=1)print s,p}' |
      sort -k1,1 -k2,2g | awk -F '\t' '!seen[\$1]++'; } > "\$pval"
    narg="N=\$MAGMA_N"; npval=\$((\$(wc -l < "\$pval" | tr -d ' ')-1))
  fi
  (( nloc > 1000 && npval > 1000 )) || { echo "ERROR: too few MAGMA SNPs: snploc=\$nloc pval=\$npval" >&2; exit 1; }
  gwas_post_magma_annotation "\$snploc"
  magma --bfile "\$MAGMA_REF" synonyms="\$SYNONYMS" --pval "\$pval" "\$narg" --gene-annot "\$MAGMA_ANNOT" --out "\$MAGMA_PREFIX"
  [[ -s "\$MAGMA_PREFIX.genes.out" ]] || { echo "ERROR: MAGMA output missing: \$MAGMA_PREFIX.genes.out" >&2; exit 1; }
  [[ -s "\$MAGMA_PREFIX.genes.raw" ]] || { echo "ERROR: MAGMA intermediate gene result missing: \$MAGMA_PREFIX.genes.raw" >&2; exit 1; }
  meta_tmp="\$MAGMA_DIR/magma.meta.tsv.tmp.\$\$"
  { printf 'key\tvalue\n'; printf 'gwas\t%s\ngrch\t%s\ngene_loc\t%s\nld_reference\t%s\nsynonyms\t%s\nwindow_kb\t%s\nsnp_loc_n\t%s\npval_n\t%s\nannotation_cache\t%s\nannotation_key\t%s\nsnp_loc_sha256\t%s\n' \
      "\$GWAS" "\$GRCH" "\$GENE_LOC" "\$MAGMA_REF" "\$SYNONYMS" "\$MAGMA_WINDOW" "\$nloc" "\$npval" "\$MAGMA_ANNOT" "\$MAGMA_ANNOT_KEY" "\$MAGMA_SNPLOC_HASH"; } > "\$meta_tmp"
  mv -f "\$meta_tmp" "\$MAGMA_DIR/magma.meta.tsv"
  gwas_post_prune_magma_dir
  date '+%F %T' > "\$MAGMA_DIR/magma.done"
  echo "[\$(date '+%F %T')] MAGMA done: \$MAGMA_PREFIX.genes.out" >&2
}

# gwas_post_mplot is supplied by PERF_F below; all plotting uses PROT_NAMES.

gwas_post_pgs_current(){
  [[ -s "\$PGS_OUTPUT" && -s "\$PGS_DONE" ]]
}

gwas_post_prune_pgs_dir(){
  local f
  [[ -d "\$PGS_DIR" ]] || return 0
  for f in "\$PGS_DIR/\${GWAS}.chr"*; do
    [[ -f "\$f" ]] || continue
    rm -f -- "\$f"
  done
}

gwas_post_prune_empty_pgs_dir(){
  local f
  [[ -d "\$PGS_DIR" ]] || return 0
  for f in "\$PGS_DIR/\${GWAS}.chr"*; do
    [[ -f "\$f" ]] || continue
    case "\$f" in *.log) continue;; esac
    rm -f -- "\$f"
  done
}

gwas_post_pgs(){
  [[ ",\$PGS_STEPS," == *,pgs,* || "\$PGS_STEPS" == "all" ]] || return 0
  if [[ "\$REPLACE" != "TRUE" ]] && gwas_post_pgs_current; then
    if [[ -s "\$PGS_META" ]] && awk -F '\t' '\$1=="matched_variants"&&\$2=="none"{found=1} END{exit !found}' "\$PGS_META"; then
      gwas_post_prune_empty_pgs_dir
    else
      gwas_post_prune_pgs_dir
    fi
    gwas_post_log "PGS exists and is current: \$PGS_OUTPUT"
    return 0
  fi
  gwas_post_need_file "\$PGS_SCORE_FILE"
  gwas_clean_load_phef
  declare -F pgs_plink_calc >/dev/null 2>&1 || { echo "ERROR: pgs_plink_calc is missing from \$PHEF" >&2; exit 1; }
  mkdir -p "\$PGS_DIR"
  rm -f -- "\$PGS_DONE"

  local status_file="\$GWAS_POST_TMP/\$GWAS.pgs.status.tsv"
  local pgs_match_status score_chrs intermediate_status meta_tmp done_tmp done_status=complete
  pgs_plink_calc \
    --input "\$PGS_SCORE_FILE" \
    --pfile-dir "\$PGS_PFILE_DIR" \
    --output "\$PGS_OUTPUT" \
    --label "\$GWAS" \
    --work-dir "\$PGS_DIR" \
    --status-file "\$status_file" \
    --threads "\$PGS_THREADS"
  pgs_match_status=\$(awk -F '\t' '\$1=="matched_variants"{print \$2}' "\$status_file")
  score_chrs=\$(awk -F '\t' '\$1=="chromosomes"{print \$2}' "\$status_file")
  intermediate_status=\$(awk -F '\t' '\$1=="chromosome_intermediates"{print \$2}' "\$status_file")
  [[ "\$pgs_match_status" == scored || "\$pgs_match_status" == none ]] || { echo "ERROR: invalid PGS status: \$pgs_match_status" >&2; exit 1; }
  [[ -n "\$score_chrs" && -n "\$intermediate_status" ]] || { echo "ERROR: incomplete PGS status file: \$status_file" >&2; exit 1; }
  [[ "\$pgs_match_status" != none ]] || done_status=complete_no_matched_variants

  meta_tmp="\${PGS_META}.tmp.\$\$"
  {
    printf 'key\tvalue\n'
    printf 'gwas\t%s\nsource\t%s\neffect_allele\trefA\nscore_weight\tbJ\nscore_stat\tdosage_weighted_sum\nmissing_genotype\tmean_imputation_from_target_allele_frequency\nmatched_variants\t%s\npfile_dir\t%s\nchromosomes\t%s\noutput\t%s\nchromosome_intermediates\t%s\n' \
      "\$GWAS" "\$PGS_SCORE_FILE" "\$pgs_match_status" "\$PGS_PFILE_DIR" "\$score_chrs" "\$PGS_OUTPUT" "\$intermediate_status"
  } > "\$meta_tmp"
  awk -F '\t' '\$1=="input_variant_n" || \$1=="scored_variant_n" || \$1=="variant_qc" {print}' "\$status_file" >> "\$meta_tmp"
  printf 'scoring_revision\tweighted_BETA_SUM_meanimpute_fullprecision_20261029\n' >> "\$meta_tmp"
  mv -f "\$meta_tmp" "\$PGS_META"
  done_tmp="\${PGS_DONE}.tmp.\$\$"
  printf 'GWAS\tSTATUS\tTIME\n%s\t%s\t%s\n' "\$GWAS" "\$done_status" "\$(date '+%F %T')" > "\$done_tmp"
  mv -f "\$done_tmp" "\$PGS_DONE"
  if [[ "\$pgs_match_status" == none ]]; then
    gwas_post_log "PGS done with no matched variants: \$PGS_OUTPUT (header only; PLINK2 logs retained)"
  else
    gwas_post_log "PGS done: \$PGS_OUTPUT (per-chromosome working files removed from \$PGS_DIR)"
  fi
}

# Load the index and performance overrides after all legacy definitions so
# the optimized implementations replace them deliberately.
gwas_post_magma_annotation_impl=\$(declare -f gwas_post_magma_annotation)
source "\$PERF_F" --worker
# The performance helper's MAGMA override derives annotation IDs from
# REFGEN_CLUMP.  Those IDs are not guaranteed to match MAGMA_REF (for example,
# GRCh38 pvars use CHR:POS:REF:ALT while g1000_eur.bim uses rsIDs).  Keep the
# optimized p-value preparation, but restore the compatible annotation builder.
eval "\$gwas_post_magma_annotation_impl"
unset gwas_post_magma_annotation_impl
source "\${PERF_F%/*}/format.contract.sh"
# Complete the primary file before thinning, MAGMA, lead or any other reader.
finalize_gwas_ids(){
  if [[ "\$FORMAT_REQUESTED" == TRUE || ",\$DO_STEP," == *,liftover,* ]]; then
    python3 "\${PERF_F%/*}/format.py" final-ids "\$FINAL" "\$QC_PREFIX" "\$DO_LIFTOVER" "\$RSID_MODE" "\$HM3_MODE"
    if [[ "\$REPLACE" == TRUE || ! -s "\${QC_PREFIX}.ygb.json" ]] || ! gwas_contract check format; then
      python3 "\${PERF_F%/*}/eaf.py" final "\$FINAL" "\$QC_PREFIX" "\$REF_BUILD"
    fi
    if [[ "\$RSID_MODE" == TRUE && "\$SMALL" == "\$FINAL" ]]; then
      gwas_post_rsid_signature "\$FINAL" > "\${QC_PREFIX}.rsid.done.tmp.\$\$"
      mv -f -- "\${QC_PREFIX}.rsid.done.tmp.\$\$" "\${QC_PREFIX}.rsid.done"
    fi
  fi
}
FORMAT_REQUESTED=FALSE
FORMAT_ORIGINAL_REPLACE="\$REPLACE"
if [[ "\$DO_STEP" == all || ",\$DO_STEP," == *,format,* ]]; then
  FORMAT_REQUESTED=TRUE
  if [[ "\$REPLACE" == TRUE ]] || ! gwas_contract check format; then REPLACE=TRUE; fi
fi

if [[ "\$DO_STEP" == "all" ]]; then
  gwas_post_validate_format_columns "\$RAW"
  DO_STEP=small; gwas_clean_run_core
  gwas_post_fill_missing_fields "\$SMALL"
  gwas_post_resolve_ids "\$SMALL"
  gwas_post_add_ref "\$SMALL"
  gwas_post_add_eaf "\$SMALL"
  gwas_post_ensure_index "\$SMALL"
  printf '%s\n' "\$GRCH" > "\${SMALL}.grch"
  if [[ "\$DO_LIFTOVER" == TRUE ]]; then
    DO_STEP=liftover; gwas_clean_run_core
  fi
  DO_STEP=all
  gwas_post_ensure_index "\$FINAL"
  finalize_gwas_ids
  gwas_post_thin
  gwas_post_prepare_views
  [[ -z "\$CIS_BED" ]] || gwas_clean_make_cis
else
  REQUESTED_STEP="\$DO_STEP"
  if [[ ",\$REQUESTED_STEP," == *,format,* ]]; then
    gwas_post_validate_format_columns "\$RAW"
    DO_STEP=small; gwas_clean_run_core
    gwas_post_fill_missing_fields "\$SMALL"
    gwas_post_resolve_ids "\$SMALL"
    gwas_post_add_ref "\$SMALL"
    gwas_post_add_eaf "\$SMALL"
    gwas_post_ensure_index "\$SMALL"
  printf '%s\n' "\$GRCH" > "\${SMALL}.grch"
  fi
  if [[ ",\$REQUESTED_STEP," == *,liftover,* ]]; then
    DO_STEP=liftover; gwas_clean_run_core
  fi
  DO_STEP="\$REQUESTED_STEP"
  # Persist terminal-supplied N for downstream-only runs as well.
  if [[ "\$FORMAT_REQUESTED" != TRUE && -n "\$FILL_N" ]]; then
    gwas_post_fill_missing_fields "\$FINAL"
  fi
  gwas_post_ensure_index "\$FINAL"
  finalize_gwas_ids
  gwas_post_thin
  gwas_post_prepare_views
  if [[ "\$FORMAT_REQUESTED" == TRUE ]]; then
    gwas_contract seal format
    REPLACE="\$FORMAT_ORIGINAL_REPLACE"
  fi
  gwas_post_magma
  if [[ ",\$REQUESTED_STEP," == *,cis,* ]]; then gwas_clean_make_cis; fi
  if [[ ",\$REQUESTED_STEP," == *,lead,* ]]; then DO_STEP=lead; else DO_STEP=none; fi
fi

if [[ "\$FORMAT_REQUESTED" == TRUE ]]; then
  gwas_contract seal format
  REPLACE="\$FORMAT_ORIGINAL_REPLACE"
fi

$(declare -f gwas_lead_marker_matches)
$(declare -f gwas_post_prepare_cojo_ma)
$(declare -f gwas_post_run_cojo)

gwas_post_clump_complete(){
  gwas_lead_marker_matches "\$CLUMP_DONE" "\$GWAS" clump "\$P_LEAD" "\$LEAD_WINDOW" "\$CHRS" || return 1
  [[ -s "\$CLUMP_DONE" ]] && {
    [[ -s "\${MERGED}.clumps\${LEAD_RESULT_SUFFIX}" ]] || gwas_post_lead_awk_has_no_rows ||
      awk -F '\t' 'NR==2&&\$2=="clump"&&\$6=="no_reference_matched_variants"{ok=1}END{exit !ok}' "\$CLUMP_DONE"
  }
}

gwas_post_cojo_complete(){
  gwas_lead_marker_matches "\$COJO_DONE" "\$GWAS" cojo "\$P_LEAD" "\$LEAD_WINDOW" "\$CHRS" || return 1
  [[ -s "\$COJO_DONE" ]] && {
    [[ -s "\${MERGED}.jma.cojo\${LEAD_RESULT_SUFFIX}" || -s "\${MERGED}.ldr.cojo\${LEAD_RESULT_SUFFIX}" ]] || gwas_post_lead_awk_has_no_rows ||
      awk -F '\t' 'NR==2&&\$2=="cojo"&&(\$6=="no_reference_matched_variants"||\$6=="no_snps_selected"||\$6=="no_usable_variants_after_eaf_qc"){ok=1}END{exit !ok}' "\$COJO_DONE"
  }
}

gwas_post_lead_awk_has_no_rows(){
  [[ -s "\$AWK_SNP" ]] || return 1
  awk 'NR>1{found=1} END{exit found ? 1 : 0}' "\$AWK_SNP"
}

gwas_post_lead_done(){
  [[ "\$REPLACE" != "TRUE" ]] || return 1
  [[ -s "\$AWK_SNP" ]] || return 1
  [[ ! -d "\$CLUMP" && ! -d "\$COJO" ]] || return 1
  gwas_post_clump_complete && gwas_post_cojo_complete
}

gwas_post_mark_phase_done(){
  local phase="\$1" status="\${2:-complete}" marker tmp
  case "\$phase" in
    clump) marker="\$CLUMP_DONE" ;;
    cojo) marker="\$COJO_DONE" ;;
    *) echo "ERROR: unknown lead phase: \$phase" >&2; return 2 ;;
  esac
  tmp="\${marker}.tmp.\$\$"
  mkdir -p "\$(dirname "\$marker")"
  {
    printf 'GWAS\tPHASE\tP_LEAD\tLEAD_WINDOW\tCHRS\tSTATUS\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "\$GWAS" "\$phase" "\$P_LEAD" "\$LEAD_WINDOW" "\$CHRS" "\$status"
  } > "\$tmp"
  mv -f "\$tmp" "\$marker"
}

gwas_post_prep_lead_inputs(){
  local refs="\$1" suffix=".tmp.\$\$" tag assoc ma
  rm -f -- "\${QC_PREFIX}".*.cojo_skip.log
  while IFS=\$'\t' read -r _ tag _ assoc ma _; do
    rm -f "\${assoc}\${suffix}" "\${ma}\${suffix}"
  done < "\$refs"
  gwas_post_zcat "\$FINAL" | awk -v FS='\t' -v OFS='\t' -v refs="\$refs" \
    -v suffix="\$suffix" -v default_n="\$GWAS_N" -v p_lead="\$P_LEAD" -v build="\$REF_BUILD" '
    function isnum(x){return x ~ /^[-+]?([0-9]*[.])?[0-9]+([eE][-+]?[0-9]+)?\$/}
    function valid(x){return x!="" && x!="NA" && x!="."}
    function normchr(x){gsub(/^chr/,"",x);x=toupper(x);if(x=="X"||x=="XY"||x=="PAR1"||x=="PAR2")x=23;else if(x=="Y")x=24;else if(x=="MT"||x=="M")x=25;return x}
    function get(name){return name in c ? \$(c[name]) : "NA"}
    BEGIN{
      while((getline line < refs)>0){split(line,a,"\t");chr=a[3];if(chr=="")continue;
        assoc[chr]=a[4] suffix;ma[chr]=a[5] suffix
        print "SNP","CHR","POS","EA","NEA","P" > assoc[chr]
        print "SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P","N" > ma[chr]}
      close(refs)
    }
    NR==1{
      for(i=1;i<=NF;i++){h=toupper(\$i);sub(/^#/,"",h);c[h]=i}
      required[1]="SNP";required[2]="CHR";required[3]="POS";required[4]="EA"
      required[5]="NEA";required[6]="BETA";required[7]="SE";required[8]="P"
      for(i=1;i<=8;i++)if(!(required[i] in c)){print "ERROR: required GWAS column is missing: " required[i] > "/dev/stderr";fatal=1}
      if(fatal)exit 2
      next
    }
    {
      snp=get("SNP");chr=normchr(get("CHR"));pos=get("POS");ea=get("EA");nea=get("NEA")
      if(chr==23 || chr=="XY" || chr=="PAR1" || chr=="PAR2"){
        if(build!=37 && build!=38){print "Missing GRCh build for X/XY" > "/dev/stderr";exit 2}
        par=(build==37 ? ((pos>=60001 && pos<=2699520)||(pos>=154931044 && pos<=155260560)) : ((pos>=10001 && pos<=2781479)||(pos>=155701383 && pos<=156030895)))
        if(chr!=23 && !par){print "Invalid PAR position " pos > "/dev/stderr";exit 2}
        chr=(par ? "XY" : 23)
      }
      beta=get("BETA");se=get("SE");p=get("P");eaf=get("EAF");n=get("N")
      # Filter significant variants before the in-memory ID match.
      if(!(chr in assoc)||pos!~/^[0-9]+\$/||pos+0<=0||!valid(snp)||!valid(ea)||!valid(nea)||!isnum(p)||p+0>p_lead)next
      print snp,chr,pos,ea,nea,p > assoc[chr]
      if(!isnum(beta)||!isnum(se))next
      if(!isnum(n))n=default_n
      print snp,chr,pos,ea,nea,eaf,beta,se,p,n > ma[chr]
    }
  '
  while IFS=\$'\t' read -r _ _ _ assoc ma _; do
    mv -f "\${assoc}\${suffix}" "\$assoc";mv -f "\${ma}\${suffix}" "\$ma"
  done < "\$refs"
}

# GCTA treats only numeric chromosomes up to --autosome-num as usable.  PLINK
# references commonly encode chrX/chrY as X/Y, which makes GCTA silently load
# just one unusable record from an otherwise complete sex-chromosome BIM.  For
# sex chromosomes, make a small per-trait BED containing only the already
# matched COJO candidates and emit numeric chromosome codes (X=23, Y=24).
gwas_post_prepare_gcta_bfile(){
  local source="\$1" chr="\$2" ma="\$3" out="\$4"
  GCTA_BFILE="\$source"
  GCTA_CHR_ARGS=()
  [[ \$chr != XY ]] || chr=25
  if [[ \$COJO_FROM_PFILE == TRUE ]]; then
    gwas_post_cojo_from_pfile "\$source" "\$chr" "\$ma" "\$out"
    return
  fi
  (( chr > 22 )) || return 0
  command -v plink2 >/dev/null 2>&1 || { echo "ERROR: plink2 is required to prepare chr\$chr for GCTA" >&2; return 1; }
  gwas_post_need_file "\${source}.bed"
  gwas_post_need_file "\${source}.bim"
  gwas_post_need_file "\${source}.fam"
  gwas_post_need_file "\$ma"
  rm -f -- "\${out}.bed" "\${out}.bim" "\${out}.fam" "\${out}.log" "\${out}.err"
  run_tool "\$out" plink2 --threads "\$GWAS_TOOL_THREADS" --memory "\$GWAS_PLINK_MEMORY_MB" --bfile "\$source" --extract "\$ma" --make-bed --output-chr 26 --out "\$out"
  gwas_post_need_file "\${out}.bed"
  gwas_post_need_file "\${out}.bim"
  gwas_post_need_file "\${out}.fam"
  GCTA_BFILE="\$out"
  GCTA_CHR_ARGS=(--autosome-num "\$chr")
}

gwas_post_match_lead_inputs(){
  local ref="\$1" cref="\$2" tag="\$3" assoc="\$4" ma="\$5"
  local matched ref_subset n_assoc_before n_assoc_after n_ma_before n_ma_after
  declare -F match_SNP >/dev/null 2>&1 || gwas_clean_load_phef
  rm -f -- "\${QC_PREFIX}.\${tag}.cojo_eaf_excluded.tsv"

  n_assoc_before=\$(awk 'NR>1{n++} END{print n+0}' "\$assoc")
  if (( n_assoc_before > 0 )); then
    ref_subset="\$GWAS_POST_TMP/\${tag}.clump.reference.pvar"
    gwas_post_subset_match_reference "\$ref" "\$assoc" "\$ref_subset" pvar
    matched="\${assoc}.matched.\$\$"
    match_SNP --reference "\$ref_subset" --output "\$matched" \
      --audit "\${QC_PREFIX}.\${tag}.clump_match.tsv" \
      --unmatched "\${QC_PREFIX}.\${tag}.clump_unmatched.tsv" "\$assoc"
    awk -v FS='\t' -v OFS='\t' '
      NR==1{next}
      !((\$1) in best) || (\$6+0)<best[\$1]{best[\$1]=\$6+0;line[\$1]=\$1 OFS \$6}
      END{print "SNP","P";for(snp in line)print line[snp]}' "\$matched" > "\${assoc}.tmp.\$\$"
    mv -f "\${assoc}.tmp.\$\$" "\$assoc"; rm -f "\$matched"
    n_assoc_after=\$(awk 'NR>1{n++} END{print n+0}' "\$assoc")
  else
    rm -f "\${QC_PREFIX}.\${tag}.clump_match.tsv" "\${QC_PREFIX}.\${tag}.clump_unmatched.tsv"
    n_assoc_after=0
  fi

  n_ma_before=\$(awk 'NR>1{n++} END{print n+0}' "\$ma")
  if (( n_ma_before > 0 )); then
    local kind=bim
    [[ \$COJO_FROM_PFILE != TRUE ]] || kind=pvar
    ref_subset="\$GWAS_POST_TMP/\${tag}.cojo.reference.\$kind"
    gwas_post_subset_match_reference "\$cref" "\$ma" "\$ref_subset" "\$kind"
    matched="\${ma}.matched.\$\$"
    match_SNP --reference "\$ref_subset" --output "\$matched" \
      --audit "\${QC_PREFIX}.\${tag}.cojo_match.tsv" \
      --unmatched "\${QC_PREFIX}.\${tag}.cojo_unmatched.tsv" "\$ma"
    gwas_post_prepare_cojo_ma "\$matched" "\$ma" "\${QC_PREFIX}.\${tag}.cojo_eaf_excluded.tsv"
    rm -f "\$matched"
    n_ma_after=\$(awk 'NR>1{n++} END{print n+0}' "\$ma")
  else
    rm -f "\${QC_PREFIX}.\${tag}.cojo_match.tsv" "\${QC_PREFIX}.\${tag}.cojo_unmatched.tsv"
    n_ma_after=0
  fi

  gwas_post_log "reference-ID match \$tag: clump=\$n_assoc_after/\$n_assoc_before cojo=\$n_ma_after/\$n_ma_before"
}

# Keep inputs, QC, receipts and empty-selection markers independent per method.
gwas_post_lead_method() (
  LEAD_RESULT_SUFFIX="\$1"
  CLUMP_R2=0.1
  COJO_WIND=10000
  if [[ "\$LEAD_RESULT_SUFFIX" == 2 ]]; then
    P_LEAD=1e-10
    LEAD_WINDOW=50000000
    CLUMP_KB=50000
    CLUMP_R2=0.01
    COJO_WIND=50000
    CLUMP="\${CLUMP}2"
    COJO="\${COJO}2"
    CLUMP_DONE="\${CLUMP_DONE}2"
    COJO_DONE="\${COJO_DONE}2"
    AWK_SNP="\${AWK_SNP}2"
    QC_PREFIX="\${QC_PREFIX}.method2"
    # Re-read the complete GWAS for the stricter threshold.
    unset GWAS_POST_LEAD_VIEW
  fi
  gwas_post_log "lead method=\${LEAD_RESULT_SUFFIX:-1} P=\$P_LEAD clump-r2=\$CLUMP_R2 clump-kb=\$CLUMP_KB cojo-wind=\$COJO_WIND"
if run_lead; then
  if [[ "\$REPLACE" == TRUE ]] || ! gwas_contract check lead; then
    rm -f -- "\$CLUMP_DONE" "\$COJO_DONE"
  fi
  if gwas_post_lead_done; then
    gwas_post_log "lead SNP discovery exists: \$AWK_SNP"
  else
    lead_t0=\$(date +%s)
    clump_was_done=FALSE
    cojo_was_done=FALSE
    cojo_has_eaf_exclusions=FALSE
    cojo_has_usable_input=FALSE
    clump_has_usable_input=FALSE
    cojo_has_matched_input=FALSE
    cojo_has_empty_selection=FALSE
    if [[ "\$REPLACE" != "TRUE" ]]; then
      gwas_post_clump_complete && clump_was_done=TRUE
      gwas_post_cojo_complete && cojo_was_done=TRUE
    fi
    gwas_post_need_file "\$FINAL"
    labels="\${GWAS_POST_TMP}/labels.\$\$.txt"
    refs="\${GWAS_POST_TMP}/refs.\$\$.tsv"
    : > "\$labels"
    : > "\$refs"

  # 1) Resolve selected reference chromosomes. GWAS coordinates, alleles, and
  # frequencies are never filled from the reference panel.
  while read -r ref lab chr unused; do
    [[ -n "\$ref" ]] || continue
    want_chr "\$chr" "\$CHRS" || continue
    tag=\$(chr_label "\$chr")
    echo "\$tag" >> "\$labels"
    cp="\${CLUMP}/\${tag}"
    jp="\${COJO}/\${tag}"
    assoc="\${cp}.assoc"
    ma="\${jp}.ma"
    if [[ \$COJO_FROM_PFILE == TRUE ]]; then
      cref="\$ref"
    else
      cref=\$(cojo_bfile "\$REFGEN_COJO" "\$chr")
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "\$ref" "\$tag" "\$chr" "\$assoc" "\$ma" "\$cref" >> "\$refs"
  done < <(ref_clump_pfiles "\$REFGEN_CLUMP")
  gwas_post_check_chromosome_coverage lead "\$refs"
  rm -f -- "\${MERGED}.lead.done\${LEAD_RESULT_SUFFIX}"
  if [[ "\$clump_was_done" != "TRUE" ]]; then
    rm -f -- "\$CLUMP_DONE" "\${MERGED}.clumps\${LEAD_RESULT_SUFFIX}"
  fi
  if [[ "\$cojo_was_done" != "TRUE" ]]; then
    rm -f -- "\$COJO_DONE" "\${MERGED}.jma.cojo\${LEAD_RESULT_SUFFIX}" "\${MERGED}.cma.cojo\${LEAD_RESULT_SUFFIX}" "\${MERGED}.ldr.cojo\${LEAD_RESULT_SUFFIX}"
  fi
  rm -rf -- "\$CLUMP" "\$COJO"
  mkdir -p "\$CLUMP" "\$COJO"
  gwas_post_log "prepare P<=\$P_LEAD lead inputs from required SNP/CHR/POS/EA/NEA/BETA/SE/P fields: \$FINAL"
  gwas_post_prep_lead_inputs "\$refs"

  # 2) No-LD top SNP per chromosome/window and per-chromosome tool inputs.
  gwas_post_log "awk distance lead SNPs: \${GWAS_POST_LEAD_VIEW:-\$FINAL} -> \$AWK_SNP"
  gwas_post_zcat "\${GWAS_POST_LEAD_VIEW:-\$FINAL}" | awk -v FS='\t' -v OFS='\t' -v pthr="\$P_LEAD" -v win="\$LEAD_WINDOW" -f <(awk_lead) > "\${AWK_SNP}.tmp.\$\$"
  mv -f "\${AWK_SNP}.tmp.\$\$" "\$AWK_SNP"
  awk -v g="\$GWAS" 'NR==1{next} END{print g"\\t"NR-1}' "\$AWK_SNP" > "\${QC_PREFIX}.awk.nrow.tsv"

  # 3) plink2 --clump and gcta --cojo per chromosome.
  while IFS=\$'\t' read -r ref tag chr assoc ma cref; do
    [[ -n "\$ref" ]] || continue
    cp="\${CLUMP}/\${tag}"
    jp="\${COJO}/\${tag}"
    gwas_post_stage_lead_references "\$ref" "\$cref" "\$assoc" "\$ma"
    ref="\$GWAS_LEAD_CLUMP_REF"
    cref="\$GWAS_LEAD_COJO_REF"
    gwas_post_match_lead_inputs "\$ref" "\$cref" "\$tag" "\$assoc" "\$ma"
    # Inputs were already restricted to P<=P_LEAD before reference matching,
    # which bounds memory independently of the full GWAS size.
    if [[ -s "\${QC_PREFIX}.\${tag}.cojo_eaf_excluded.tsv" ]]; then cojo_has_eaf_exclusions=TRUE; fi
    if [[ "\$clump_was_done" == "TRUE" ]]; then
      gwas_post_log "SKIP plink2 chr\$chr: clump phase already complete"
    elif gwas_post_has_data_rows "\$assoc"; then
      gwas_post_filter_clump_multiallelic "\$ref" "\$tag" "\$assoc"
      if gwas_post_has_data_rows "\$assoc"; then
        clump_has_usable_input=TRUE
        pfile_modifier=()
        [[ -s "\${ref}.pvar" || ! -s "\${ref}.pvar.zst" ]] || pfile_modifier=(vzs)
        pfile_keep=()
        [[ -z "\$REFGEN_KEEP" ]] || pfile_keep=(--keep "\$REFGEN_KEEP")
        run_tool "\$cp" plink2 --threads "\$GWAS_TOOL_THREADS" --memory "\$GWAS_PLINK_MEMORY_MB" --pfile "\$ref" "\${pfile_modifier[@]}" "\${pfile_keep[@]}" --clump "\$assoc" --clump-snp-field SNP --clump-p-field P --clump-p1 "\$P_LEAD" --clump-r2 "\$CLUMP_R2" --clump-kb "\$CLUMP_KB" --out "\$cp"
      else
        gwas_post_log "skip plink2 chr\$chr: all significant IDs are ambiguous in the reference"
      fi
    else
      gwas_post_log "skip plink2 chr\$chr: no SNPs in \$assoc"
    fi

    # 3) gcta --cojo: COJO selection with the chromosome-specific bed/bim/fam reference
    if [[ "\$cojo_was_done" == "TRUE" ]]; then
      gwas_post_log "SKIP gcta chr\$chr: COJO phase already complete"
    elif gwas_post_has_data_rows "\$ma"; then
      cojo_has_usable_input=TRUE
      gwas_post_prepare_gcta_bfile "\$cref" "\$chr" "\$ma" "\${jp}.gcta_ref"
      # A matched SNP can be monomorphic in the reference population. GCTA
      # 1.94.1 can segfault on its zero genotype variance during COJO selection.
      # This floor excludes fixed alleles while retaining rare 1000G variants.
      # Permit the full [0,1] frequency difference, including inputs that carry
      # MAF in the frequency column. Missing/invalid values were filtered above.
      gwas_post_run_cojo "\$jp" "\${QC_PREFIX}.\${tag}.cojo_empty" gcta --thread-num "\$GWAS_TOOL_THREADS" --bfile "\$GCTA_BFILE" "\${GCTA_CHR_ARGS[@]}" \
        --maf 1e-6 --diff-freq 1.0 --cojo-file "\$ma" --cojo-slct --cojo-p "\$P_LEAD" --cojo-wind "\$COJO_WIND" --out "\$jp"
      if [[ "\$GCTA_COJO_HAS_MATCH" == TRUE ]]; then cojo_has_matched_input=TRUE; fi
      if [[ "\$GCTA_COJO_NO_SNPS_SELECTED" == TRUE ]]; then cojo_has_empty_selection=TRUE; fi
    else
      gwas_post_log "skip gcta chr\$chr: no usable SNPs after reference matching/EAF QC in \$ma"
    fi
  done < "\$refs"

    if gwas_post_lead_awk_has_no_rows; then
      rm -f "\$labels" "\$refs"
      rm -rf -- "\$CLUMP" "\$COJO"
      gwas_post_mark_phase_done clump no_significant_variants
      gwas_post_mark_phase_done cojo no_significant_variants
    else
      if [[ "\$clump_was_done" != "TRUE" ]]; then
        concat_chr_outputs "\$CLUMP" "\$MERGED" "\$labels" clumps
        if [[ -s "\${MERGED}.clumps\${LEAD_RESULT_SUFFIX}" ]]; then
          gwas_post_mark_phase_done clump
        elif [[ "\$clump_has_usable_input" != "TRUE" ]]; then
          gwas_post_log "clump complete with no reference-matched significant variants"
          gwas_post_mark_phase_done clump no_reference_matched_variants
        fi
      fi
      if [[ "\$cojo_was_done" != "TRUE" ]]; then
        concat_chr_outputs "\$COJO" "\$MERGED" "\$labels" jma.cojo cma.cojo ldr.cojo
        if [[ -s "\${MERGED}.jma.cojo\${LEAD_RESULT_SUFFIX}" || -s "\${MERGED}.ldr.cojo\${LEAD_RESULT_SUFFIX}" ]]; then
          gwas_post_mark_phase_done cojo
        elif [[ "\$cojo_has_empty_selection" == TRUE ]]; then
          gwas_post_log "COJO complete with no SNPs selected"
          gwas_post_mark_phase_done cojo no_snps_selected
        elif [[ "\$cojo_has_usable_input" != TRUE && "\$cojo_has_eaf_exclusions" == TRUE ]]; then
          gwas_post_log "COJO has no usable significant variants after EAF QC; see \${QC_PREFIX}.*.cojo_eaf_excluded.tsv"
          gwas_post_mark_phase_done cojo no_usable_variants_after_eaf_qc
        elif [[ "\$cojo_has_matched_input" != "TRUE" ]]; then
          gwas_post_log "COJO complete with no reference-matched significant variants"
          gwas_post_mark_phase_done cojo no_reference_matched_variants
        fi
      fi
      rm -f "\$labels" "\$refs"
      if ! gwas_post_clump_complete; then
        echo "ERROR: clump phase did not create \${MERGED}.clumps; retaining \$CLUMP and \$COJO" >&2
        exit 1
      fi
      if ! gwas_post_cojo_complete; then
        echo "ERROR: COJO phase is incomplete for \$GWAS; inspect GCTA logs under \$COJO and EAF QC under \${QC_PREFIX}.*.cojo_eaf_excluded.tsv; retaining \$CLUMP and \$COJO" >&2
        exit 1
      fi
      gwas_post_log "delete lead intermediates: \$CLUMP \$COJO \${MERGED}.cma.cojo\${LEAD_RESULT_SUFFIX}"
      rm -rf -- "\$CLUMP" "\$COJO"
      rm -f -- "\${MERGED}.cma.cojo\${LEAD_RESULT_SUFFIX}"
    fi
    gwas_post_log "lead SNP discovery done in \$((\$(date +%s)-lead_t0)) sec"
  fi
fi

if run_lead; then gwas_contract seal lead; fi

 )

if run_lead; then
  gwas_post_lead_method ""
  gwas_post_lead_method 2
fi

# Plots and significant-hit tables must see this run's completed COJO results.
# Restore the originally requested modules after DO_STEP was narrowed to lead.
DO_STEP="\$PGS_STEPS"
gwas_post_mplot

# PGS depends on the genome-wide .jma.cojo created by the lead/COJO phase, so
# it is deliberately invoked after lead even though it is declared after mplot.
gwas_post_pgs

if [[ ",\$H2_REQUESTED," == *,h2,* || "\$H2_REQUESTED" == all ]]; then
  echo "LDSC [\$GWAS] ref=\$H2_REF_LD weights=\$H2_W_LD"
  h2_args=()
  [[ -z "\$H2_PYTHON" ]] || h2_args+=(--python "\$H2_PYTHON")
  python3 "\$H2_HELPER" h2 --gwas-file "\$FINAL" --trait "\$GWAS" \
    --output-dir "\$(dirname "\$GWAS_DIR")/h2" --sex "\$H2_SEX" \
    --ref-ld-chr "\$H2_REF_LD" --w-ld-chr "\$H2_W_LD" --merge-alleles "\$H2_MERGE_ALLELES" \
    --conda-env "\$H2_CONDA_ENV" --replace "\$REPLACE" "\${h2_args[@]}"
fi

CMD_TOP

		# Workers run via bash; do not require chmod on mounted project drives.
		echo "$cmd"
	}

fi
