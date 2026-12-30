#!/usr/bin/env bash

# Direct CLI help must return before setup, downloads or analysis.
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
	case "${1:-}" in
		-h | --help)
			cat <<'HELP'
Check GWAS stage completion and configure storage for resumable formatting.

Usage (from scripts/):
  source gwas/f/format.resume.sh

Functions:
  gwas_format_resume_prepare, gwas_format_resume_complete
HELP
			exit 0
			;;
	esac
fi

# Batched names identify candidates only. Workers validate dependencies,
# indexes and stage receipts before reuse; a filename never proves completion.
declare -A gwas_resume_done=()

# Read each output directory once, then use in-memory lookups in the main loop.
# Variables below are supplied by format.sh.
# shellcheck disable=SC2154
gwas_format_resume_prepare() {
	local names_file="$1" completed_file trait module
	local -a modules
	gwas_resume_done=()
	[[ "$replace" != TRUE && "$liftOver" != TRUE && "$delete_raw" != TRUE ]] || return 0
	# Protein plots must compare the coordinate-table fingerprint and cohort in
	# their state; names alone would reuse plots made before cis annotation.
	if [[ -n "${prot_names:-}" && ",$step," == *,mplot,* ]]; then return 0; fi
	IFS=',' read -r -a modules <<<"$step"
	for module in "${modules[@]}"; do
		case "$module" in format | thin | magma | lead | mplot) ;; *) return 0 ;; esac
	done
	completed_file=$(mktemp "$dir_cmd/gwas_resume.XXXXXXXX") || return 1
	log "START [resume-check] batch candidate lookup"
	if ! python3 - "$names_file" "$dir_out" "$category" "$dir_clean_arg" "$dir_magma" \
		"$step" "$thin" "$rsid_mode" "$write_sig" "$add_panel" "$jobs" "$project_work" >"$completed_file" <<'PY'
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

(names_file, project, category, clean, magma, step, thin, rsid,
 write_sig, panel, jobs, project_work) = sys.argv[1:]
root = Path(project)
modules = set(step.split(','))

def names(path):
    try:
        # listdir reads names only: no per-file stat, data reads or checksums.
        return set(os.listdir(path))
    except (FileNotFoundError, NotADirectoryError):
        return set()

plots = names(root / 'mplot') if 'mplot' in modules else set()
states = (names(Path(project_work) / category / 'mplot') | names(root / '.project' / category / 'mplot')) if 'mplot' in modules else set()
flags = (names(Path(project_work) / category / 'mplot' / 'flag') | names(root / '.project' / category / 'mplot' / 'flag')) if 'mplot' in modules else set()
shared_magma = names(magma) if magma else None

def complete(trait):
    gwas_dir = Path(clean) if clean else root / category / trait / 'gwas'
    files = names(gwas_dir)
    if trait + '.gz' not in files or not {trait + '.gz.tbi', trait + '.gz.csi'} & files:
        return False
    if 'format' in modules and rsid == 'TRUE':
        if trait + '.rsid.done' not in names(gwas_dir.parent / 'qc'):
            return False
    if thin == 'TRUE' and modules & {'format', 'thin', 'mplot'}:
        required = {trait + '.thin.gz', trait + '.thin.gz.tbi'}
        if modules & {'format', 'thin'}:
            required.add(trait + '.thin.gz.done')
        if not required <= files:
            return False
    if 'magma' in modules or ('mplot' in modules and panel == 'magma'):
        gene_files = shared_magma if shared_magma is not None else names(gwas_dir.parent / 'magma')
        if not {'magma.done', trait + '.genes.out', trait + '.genes.raw'} <= gene_files:
            return False
    if 'lead' in modules:
        # Both markers are written only after their phase succeeds, including
        # valid empty selections that have no .jma.cojo/.clumps result table.
        if not {trait + '.awk.snp', trait + '.clump.done', trait + '.cojo.done'} <= files:
            return False
        if {'clump', 'cojo'} & files:
            return False
    if 'mplot' in modules:
        if not {trait + '.png', '0flag.tsv'} <= plots:
            return False
        if trait + '.state' not in states or trait + '.tsv' not in flags:
            return False
        if write_sig == 'TRUE' and trait + '.sig.txt' not in plots:
            return False
    return True

with open(names_file) as source:
    traits = [line.rstrip('\n') for line in source if line.strip()]
with ThreadPoolExecutor(max_workers=min(int(jobs), 8)) as pool:
    for trait, done in zip(traits, pool.map(complete, traits)):
        if done:
            print(trait)
PY
	then
		rm -f -- "$completed_file"
		return 1
	fi
	while IFS= read -r trait; do
		[[ -z "$trait" ]] || gwas_resume_done["$trait"]=1
	done <"$completed_file"
	rm -f -- "$completed_file"
}

gwas_format_resume_complete() {
	return 1 # Always route candidates through the per-stage worker validators.
}

# Variables are provided by the format.sh coordinator.
# shellcheck disable=SC2154

# Configure paths cheaply. Copy/cache work starts only for the first GWAS that
# failed the existing completion check, so a finished project remains fast.
gwas_storage_configure() {
	local key
	local_io=${local_io^^}
	case "$local_io" in
		AUTO)
			local_io=FALSE
			if [[ ${submit:-local} == local ]] && grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null; then
				local_io=TRUE
			fi ;;
		TRUE|FALSE) ;;
		*) echo 'ERROR: --local-io must be AUTO, TRUE, or FALSE' >&2; return 2 ;;
	esac
	gwas_storage_ready=FALSE
	lead_ref_cache="$project_work/$category/lead_reference"
	[[ "$local_io" == TRUE ]] || return 0
	local_cache_root=$(realpath -m "${local_cache_arg:-${DIR_RUNTIME_TMP}/gwas-cache-$UID/format}")
	lead_ref_cache="$local_cache_root/references/lead"
	# Full clump/COJO panels are staged lazily by workers, after build detection
	# and candidate selection. This also handles --grch auto and empty traits.
	key=$(printf '%s\n%s\n' "$(realpath -m "$dir_out")" "$category" | sha256sum | cut -c1-20)
	local_project_cache="$local_cache_root/projects/$key"
	: "${GWAS_POST_TMP_BASE:=${DIR_RUNTIME_TMP}/gwas-post-$UID/$key/$step_key}"
	GWAS_POST_TMP_BASE=$(realpath -m "$GWAS_POST_TMP_BASE")
	legacy_rsid_cache=""
	if [[ "$rsid_cache_explicit" == FALSE ]]; then
		legacy_rsid_cache="$rsid_cache"
		rsid_cache="$local_project_cache/rsid"
	fi
	log "Local I/O: scratch=$GWAS_POST_TMP_BASE rsid-cache=$rsid_cache references=$local_cache_root/references"
}

gwas_storage_prepare() {
	[[ "$local_io" == TRUE && "$gwas_storage_ready" != TRUE ]] || return 0
	local helper="${SCRIPT_PATH%/*}/f/format.storage.py" result
	local -a staged inputs
	mkdir -p "$GWAS_POST_TMP_BASE" "$local_cache_root"
	if has_step format && [[ "$rsid_mode" == TRUE && -n "$legacy_rsid_cache" ]]; then
		python3 "$helper" seed-rsid --source "$legacy_rsid_cache" --target "$rsid_cache" || return
	fi
	if wants_magma; then
		result=$(python3 "$helper" stage --root "$local_cache_root/references" \
			"${magma_ref}.bed" "${magma_ref}.bim" "${magma_ref}.fam" "$synonyms") || return
		mapfile -t staged <<<"$result"
		magma_ref="${staged[0]%.bed}"
		synonyms="${staged[3]}"
	fi
	if { has_step format && [[ "$hm3_mode" == TRUE || "$thin" == TRUE ]]; } || has_step thin || has_step mplot; then
		inputs=("$hm3_file")
		if [[ -n "$hm3_pos" && "$grch" == auto ]]; then
			inputs+=("${hm3_pos//\{grch\}/37}" "${hm3_pos//\{grch\}/38}")
		elif [[ -n "$hm3_pos" ]]; then
			inputs+=("${hm3_pos//\{grch\}/$grch}")
		fi
		result=$(python3 "$helper" stage --root "$local_cache_root/references" "${inputs[@]}") || return
		mapfile -t staged <<<"$result"
		hm3_file="${staged[0]}"
		[[ -z "$hm3_pos" ]] || hm3_pos="${staged[1]%/*}/${hm3_pos##*/}"
	fi
	gwas_storage_ready=TRUE
}
