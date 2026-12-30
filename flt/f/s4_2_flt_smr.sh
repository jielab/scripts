#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Run SMR and HEIDI on the configured food-liking and outcome GWAS, by tissue.

Usage (from scripts/):
  bash flt/f/s4_2_flt_smr.sh

Environment:
  FLT_OUT, FLT_TMP, FLT_SMR_TISSUES, FLT_EQTLGEN, FLT_GTEX, FLT_PAIR_FLT, FLT_PAIR_BRAIN,
  FLT_SMR, FLT_MR_LD_PREFIX, FLT_SMR_INPUT, FLT_BRAINMETA (resolved cortex BESD prefix)
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
root="$FLT_OUT/04smr"
run_dir="${FLT_TMP:-$root}/smr"
log_dir="$FLT_OUT/04smr/logs"
mkdir -p "$run_dir" "$log_dir" "$root"
read -ra tissues <<< "${FLT_SMR_TISSUES-eQTLGen Whole_Blood}"
true > "$run_dir/tissues.txt"
status="$root/panel-status.tsv"
printf 'Tissue\tTrait\tStatus\n' > "$status.partial"
passed=0
for tissue in "${tissues[@]}"; do
    case "$tissue" in
        eQTLGen) ref=$FLT_EQTLGEN ;;
        Whole_Blood) ref=$FLT_GTEX ;;
        BrainMeta_Cortex) ref=${FLT_BRAINMETA:?Missing brain BESD prefix} ;;
        *) echo "Unknown SMR tissue $tissue" >&2; exit 2 ;;
    esac
    panel_ok=1
    for trait in "$FLT_PAIR_FLT" "$FLT_PAIR_BRAIN"; do
        prefix="$run_dir/${tissue}-${trait}"
        rm -f "$prefix.smr"
        rc=0
        "$FLT_PYTHON" "$FLT_CODE/smr_fit.py" --reference "$ref" --gwas "$FLT_SMR_INPUT/$trait.ma" \
            --output "$prefix" --log "$log_dir/${tissue}-${trait}.out" || rc=$?
        if (( rc == 42 )); then
            printf '%s\t%s\tfrequency_QC_failed\n' "$tissue" "$trait" >> "$status.partial"
            panel_ok=0
            continue
        elif (( rc != 0 )); then
            printf '%s\t%s\texecution_failed\n' "$tissue" "$trait" >> "$status.partial"
            mv "$status.partial" "$status"
            exit "$rc"
        fi
        [[ -s "$prefix.smr" ]] || { echo "Missing SMR output: $prefix.smr" >&2; exit 1; }
        printf '%s\t%s\tcompleted\n' "$tissue" "$trait" >> "$status.partial"
    done
    if (( panel_ok )); then
        printf '%s\n' "$tissue" >> "$run_dir/tissues.txt"
        passed=$((passed + 1))
    fi
done
mv "$status.partial" "$status"
(( passed > 0 )) || exit 42
"$FLT_PYTHON" "$FLT_CODE/smr_prepare.py" collect-smr "$run_dir" "$root"
