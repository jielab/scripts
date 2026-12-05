#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Run SMR and HEIDI on the configured food-liking and outcome GWAS, by tissue.

Usage (from scripts/):
  bash flt/f/s4_2_flt_smr.sh

Environment:
  FLT_OUT, FLT_TMP, FLT_SMR_TISSUES, FLT_EQTLGEN, FLT_GTEX, FLT_PAIR_FLT, FLT_PAIR_BRAIN,
  FLT_SMR, MR_LD_PREFIX, FLT_SMR_INPUT
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
root="$FLT_OUT/04smr"
run_dir="${FLT_TMP:-$root}/smr"
log_dir="$FLT_OUT/04smr/logs"
mkdir -p "$run_dir" "$log_dir" "$root"
read -ra tissues <<< "${FLT_SMR_TISSUES-eQTLGen Whole_Blood}"
printf '%s\n' "${tissues[@]}" > "$run_dir/tissues.txt"
for tissue in "${tissues[@]}"; do
    ref=$FLT_EQTLGEN
    if [[ $tissue == Whole_Blood ]]; then ref=$FLT_GTEX; fi
    for trait in "$FLT_PAIR_FLT" "$FLT_PAIR_BRAIN"; do
        prefix="$run_dir/${tissue}-${trait}"
        rm -f "$prefix.smr"
        "$FLT_SMR" --bfile "$MR_LD_PREFIX" --gwas-summary "$FLT_SMR_INPUT/$trait.ma" \
            --beqtl-summary "$ref" --out "$prefix" --cis-wind 2000 --peqtl-smr 5e-8 \
            --heidi-max-m 20 --diff-freq 0.20 --diff-freq-prop 0.05 --thread-num "$WORKFLOW_CORES" \
            > "$log_dir/${tissue}-${trait}.out" 2>&1
        [[ -s "$prefix.smr" ]] || { echo "Missing SMR output: $prefix.smr" >&2; exit 1; }
    done
done
"$FLT_PYTHON" "$FLT_CODE/collect_smr.py" "$run_dir" "$root"
