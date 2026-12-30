#!/usr/bin/env bash

# Display standalone help before loading runtimes or scheduling work.
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'PUBLIC_ENTRY_HELP'
Shared input path inventory

Usage:
  ./check_paths.sh --project NAME [options]

Main options:
    --project NAME  all|allele3|brics|gu|gwas|ld|le8|metag [all]
    --chr LIST      autosome [1-22], X (non-PAR), XY (PAR)
    --pgs CSV       LE8 score labels [all six outcomes]
    --pgs-format csx|cojo|top  LE8 score method [csx]
    --dir-pgs DIR   Exact method directory [DIR_GEN/ygb/38/pgs/csx]
    --json          Print machine-readable results

Checks file presence without reading genotype contents or submitting jobs.
Module-specific input validation is still required.

Examples:
    ./check_paths.sh --project all
    ./check_paths.sh --project brics --json
    ./check_paths.sh --project le8 --pgs cvd_afib,cvd_cad
PUBLIC_ENTRY_HELP
    exit 0
fi
# Cheap transfer inventory. Does not submit jobs, open genotype contents or create output directories.
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$ROOT/0os.sh"
workflow_args "$@"; set -- "${WORKFLOW_ARGS[@]}"
exec "${SHARED_PYTHON:-python3}" "$ROOT/check_paths.py" "$@"
