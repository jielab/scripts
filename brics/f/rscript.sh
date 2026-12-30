#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Forward an R script and its arguments to the shared R launcher.

Usage (from scripts/):
  bash brics/f/rscript.sh SCRIPT.R [arguments]
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
shared=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../0f" && pwd -P)
exec bash "$shared/0os.sh" "$@"
