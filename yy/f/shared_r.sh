#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Run an R worker through the shared local or HPC R launcher.

Usage (from scripts/):
  yy/f/shared_r.sh SCRIPT.R [arguments]
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/../.." && pwd -P)
exec bash "$root/0f/0os.r.sh" "$@"
