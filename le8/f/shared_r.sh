#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Run the selected R script through the shared LE8 R launcher.

Usage (from scripts/):
  le8/f/shared_r.sh SCRIPT.R [arguments]
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/../.." && pwd -P)
exec bash "$root/0f/0os.r.sh" "$@"
