#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Launch Rscript using local R or the configured HPC R and libraries.

Usage (from scripts/):
  0f/0os.r.sh SCRIPT.R [R arguments]

Environment:
  OS_RSCRIPT_HPC
SCRIPT_HELP
    exit 0
fi
# Single OS-specific R launcher. Environment changes stay in this subprocess.
set -e
os_r_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$os_r_dir/0os.sh"
if [[ $submit == hpc ]]; then
    os_r_setup
    exec "$OS_RSCRIPT_HPC" "$@"
fi
exec Rscript "$@"
