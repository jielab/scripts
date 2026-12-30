#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Run the configured SMR AppImage on a host without FUSE.

Usage (from scripts/):
  flt/f/smr_launcher.sh SMR_ARGS...
SCRIPT_HELP
    exit 0
fi
set -euo pipefail
# Official SMR 1.4.3 is an AppImage. WSL and batch nodes may not allow FUSE.
export APPIMAGE_EXTRACT_AND_RUN=1
exec "$(dirname -- "${BASH_SOURCE[0]}")/smr.AppImage" "$@"
