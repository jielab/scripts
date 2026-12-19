#!/usr/bin/env bash
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case "${1:-}" in
    ""|-h|--help|help)
        cat <<'HELP'
BRICS: create or update the analysis environment.

Usage:
  ./install.sh run|create|update [options]

Modules:
  run | create                    Create the brics Conda environment from env.yml.
  update                          Update the existing brics environment.

Options:
  -h, --help                      Show this help.

Examples:
  ./install.sh run
  ./install.sh update
HELP
        exit 0 ;;
    all) echo 'Use run; see -h.' >&2; exit 2 ;;
    run) shift; set -- create "$@" ;;
esac
case ${1:-create} in
    -h|--help) echo 'Usage: bash install.sh [create|update]. Creates/updates conda env brics; Optional deep/PRSformer GPU dependencies are separate.';exit 0 ;;
    create|update) action=${1:-create} ;;
    *) echo 'Use create or update' >&2;exit 2 ;;
esac
source "$ROOT/../0f/install_modules.sh"
if [[ $action == create ]] && bash "$ROOT/f/check_install.sh"; then
    echo '[REUSE] Current runtime satisfies BRICS requirements; retain BRICS_PYTHON/PATH for analysis.'
    exit 0
fi
if command -v mamba >/dev/null 2>&1; then manager=mamba
elif command -v conda >/dev/null 2>&1; then manager=conda
else echo 'Load conda or mamba, then rerun install.sh.' >&2;exit 2
fi
if [[ $action == create ]] && "$manager" run -n brics python -c 'import sys' >/dev/null 2>&1; then
    if env -u BRICS_PYTHON -u BRICS_RSCRIPT "$manager" run -n brics bash "$ROOT/f/check_install.sh"; then
        echo '[REUSE] Existing brics environment passes all base dependency checks'
        exit 0
    fi
    action=update
fi
"$manager" env "$action" -f "$ROOT/env.yml"
echo 'Activate brics, then run: bash f/check_install.sh'
echo 'Set BRICS_PYTHON to this environment python if it is outside the standard paths.'
