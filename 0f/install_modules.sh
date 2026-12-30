#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Load the environment modules named in INSTALL_MODULES for an explicit installation.

Usage (from scripts/):
  source 0f/install_modules.sh

Environment:
  INSTALL_MODULES, INSTALL_MODULES_LOADED
SCRIPT_HELP
    exit 0
fi
# Source only from explicit installers. Preserve the caller's loaded modules.
# Example: INSTALL_MODULES='gcc/12.2.0 cmake/3.28.1' ./install.sh run
if [[ -n ${INSTALL_MODULES:-} && ${INSTALL_MODULES_LOADED:-} != "$INSTALL_MODULES" ]]; then
    if ! type module >/dev/null 2>&1 && [[ -r /etc/profile.d/modules.sh ]]; then
        source /etc/profile.d/modules.sh
    fi
    if ! type module >/dev/null 2>&1; then
        echo 'INSTALL_MODULES was set but the HPC module command is unavailable.' >&2
        return 2
    fi
    read -r -a install_module_names <<< "$INSTALL_MODULES"
    module load "${install_module_names[@]}" || return
    export INSTALL_MODULES_LOADED="$INSTALL_MODULES"
    unset install_module_names
fi
