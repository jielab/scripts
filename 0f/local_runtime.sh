#!/usr/bin/env bash

# Display standalone help before loading runtimes or scheduling work.
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'PUBLIC_ENTRY_HELP'
Locate a local project interpreter without activating an environment.

Usage (from scripts/):
  source 0f/local_runtime.sh

Functions:
  workflow_local_runtime

Environment:
  OS_GU_CONDA, DIR_SOFTWARE
PUBLIC_ENTRY_HELP
    exit 0
fi
# Locate an existing local runtime without activation, installation or imports.
# Callers retain explicit CLI/environment overrides before using this fallback.
workflow_local_runtime() {
    local environment=$1 executable=$2 fallback=$3 base prefix
    for base in "${OS_GU_CONDA:-}" "${DIR_SOFTWARE:-}/anaconda3" \
                "$HOME/anaconda3" "$HOME/miniforge3" "$HOME/miniconda3"; do
        [[ -n $base ]] || continue
        prefix=$base
        [[ -z $environment ]] || prefix=$base/envs/$environment
        if [[ -x $prefix/bin/$executable ]]; then
            printf '%s\n' "$prefix/bin/$executable"
            return 0
        fi
    done
    printf '%s\n' "$fallback"
}
