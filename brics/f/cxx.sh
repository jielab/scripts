#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Run the configured LD C++ compiler with OpenMP and zstd settings.

Usage (from scripts/):
  brics/f/cxx.sh COMPILER_ARGS...

Environment:
  LD_ZSTD_PREFIX, LD_CXX
QUICKSTART_HELP
    exit 0
fi
set -euo pipefail
args=()
if [[ -n ${LD_ZSTD_PREFIX:-} ]]; then
    args+=("-I$LD_ZSTD_PREFIX/include" "-L$LD_ZSTD_PREFIX/lib" "-Wl,-rpath,$LD_ZSTD_PREFIX/lib")
fi
exec "${LD_CXX:-g++}" "${args[@]}" "$@" -pthread -fopenmp

