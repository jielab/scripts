#!/usr/bin/env bash

# Standalone help must return before runtime setup or dispatch.
if [[ ${BASH_SOURCE[0]} == "$0" && ( ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'QUICKSTART_HELP'
Check GU worker resource settings before computation.

Usage (from scripts/):
  source gu/f/resource_guard.sh

Functions:
  gu_resource_guard
QUICKSTART_HELP
    exit 0
fi
# The scheduler and OS enforce resource policy. No extra process memory cap.
gu_resource_guard() {
    export GU_RESOURCE_GUARD=auto
}
