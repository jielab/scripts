#!/usr/bin/env bash
if [[ ${BASH_SOURCE[0]} == "$0" && ( $# == 0 || ${1:-} == -h || ${1:-} == --help ) ]]; then
    cat <<'SCRIPT_HELP'
Derive the displayed scheduler label for a paper entry point.

Usage (from scripts/):
  source 0f/paper_name.sh

Functions:
  workflow_paper_name
SCRIPT_HELP
    exit 0
fi
# All paper jobs use the entry filename plus its module, without option values.
workflow_paper_name() {
    local entry=${1##*/}; shift
    local action=
    [[ ${1:-} == -* || -z ${1:-} ]] || action=$1
    local name=${entry%.sh}
    case "$action" in ""|run|paper) ;; *) name+=.$action ;; esac
    name=${name//[^a-zA-Z0-9_.-]/_}
    export WORKFLOW_JOB_NAME=${name:0:120}
}
