#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-help} in
    run|article|report|paper|ng|each|each,ng|manuscript) shift ;;
    figures) shift; set -- --results "${1:?Supply main/three/results}" "${@:2}" ;;
    help|-h|--help|--help-full) set -- --help ;;
    legacy) shift; exec bash "$here/allele3.sh" legacy paper "$@" ;;
    *) echo "Use ./allele3.paper.sh run or -h" >&2;exit 2 ;;
esac
exec bash "$here/f/three.sh" paper "$@"
