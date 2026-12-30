#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-help} in
  figures) shift; exec "${ALLELE_PYTHON:-python3}" "$here/f/article_plots.py" "$@" ;;
  run|article|report|paper|ng|each|each,ng|manuscript) shift ;;
  -h|--help|help|--help-full) set -- --help ;;
  *) echo 'Use ./allele3.paper.sh run, figures Source_Data, or -h' >&2; exit 2 ;;
esac
exec bash "$here/allele3.sh" paper "$@"
