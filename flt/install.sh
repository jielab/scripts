#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in
 ""|help|-h|--help)
   cat <<'HELP'
FLT | Check or install study dependencies

Usage:
  ./install.sh check|run [options]

Modules:
  check                        Validate the selected Python/R environment and executables on this host.
  run                          Reuse working tools and install missing software. HPC submits offline R installation.

Options:
  --design integrated|gwas     Integrated design or genetics only.
  --queue NAME                 Queue for scheduled installation.
  --dry-run | --plan-only      Preview without installing.

Examples:
  ./install.sh check --design integrated
  ./install.sh run --design gwas
HELP
   exit 0;;
 --check) shift; set -- check "$@";;
 run|check) ;;
 *) exit 2;;
esac
source "$(dirname -- "${BASH_SOURCE[0]}")/../0f/install_modules.sh"
source "$(dirname -- "${BASH_SOURCE[0]}")/f/entry.sh"
