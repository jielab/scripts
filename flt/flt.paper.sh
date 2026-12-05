#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in
  ""|-h|--help|help)
    cat <<'HELP'
FLT | Publication figures and tables from the recorded analysis panel

Usage:
  ./flt.paper.sh run|STAGE [options]

Modules:
  run                          Render all outputs using the run and trait registry for this panel.
  fig1, fig2, fig3, fig4, fig5  Select an individual main figure.
  tables | supplement          Build the corresponding publication tables or supplement.

Options:
  --panel available|primary|extended   Select the analysis panel.
  --dir-output DIR                     Set the analysis output directory.
  --paper-per-outcome K                Main-figure pairs per outcome [3]; 0 shows all.
  --queue NAME --cores N               LSF queue and per-job CPUs.
  --dry-run | --plan-only              Inspect the execution plan.

Outputs:
  paper/main/ holds Fig1–Fig5, FigS1–FigS9, Table1.xlsx and Supplementary_Tables.xlsx.

Examples:
  ./flt.paper.sh run --plan-only
  ./flt.paper.sh run --panel primary
HELP
    exit 0;;
esac
source "$(dirname -- "${BASH_SOURCE[0]}")/f/entry.sh"
