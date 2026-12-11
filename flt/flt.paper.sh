#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in
  ""|-h|--help|help)
    cat <<'HELP'
FLT | Publication figures and tables from the recorded analysis panel

Usage:
  ./flt.paper.sh each,nhb --paper-Y edu
  ./flt.paper.sh run|STAGE [options]

Modules:
  nhb [--paper-Y edu]         Build flt_Main, flt_Supp, source workbook, 5 main and 7 supplementary figures.
  each | each,nhb             Render separate reports for selected outcomes.
  each,nhb uses the active run and its sweet results; LSF automatically waits for completion.
  Optional historical sources: --source-book XLSX or --archive.
  --output-dir DIR --jobs-N N --brain-run DIR --sweet-run DIR --ag2-scores TSV are supported.
  run retains the original pooled panel publication workflow.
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
case "$1" in
  nhb|each|each,nhb)
    here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
    if [[ -f "$here/../0f/0os.sh" ]]; then
      source "$here/../0f/0os.sh"
    fi
    py=${FLT_PYTHON:-python3}
    if [[ -z ${FLT_PYTHON:-} && -x ${LE8_PYTHON:-/nonexistent} ]];then py=$LE8_PYTHON;fi
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    managed="${FLT_SOFTWARE_DIR:-${DIR_SOFTWARE:-/nonexistent}/flt}/resources/publication-python/bin/python"
    if [[ -x $managed ]];then py=$managed;fi
    exec "$py" "$here/article/publish.py" "$@" ;;
esac
source "$(dirname -- "${BASH_SOURCE[0]}")/f/entry.sh"
