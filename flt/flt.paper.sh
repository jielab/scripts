#!/usr/bin/env bash
# The review workflow only consumes completed main/ estimates. No manuscript on run.
set -euo pipefail
case "${1:-help}" in
  help|-h|--help)
    cat <<'HELP'
FLT paper  |  Educational attainment and drinks

  ./flt.paper.sh focus --figures-only --submit local        # Only read paper/main and paper/noncog
  ./flt.paper.sh focus --geno /work/sph-huangj/data/gen/ygb/38/imp.LIFT --submit hpc --queue 38 --cores 8
  ./flt.paper.sh highlights --dir-output /work/sph-huangj/analysis/flt
  ./flt.paper.sh run --adjustments none --joint-gwas required --queue 38 --cores 4
  ./flt.paper.sh review --exact-ratings required
  ./flt.paper.sh run --plan-only

  highlights   Recheck an existing Source_Data.zip and draw into paper/review, no upstream rerun
  run       Tables, transfer files and GWAS graphical abstract
  review    Same focused package as run
  tables    Compact workbooks and aggregate archives only
  pooled    Original 5 + 9 pooled plots without the legacy workbook dump

  --dir-output DIR    FLT project containing main/ (default $ANALYSIS_ROOT/flt)
  --panel NAME        Optional check against the recorded analysis panel
  --cores N           Total CPUs on one host [6], --jobs-N is an alias
  --queue Q           LSF queue [38]       --submit auto|local|hpc
  --adjustments none                      Marginal GWAS only (default for run/review/tables)
  --joint-gwas auto|required|off           Use existing marginal LDSC matrices [auto]
  --exact-ratings auto|required|off        Optional WebQ check [off]
  --plan-only or --dry-run                  Show the plan without submitting
  --check-inputs                            Verify the aggregate inputs only

  For a NEW upstream study use ./flt.sh run --adjustments none.
  Existing explicit each, nhb, each,nhb, fig1..fig5 and supplement modes remain available.
  Do not request nhb if you only want the review package.
HELP
    exit 0;;
esac
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export FLT_SHARED="${FLT_SHARED:-$here/../0f}"
case "$1" in
  fig[1-5]|supplement)
    source "$here/f/entry.sh";;
  pooled)
    shift
    for stage in fig1 fig2 fig3 fig4 fig5 supplement; do
        bash "$here/flt.paper.sh" "$stage" "$@"
    done
    exit 0;;
  focus|run|review|tables|highlights|each|nhb|each,nhb) ;;
  *) echo "Unknown paper action $1. See ./flt.paper.sh --help" >&2; exit 2;;
esac
# Portable review uses only the aggregate ZIP, with no cluster setup.
if [[ "$1" != highlights && " $* " != *" --figures-only "* ]]; then
    if [[ -f "$FLT_SHARED/workflow_env.sh" ]]; then
        source "$FLT_SHARED/workflow_env.sh"
        workflow_select_submit "$@"
    fi
    # A preview is metadata-only and is also available on a workstation without R.
    if [[ " $* " == *" --plan-only "* || " $* " == *" --dry-run "* ]]; then
        export WORKFLOW_NEEDS_R=0 PYTHON_BIN="${PYTHON_BIN:-$(command -v python3)}"
    fi
    if [[ -f "$FLT_SHARED/0os.sh" ]]; then source "$FLT_SHARED/0os.sh"; fi
fi
py="${FLT_PYTHON:-${LE8_PYTHON:-python3}}"
managed="${FLT_SOFTWARE_DIR:-${DIR_SOFTWARE:-/work/sph-huangj/software}/flt}/resources/publication-python/bin/python"
if [[ -x "$managed" ]]; then py="$managed"; fi
if ! command -v "$py" >/dev/null 2>&1; then py=python3; fi
export R_DATATABLE_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
case "$1" in
  focus) shift; exec "$py" "$here/nhb/run.py" "$@" ;;
  highlights) shift; exec "$py" "$here/paper/highlights.py" "$@" ;;
  each|nhb|each,nhb) exec "$py" "$here/article/publish.py" "$@" ;;
  *) exec "$py" "$here/paper/run.py" "$@" ;;
esac
