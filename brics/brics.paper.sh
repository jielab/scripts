#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
BRICS paper: integrated figures, tables and graphical abstract.

Usage:
  ./brics.paper.sh run [options]
  ./brics.paper.sh check-prsformer [--analysis-root DIR] [--config FILE] [--traits CSV]

Read-only check:
  check-prsformer                 Read existing 4.prsformer predictions even without a BRICS cohort.
                                  export_ok verifies the export only. ready also matches the existing BRICS cohort.
                                  Formal evaluation rechecks the new BRICS roster and outcomes.
                                  Reads no private TEST outcomes. Trains nothing and submits no jobs.

Article output:
  paper/BRICS/                    Graphical abstract, 1 + 11 tables, 5 + 10 figures, source data.
  brics_Tables.xlsx               PRSformer_status and PRSformer comparison sheets in paper/BRICS/.
  Default                         height,ldl,t2dm. The joint report runs after all three jobs succeed.
  Single trait                    Per-trait source workbooks only, no partial joint report.

Source modules:
  run                             Summarize saved primary fits on the frozen test cohort. Write
                                  Fig1-Fig5 and Figs1-Figs3 in the same order for each trait.

Figures:
  Fig1                            Block PRS density map and cumulative TRAIN score-variance share.
  Fig2                            Single discovery GWAS: genome-wide PRS-CS vs regional models.
  Fig3                            Four-panel block.stack vs PRS-CSx and DiscoDivas on the same people.
                                  Missing joint panels are recorded for inapplicable traits.
  Fig4                            Twin counts, zero-donor coverage and performance by donor support.
  Fig5                            Matched predictions, regional combination and supported-sample refit.
  Figs1, Figs2, Figs3              Calibration, signed regional coefficients, individual error forecasts.
                                  Figs1 includes PRSformer status, eligible paired results and calibration.
                                  Comparator minus PRSformer in prsformer_comparison.tsv.
                                  Read 4.prsformer/{main,tmp,qc} in place. No PRSformer retraining.

Inputs and outputs:
  Input                           <analysis-root>/main/<trait>/ completed primary fits from brics.sh run.
  Figures                         <analysis-root>/paper/<trait>/{Fig1..Fig5,Figs1..Figs3}.png
  Source workbooks                Same directory and stem with .out.xlsx; one workbook per PNG.
  Jobs and logs                   <analysis-root>/paper/jobs/ and <analysis-root>/paper/logs/.
  Re-running run rebuilds the figure/workbook pairs from the saved models and evaluation data.

Options:
  --traits CSV                    Trait names [configured height,ldl,t2dm].
  --analysis-root DIR             Root containing main/ and paper/ [ANALYSIS_ROOT/brics or config].
  --config FILE                   Paths, bootstrap and plotting inputs [config/brics.yml].
  --grch 38                       Target genome build [38].
  --submit auto|local|hpc         Select local execution or LSF [auto].
  --queue NAME                    LSF CPU queue [shared HPC_CPU_QUEUE or 33].
  --cores N                       Per-job CPU budget [shared workflow default].
  --wait TRUE|FALSE               Wait for submitted LSF jobs [FALSE].
  --replace TRUE|FALSE            Shared scheduler option [FALSE]; each paper job regenerates figures.
  --plan-only                     Write the per-trait jobs without rendering or submitting.
  -h, --help                      Show this help.

Examples:
  ./2.csx.sh run --traits height,ldl,t2dm --cs-controls TRUE --wait TRUE
  ./brics.sh run --traits height,ldl,t2dm --wait TRUE
  ./brics.paper.sh run --traits height,ldl,t2dm --wait TRUE
  ./brics.paper.sh run --traits ldl --analysis-root /work/sph-huangj/analysis/brics
  ./brics.paper.sh run --plan-only
  ./brics.paper.sh run
HELP
}
case "${1:-}" in ""|help) usage;exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage;exit 0;; esac; done
exec bash "$root/f/run_entry.sh" paper "$@"
