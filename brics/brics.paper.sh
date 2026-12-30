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

Reports:
  paper/synthesis/                Current run: paired comparisons, pointwise intervals, architecture,
                                  ablation, available controls and PDF/PNG figures.
  paper/summary/                  Cumulative status.tsv, performance.tsv and contrasts.tsv.
                                  New traits append. Successful reruns replace that trait's rows.
                                  Skipped reruns keep the previous complete report.
  paper/<trait>/                  index.tsv, aggregate statistics and the applicable PNG/XLSX pairs.
  paper/BRICS/                    Original manuscript template only when height, ldl and t2dm
                                  have both independent and joint models plus evidence controls.
  Fig1                            TRAIN block-score variance from independent CS or auto-META.
  Fig2, Fig4, Fig5, Figs2, Figs3  Independent CS models, matching and support analyses if fitted.
  Fig3                            Multi-ancestry prediction from available CSx panels.
  Figs1                           Calibration and compatible PRSformer predictions.
  PRSformer                       Read 4.prsformer outputs in place. No training.
  Jobs and logs                   <analysis-root>/paper/jobs/ and <analysis-root>/paper/logs/.

Options:
  --traits CSV                    Trait names [discover base traits in the selected root].
  --dir-gwas DIR                  Trait discovery root, alias --dir-weights.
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
  ./brics.paper.sh run --submit hpc --queue 38 --wait TRUE
  ./brics.paper.sh run --plan-only
  ./brics.paper.sh run --traits ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
  ./brics.paper.sh run --dir-gwas /work/sph-huangj/data/gwas/main/common --wait TRUE
  ./brics.paper.sh check-prsformer --traits ad,cvd_cad,mdd
HELP
}
case "${1:-}" in ""|help) usage;exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage;exit 0;; esac; done
exec bash "$root/f/run_entry.sh" paper "$@"
