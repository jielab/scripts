#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
DiscoDivas: fit the four-ancestry comparator from shared discovery weights.

Usage:
  ./3.disco.sh run [options]

Modules:
  run | disco                     Score the four published PRS-CSx channels and fit DiscoDivas.

Inputs and outputs:
  Input                           <root>/<trait>/pgs/brics/manifest.tsv and target ancestry PCs.
                                  Requires EUR, AFR, EAS, SAS. Extra AMR scores stay available.
  Output                          <analysis-root>/main/<trait>/disco/ and predictions.tsv.gz.

Options:
  --traits CSV                    Traits to fit [configured height,ldl,t2dm].
  --dir-weights DIR               Weights root [DIR_GWAS/main/common]. Alias --dir-gwas.
  --genotype-dir DIR              Use the GRCh38 PGEN/PVAR/PSAM release used at inference.
  --analysis-root DIR             Output root [ANALYSIS_ROOT/brics].
  --config FILE                   Scientific configuration [config/brics.yml].
  --grch 38                       Target genome build [38].
  --submit auto|local|hpc         Execution environment [auto].
  --queue NAME                    LSF CPU queue.
  --cores N                       Per-job CPU budget.
  --wait TRUE|FALSE               Wait for completion [FALSE].
  --replace TRUE|FALSE            Refit or reuse [FALSE].
  --plan-only                     Print and save the job plan.
  -h, --help                      Show this help.

Examples:
  ./3.disco.sh run --traits height,ldl,t2dm --plan-only
  ./3.disco.sh run --traits ldl --wait TRUE
HELP
}
case "${1:-}" in ""|help) usage;exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage;exit 0;; esac; done
case "$1" in run|disco) shift;exec bash "$root/brics.sh" run --method disco "$@";; *) usage >&2;exit 2;; esac
