#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
DiscoDivas: fit the multi-ancestry comparator from shared discovery weights.

Usage:
  ./3.disco.sh run [options]

Modules:
  run                             Score all available PRS-CSx channels and fit DiscoDivas.

Inputs and outputs:
  Input                           <root>/<trait>.ALL/gwas/<trait>.ALL.csx.raw/manifest.tsv and target ancestry PCs.
                                  Use 2-5 discovery panels. Single-GWAS traits print [skip] and exit successfully.
                                  Interpolation requires at least two valid target anchors.
  Output                          <analysis-root>/3.disco/<trait>/ for this comparator only.
                                  Includes predictions.tsv.gz, weights.tsv.gz, channel_slopes.tsv,
                                  model files, interpolation, CSx inputs, QC and state.
  Scheduling                      <analysis-root>/3.disco/{jobs,logs}/. Never reads or writes main/.
  Attribution                     Ruan et al., DiscoDivas. See disco/PROVENANCE.txt for implementation details.

Options:
  --traits CSV                    Traits to fit [discover base traits in the selected root].
  --dir-weights DIR               Weights root [DIR_GWAS/main/common]. Alias --dir-gwas.
  --genotype-dir DIR              Use the GRCh38 PGEN/PVAR/PSAM release used at inference.
  --analysis-root DIR             Output root [ANALYSIS_ROOT/brics].
  --config FILE                   Scientific configuration [config/brics.yml].
  --grch 38                       Target genome build [38].
  --submit auto|local|hpc         Execution environment [auto].
  --queue NAME                    LSF CPU queue.
  --cores N                       Per-job CPU budget.
  --wait TRUE|FALSE               Wait for completion [FALSE].
  --replace TRUE|FALSE            Reuse verified stages in each job. TRUE refits [FALSE].
  --plan-only                     Print and save the job plan.
  -h, --help                      Show this help.

Examples:
  ./3.disco.sh run --submit hpc --queue 38 --wait TRUE
  ./3.disco.sh run --plan-only
  ./3.disco.sh run --traits ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
  ./3.disco.sh run --traits ldl --wait TRUE
HELP
}
case "${1:-}" in ""|help) usage;exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage;exit 0;; esac; done
case "$1" in run) shift;exec bash "$root/f/run_entry.sh" disco run "$@";; *) usage >&2;exit 2;; esac
