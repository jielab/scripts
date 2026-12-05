#!/usr/bin/env bash
set -euo pipefail
if [[ $# == 0 || ${1:-} == -h || ${1:-} == --help ]]; then
    cat <<'HELP'
YY | Publication figures and tables from completed YY analyses

Usage:
  ./yy.paper.sh                      Show this help.
  ./yy.paper.sh each|ehj|each,ehj [options]

Modules:
  each                             Summarize each selected trait. run, report and paper are aliases.
  ehj                              Link all six saved studies and build one CAD-led clinical research article.
  each,ehj                         Schedule the article after all six trait summaries succeed.

Options:
  --Y CSV                          Outcomes [cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi].
  --biom prot,met                  Assays [both]. Selecting both includes the paired comparison.
  --python FILE                    Python environment for workbook input and plotting.
  --analysis-root DIR              Project analysis directory.
  --plan-dir DIR                   Directory for the generated plan.
  --queue NAME                     LSF CPU queue [33].
  --cores N                        CPU budget per analysis job [HPC 20, local 16].
  --jobs-N N                       Concurrent local jobs.
  --submit auto|local|hpc           Auto-detect local execution or LSF [auto].
  --wait TRUE|FALSE                Wait for submitted jobs [FALSE].
  --plan-only                      Write the plan and commands without starting work.
  -h, --help                       Show this help.

Outputs:
  analysis/yy/paper/ehj/           One manuscript, structured abstracts, six main figures, 16 supplements and Six_outcomes.xlsx.
  analysis/yy/paper/<trait>/       Fig1–5, Figs1–12 and GraphicalAbstract, each with PDF, 600-dpi PNG and .out.xlsx.
                                   A single-assay report uses a prot/ or met/ subdirectory.

Examples:
  ./yy.paper.sh each,ehj
  ./yy.paper.sh each --Y cvd_cad --biom prot,met
HELP
    exit 0
fi
root=$(cd -- "$(dirname -- "$0")" && pwd -P)
action=paper
case "${1:-}" in each,ehj) action=each_ehj; shift ;; ehj) action=ehj; shift ;; each|run|report|paper) shift ;; ""|--*) ;; *) echo "Expected each, ehj, or each,ehj" >&2; exit 2 ;; esac
source "$root/f/entry.sh" "$action" "$@"
