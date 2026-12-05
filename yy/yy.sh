#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")" && pwd -P)
if [[ ${1:-} == --help || ${1:-} == -h || $# == 0 ]]; then
    cat <<'HELP'
YY | Timing of recorded disease relative to the baseline blood draw

Usage:
  ./yy.sh run [options]

Modules:
  run                              Audit dates, freeze the family split, fit the timing and twin models.
                                   Yin is post-baseline. Yang is pre-baseline. The first-year test window
                                   covers days 1–365. On LSF, each trait has one allocation.

Options:
  --Y CSV                          Outcomes [cvd_cad,cvd_stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi].
  --biom prot,met                  Assays [both]. Selecting both includes the paired comparison.
  --as-of YYYY-MM-DD               Reference date for the disease-date audit.
  --ygb-phe DIR                    YGB phenotype directory [DIR_YGB].
  --outer-roster FILE              Reuse a protocol-bound family roster with its adjacent JSON.
  --group-file FILE                Family map for constructing the roster.
  --group-col NAME                 Family identifier in the phenotype input, instead of a map file.
  --seed 2026                      Frozen split and analysis seed.
  --bootstrap N                    Family bootstrap draws [1000; minimum 20].
  --replace TRUE|FALSE             Refit or reuse a matching completed study [TRUE].
  --python FILE                    Scientific Python interpreter.
  --r-bin FILE                     Local Rscript executable. LSF uses the shared R launcher.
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
  analysis/yy/<trait>/aod/ and <trait>/main/c1_timing_twins/
  analysis/yy/date-check/          Date reports by trait.

Examples:
  ./yy.sh run
  ./yy.sh run --Y cvd_cad --biom prot,met --plan-only
HELP
    exit 0
fi
[[ $1 == run || $1 == --plan-only ]] || { echo "Expected run" >&2; exit 2; }
[[ $1 != run ]] || shift
source "$root/f/entry.sh" analysis "$@"
