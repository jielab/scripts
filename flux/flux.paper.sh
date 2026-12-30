#!/usr/bin/env bash
set -euo pipefail
case "${1:-}" in
    ""|help|-h|--help) cat <<'HELP'
HealthFlux | Summarize completed fits and generate publication figures

Usage:
  ./flux.paper.sh run [options]

Modules:
  run                          Build main and available ablation summaries and publication materials.

Options:
  --dir-out DIR                Analysis root used by flux.sh.
  --config FILE                Project configuration.
  --cores N                    CPU budget for the reporting job.
  --machine auto|local|hpc     Execution environment [auto].
  --plan-only                  Write the job plan.
  -h, --help                   Show this help.

Outputs:
  main/report.html, paper/main/index.html, publication tables and PNGs.

Examples:
  ./flux.paper.sh run
  ./flux.paper.sh run --plan-only
HELP
        exit 0 ;;
    run) shift ;;
    *) echo 'Use ./flux.paper.sh -h' >&2; exit 2 ;;
esac
for arg in "$@"; do case "$arg" in -h|--help) exec "$0" -h;; esac; done
FLUX_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export FLUX_ROOT PYTHONDONTWRITEBYTECODE=1
source "$FLUX_ROOT/f/runtime.sh"
flux_runtime "$@"
exec "$FLUX_PYTHON" "$FLUX_ROOT/f/flux.py" paper "$@"
