#!/usr/bin/env bash
set -euo pipefail
usage() {
    cat <<'HELP'
HealthFlux v3 | UK Biobank independent reproduction

Usage:
  ./2.flux.sh run|paper|MODULE [options]

Modules:
  run         Fit the full model, run held-out evaluation, baselines, blackout,
              annual rollout and both architecture ablations (8 jobs on HPC).
  prepare | train | readout | evaluate | baseline | dynamics | blackout | rollout
  ablate      Run just the two ablations using an existing trained main model.
  paper       Summarise completed analysis and figures.
  install     Check or install dependencies in the existing ai environment.
  demo        End-to-end synthetic smoke test, including both forward experiments.

Options:
  --dir-ygb DIR          Input root [0f/0os.sh: DIR_YGB]
  --dir-out DIR          Project output [ANALYSIS_ROOT/le8/2.flux]; demo uses le8/2.flux/demo.
  --config FILE          YAML overrides. Default: micro-batch 128 x 24 accumulation, 4 loading workers, global batch 3072.
                         world/config/v100-throughput.yml: fresh 128 x 24 single-GPU trial, 2 loading workers.
                         world/config/prepare-memory.yml: in-memory prepare on v3-6t (256 GB, 8 cores).
  --endpoint-file FILE   Prespecified one-column ICD-10 three-character codes and DEATH.
                         With no file, use the local training vocabulary.
  --machine auto|local|hpc  Execution environment [auto].
  --device auto|gpu|cpu  Training requires CUDA. CPU is limited to non-training stages.
  --gpus N               GPUs for training [1]; accumulation adjusts to preserve global batch.
  --cores N              Per-job CPU budget [site default].
  --no-ablation          Skip the two additional fits (7 jobs on HPC).
                         By default no-ODE disables propagation between observations;
                         no-update disables recurrent state revision at observations.
  --resume               train only: resume this release's interrupted training.
  --replace              Refit individual stages.
  --plan-only            Write commands under jobs/ without submitting or running.
  -h, --help             Show this help.

Outputs:
  main/                  Model, risk arrays and endpoint tables.

Examples:
Full YGB analysis (default)
  ./2.flux.sh run
  Start with a new output directory. On HPC, train releases readout, dynamics and ablate.
  After readout, evaluate-baseline (CPU), blackout and rollout can run independently.
After all analysis jobs have finished successfully, generate the reports separately
  ./2.flux.sh paper
Preview the analysis jobs
  ./2.flux.sh run --plan-only
Small synthetic example
  ./2.flux.sh demo --device gpu --cores 2
HELP
}
case "${1:-}" in ""|help|-h|--help) usage; exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage; exit 0;; esac; done
FLUX_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/world" && pwd -P)
export FLUX_ROOT PYTHONDONTWRITEBYTECODE=1
if [[ "$1" == install ]]; then shift; exec bash "$FLUX_ROOT/install.sh" "$@"; fi
if [[ "$1" == report ]]; then shift; set -- paper "$@"; fi
source "$FLUX_ROOT/f/runtime.sh"
flux_runtime "$@"
exec "$FLUX_PYTHON" "$FLUX_ROOT/f/flux.py" "$@"
