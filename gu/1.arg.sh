#!/usr/bin/env bash
set -eo pipefail
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* || " $* " == *" --help-all "* ]]; then
    cat <<'HELP'
GU | GRCh38 ARG (optional, independent of IBDmix and COJO trees)
Usage:
  ./1.arg.sh prep_gen|run|build|check --target 1kg --method tsinfer|singer [options]
  ./1.arg.sh status|submit|retry RUN_DIR
tsinfer needs phased, indexed GRCh38 chrN.vcf.gz with INFO/AA and the existing
gu ARG tools, including bcftools, cyvcf2, bio2zarr, tsinfer and tsdate. SINGER needs
the installed GU_SINGER_HOME binaries. No extra environment is created.
  --dir-vcf DIR      [data/gen/1kg/38/vcf]
  --chr LIST         1-22,X or a subset
  --format NAME      native or trace
  --threads N        per chromosome, --jobs N for local parallel work
  --memory-limit-gb N  --queue NAME --walltime HHH:MM
  --plan-only        prepare an LSF plan, print RUN_DIR, do not submit
Examples:
  cd /work/sph-huangj/scripts/gu
  ./1.arg.sh run --method tsinfer --target 1kg --grch 38 --chr 22 --threads 8 --queue 38 --plan-only
  # With the phased AA-annotated 1KG VCF and ARG dependencies installed
  ./1.arg.sh run --method tsinfer --target 1kg --grch 38 --chr 22 --threads 8 --queue 38
  # Check the task status using RUN_DIR printed by the planner
  ./1.arg.sh status "$RUN_DIR"
HELP
    exit 0
fi
source "$ROOT/f/runtime.env"
export WORKFLOW_CORES=${WORKFLOW_CORES:-8} DIR_RUNTIME_TMP=${DIR_RUNTIME_TMP:-/tmp}
export GU_QUEUE=${GU_QUEUE:-38} REFGEN_GEN4ARG_ONLY=0
[[ -x $GU_PYTHON ]] || { echo "Missing Python: $GU_PYTHON" >&2; exit 2; }
export PATH="$(dirname "$GU_PYTHON"):$PATH"
if [[ $1 == run ]]; then shift;set -- build "$@"; fi
case $1 in
  submit|status|retry) exec "$GU_PYTHON" "$ROOT/f/arg_batch.py" "$@" ;;
  build|prep_gen|check) ;;
  *) echo "See ./1.arg.sh -h" >&2;exit 2 ;;
esac
if [[ $1 != check && ${GU_ARG_BATCH_WORKER:-0} != 1 ]] &&
   [[ " $* " == *" --plan-only "* || ( ${submit:-local} == hpc && -z ${LSB_JOBID:-} ) ]]; then
    exec "$GU_PYTHON" "$ROOT/f/arg_batch.py" "$@"
fi
source "$ROOT/f/arg.sh"
arg_run_guarded "$@"
