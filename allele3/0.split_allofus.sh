#!/usr/bin/env bash
# Standalone, resumable All of Us TSV -> chromosome VCF conversion.
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
case "${1:-}" in
    ""|-h|--help|help)
        cat <<'HELP'
Usage: 0.split_allofus.sh run [options]

Modules:
  run       Prepare once, split chromosomes, then validate all outputs.
Output: sites/chr*.vcf.bgz + .tbi; completion requires the finalize job.

Options:
  --grch 38                 Genome build [38]
  --source FILE             Input All of Us TSV.gz
  --index FILE              ANNOVAR index [source without .gz + .idx]
  --out DIR                 Destination [data/annot/allofus/38/sites]
  --runtime DIR             Jobs, logs and completion receipts [analysis/allele3/0.split_allofus]
  --submit auto|hpc|local    Execution mode [auto]
  --cores N                 CPU slots per chromosome job [2]
  --queue NAME              LSF queue [33]
  --wait TRUE|FALSE         Wait for LSF completion [FALSE]
  --replace TRUE|FALSE      Recompute or reuse completed files [FALSE]
  --plan-only               Write commands without submission
  run -h                    Show full converter options

Examples:
  bash 0.split_allofus.sh run --grch 38 --cores 2
HELP
        exit 0 ;;
    run) shift ;;
    *) printf 'Unknown action: %s. Use run to execute, or -h for help.\n' "$1" >&2; exit 2 ;;
esac
export submit=hpc SUBMIT=hpc
source "${ALLELE_OS_CONFIG:-$ROOT/../0f/0os.sh}"
export PATH="${DIR_WORK:-/work/sph-huangj}/.conda/envs/allele3-evolution/bin:${DIR_SOFTWARE:-/work/sph-huangj/software}/bin:$PATH"
exec "${ALLELE_PYTHON:-python3}" "$ROOT/f/allofus_split.py" "$@"
