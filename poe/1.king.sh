#!/usr/bin/env bash
set -euo pipefail
umask 077

usage() {
cat <<'HELP'
POE | 1. KING pedigree inference | YGB GRCh38
  ./1.king.sh run [options]        Build the pedigree release only

  Default plan (17 jobs)
    Prepare chip data, compare five sample batches in 15 parallel KING
    degree-4 jobs, then merge relationships and identify families.

  --dir-in DIR                     Chip PFILEs, chr1-22 and X [DIR_GEN/ygb/38/hap.2]
  --phenotypes FILE                YGB metadata [DIR_YGB/rap/raw/pheno.tab.gz]
  --dir-king DIR                   Pedigree output [DIR_GEN/ygb/38/king.poe]
  --dir-work DIR                   Work and logs [DIR_ANALYSIS/poe/1.king]
  --kinship FILE                   Skip comparisons using ID1 ID2 Kinship IBS0
  --from-origin DIR                Import a completed five-batch origin run
                                   Use either --kinship or --from-origin, not both.

  --king-memory-gb N               GB per KING comparison [96], fixed at 24 cores
  --threads N, --cores N           Cores per other job [24]
  --memory-gb N                    GB per other job [240]
  --queue NAME                     LSF queue [38]
  --hours N                        Time limit per job in hours [168]
  --submit hpc|local               LSF [hpc] or serial execution [local]
  --dry-run                        Print jobs and dependencies without submission
  -h, --help                       Show this page

Examples
  ./1.king.sh run --dry-run
  ./1.king.sh run
  ./1.king.sh run --queue 38 --king-memory-gb 96

Wait for king.poe/READY.json, then run ./2.phase.sh run.
HELP
}

# LSF calls this script directly with worker --task ... for each queued job.
if [[ ${1:-} != run && ( ${1:-} != worker || -z ${LSB_JOBID:-} ) ]]; then
    usage
    exit 0
fi
for arg in "$@"; do
    case "$arg" in
        -h|--help) usage; exit 0 ;;
    esac
done

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$here/f/env.sh"
if [[ $1 == worker ]]; then
    poe_execute "$@"
fi
shift
poe_execute king "$@"
