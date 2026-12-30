#!/usr/bin/env bash
set -euo pipefail
umask 077

usage() {
cat <<'HELP'
POE | 2. Parent-of-origin phasing | YGB GRCh38
  ./2.phase.sh run [options]       Phase, orient and export chip haplotypes

  Wait for king.poe/READY.json from ./1.king.sh run before submitting.
  Fresh release (50 jobs)
    24 phase jobs (1-22,X,XY), one orientation job, 24 exports and one ready job.
    Retain THORIN X evidence. Use gen/phase.sh phase for non-PAR X and
    independent PAR1/PAR2. Check transmissions against KING duos/trios.
    Male X is haploid. Diploid X/XY calls are site-specific when informative.
    Use the same eligible participants for X and XY, aligned by IID.
  Existing verified 22-autosome release
    Submit one poe.extend.sex job. No KING or autosomal phase rerun.
    A verified 24-chromosome release is skipped.

  --dir-in DIR                     Phased 1-22, X, XY [DIR_GEN/ygb/38/hap.2]
  --dir-king DIR                   Completed pedigree [DIR_GEN/ygb/38/king.poe]
  --dir-hap DIR                    Phased output [DIR_GEN/ygb/38/hap.poe]
  --dir-work DIR                   Work and logs [DIR_ANALYSIS/poe/2.phase]
  --mt-vcf FILE                    Optional WGS homoplasmic mtDNA GT, matching IDs
  --group-batch N                  THORIN targets per batch [18000]
  --threads N, --cores N           Cores per job [24]
  --memory-gb N                    GB per job [240]
  --queue NAME                     LSF queue [38]
  --hours N                        Time limit per job in hours [168]
  --submit hpc|local               LSF [hpc] or serial execution [local]
  --dry-run                        Print jobs and dependencies without submission
  -h, --help                       Show this page

Examples
  ./2.phase.sh run --dry-run
  ./2.phase.sh run
  ./2.phase.sh run --queue 38 --threads 24

Wait for poe.ready or poe.extend.sex to finish. Review hap.poe/poe/sex.qc.tsv
and batches.tsv (batches.all.tsv on extension). Then use ./3.impute.sh run.
No parameters or -h prints help. Only run can submit jobs.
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
poe_execute phase "$@"
