#!/usr/bin/env bash
set -euo pipefail
umask 077

usage() {
    cat <<'HELP'
YGB | Phase GRCh38 typed genotypes with SHAPEIT5

Usage:
  ./phase.sh check [--chr LIST] [options]
  ./phase.sh prepare [--chr LIST] [options]
  ./phase.sh [run] --miss-filter RATE|2 [--chr LIST] [options]
  ./phase.sh run [options]

Stages:
  check        Inspect typed inputs and sample and marker metadata. No submission.
  prepare      Validate inputs and write chromosome plans. No submission.
  run          Phase and write validated results directly to the output directory.
               With options alone, run is implied. No arguments prints this help.
               Repeat the same command to skip matching active or completed jobs.

Site missingness (--miss-filter):
  1            No site missing-rate cutoff [default]. Output: 38/hap.1
  0..1         Drop sites with pooled missingness above the specified fraction.
               For example, 0.05 allows up to 5% missing. Output: 38/hap.0.05
  2            Apply array and batch QC. Output: 38/hap.2
               The value 2 selects a method, not a percentage.

Inputs and paths:
  --chr LIST          Comma-separated, e.g. 22, 1-5, autosome,X,XY or Y,MT.
                      Default: all available typed chromosomes. X is non-PAR,
                      XY covers both PARs. Y and MT use QC without SHAPEIT5.
  --dir-in DIR        chrN.pgen, chrN.pvar and chrN.psam [PHASE_DATA/38/typ].
  --dir-out DIR       Output [hap.<rate> beside the input directory].
  --dir-work DIR      Plans, logs and QC [PHASE_WORK/phase.<rate>]. A custom
                      output adds its basename to the default work path.
  --ref-fasta FILE    Indexed GRCh38 FASTA [IMP_FASTA38].
  --pilot-samples N   First N source PSAM rows [0: full cohort]. Omit --dir-out.
                      Pilot output: <work>/pilot-N/hap1.

Sample and variant filters:
  --keep FILE         Eligible IIDs, one per line or with a #FID IID header.
  --extract FILE      Approved variant IDs in the first column.
  --sex-file FILE     IID SEX table to fill unknown sex on X/Y.
  --mind RATE         Maximum missing fraction per sample and segment [1].
                      Samples missing all calls in a segment are excluded.
  --mac N             Minimum minor allele count for phasing [1].
  --geno RATE         Per-array cutoff in mode 2 [0.05]. Otherwise a legacy
                      pooled cutoff used only when --miss-filter is omitted.

Array and batch QC (--miss-filter 2):
  --batch-file FILE   eid and p22000 table [PHASE_FILES/ygb.batch.tsv].
  --snp-qc FILE       Resource 1955 marker QC [PHASE_FILES/ygb_snp_qc.txt].
  --panel NAME        extended [default] considers all uniquely matched markers.
                      core limits autosomes to in_Phasing_Input=1.
                      Match by chromosome and unique rs_id/affymetrix_snp_id.
                      Exclude ambiguous matches. Require >=99% matched sites.
                      Check REF against GRCh38 during processing.
  --min-observed F    Minimum usable fraction across known batches [0.80].
  --min-maf F         Minimum MAF for additional autosomal sites [0.0001].

Execution:
  --submit hpc|local  One independent LSF job per chromosome [hpc] or serial
                      execution on this host [local]. LSF controls concurrency.
  --queue NAME        Override automatic queue selection for all requested jobs.
  --threads N         Override chromosome defaults below. Alias: --cores.
  --memory-gb N       Override RAM per job in GiB [192, chr20-22 128, XY/Y/MT 32].
  --hours N           Wall time per job in hours [168].
  --seed N            SHAPEIT5 random seed [15052011].
  --keep-bcf          Retain intermediate phased BCFs with internal sample IDs.
  -h, --help          Print this help without loading the runtime.

Default resources (one job per chromosome):
  16 threads   chr1-9     2t50c: 1,2,4,6,8      1t75c: 3,5,7,9
   8 threads   chr10-22, X, XY, Y, MT
               v4-3t: 10,14,18,20,MT           v3-6t: all other 8-thread jobs
  Explicit queues may reserve extra slots for memory. Omit --queue and
  --threads to use the defaults above.

Outputs:
  chrN.pgen, chrN.pvar, chrN.psam and chrN.phase.json (plan and QC).
  Keep input, output and work directories separate. Use fresh output and work
  paths when changing filters. The .LIFT comparison directories are read-only.

Default HPC paths:
  PHASE_DATA   /work/sph-huangj/data/gen/ygb
  PHASE_WORK   /work/sph-huangj/analysis/gen
  PHASE_FILES  /work/sph-huangj/files

Examples:
  cd /work/sph-huangj/scripts/gen
  G=/work/sph-huangj/data/gen/ygb
  A=/work/sph-huangj/analysis/gen

  ./phase.sh check --chr 22 --miss-filter 2
  ./phase.sh prepare --chr 22 --miss-filter 2

  # Choose a filter for the full run. Each example has its own output.
  ./phase.sh --miss-filter 1 --chr autosome,X,XY,Y,MT \
    --dir-in /work/sph-huangj/data/gen/ygb/38/typ \
    --dir-out /work/sph-huangj/data/gen/ygb/38/hap.1 \
    --dir-work /work/sph-huangj/analysis/gen/phase.1

  ./phase.sh --miss-filter 2 --chr autosome,X,XY,Y,MT \
    --dir-in /work/sph-huangj/data/gen/ygb/38/typ \
    --dir-out /work/sph-huangj/data/gen/ygb/38/hap.2 \
    --dir-work /work/sph-huangj/analysis/gen/phase.2 \
    --batch-file /work/sph-huangj/files/ygb.batch.tsv \
    --snp-qc /work/sph-huangj/files/ygb_snp_qc.txt

  # Repeat mode 2 independently when hap.2 already exists.
  ./phase.sh run --miss-filter 2 --chr autosome,X,XY,Y,MT \
    --dir-in "$G/38/typ" --dir-out "$G/38/hap.2.new" --dir-work "$A/phase.2.new"

  # Pooled 5% cutoff with explicit directories.
  ./phase.sh run --chr 1-22,X,XY --miss-filter 0.05 --submit hpc \
      --dir-in "$G/38/typ" --dir-out "$G/38/hap.0.05" --dir-work "$A/phase.0.05"

HELP
}

# Keep help available before environment setup, including on a fresh checkout.
case ${1:-} in
    ""|-h|--help|help) usage; exit 0 ;;
    worker|--list-install-maps) ;;
    check|run|prepare|-*)
        for arg in "$@"; do
            case $arg in -h|--help) usage; exit 0 ;; esac
        done ;;
    *) printf 'Unknown phase command %s. See ./phase.sh -h.\n' "$1" >&2; exit 2 ;;
esac

here=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export WORKFLOW_NEEDS_R=0
case ${1:-} in
    worker|--list-install-maps) ;;
    *) source "$here/f/ref_paths.sh" ;;
esac
export PHASE_SOFTWARE=${PHASE_SOFTWARE:-${DIR_WORK:-/work/sph-huangj}/software/phase}
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONHOME PYTHONPATH
py="$PHASE_SOFTWARE/py/bin/python"
[[ -x $py ]] || py=python3
case $1 in
    worker|--list-install-maps) exec "$py" -Bu "$here/f/phase.py" "$@" ;;
    *) exec "$py" -Bu "$here/f/phase_submit.py" "$@" ;;
esac
