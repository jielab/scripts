#!/usr/bin/env bash
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

usage() {
    cat <<'HELP'
YGB | GRCh38 imputation with the native CHM13v2.0 1KGP panel

Usage:
  ./impute.sh check-ref [--chr LIST]
  ./impute.sh prepare [--chr LIST] [options]
  ./impute.sh run --chr LIST [options]
  ./impute.sh status [--chr LIST] [--dir-work DIR] [--dir-out DIR]
  ./impute.sh impute [--chr LIST] [options]
  ./impute.sh merge [--chr LIST] [options]

Stages:
  check-ref Check native maps and indexed panel intervals, including both PARs.
            Read local files only. Missing maps stop the check before submission.
            XY accepts a complete chrXY, physical chrX or original 2504 BCF.
            No sample plans are changed by this check.
  prepare   Plan 100,000 PSAM rows per batch and prepare the reference and anchors.
            Submit one job per pending chromosome. Wait for all to succeed.
  run       One LSF array per chromosome. Each task imputes one sample batch.
            Missing preparation runs once per chromosome in a separate LSF job.
            Only that chromosome's batches wait for it to succeed.
            Matching active runs are skipped when expanding the chromosome list.
            For 488,377 rows expect impute.chr1.batch[1-5].
            The last task to finish merges and publishes after all batches pass.
            Rerun with the same paths to submit only missing indices. If only the
            merge failed, run retries the merge alone. Completed releases skip.
            With the same inputs and settings, retry reuses verified region pairs
            (BCF and INFO), concatenation, CSI and PLINK conversion. An interrupted
            step restarts from its beginning. Keep .chr*.finalize/ in the work tree.
  status    Show PREPARE, IMPUTE, MERGE, BATCH_ROWS and N_BATCHES.
            Specify the original --dir-work if it was customized.
            --dir-out checks the configured output path.
  impute    Compute pending batches without merging. Requires completed preparation.
  merge     Merge and publish only. Requires all batch results.

Options:
  --chr LIST           1, 1-10, 11-22,X,XY or autosome,X,XY.
                       X is non-PAR. XY covers both PARs. Default run requires all requested panel chromosomes.
                       Y and MT are outside the panel. run requires --chr.
  --dir-in DIR         GRCh38 phased PFILEs [/work/sph-huangj/data/gen/ygb/38/hap].
  --dir-out DIR        GRCh38 release [/work/sph-huangj/data/gen/ygb/38/imp].
  --dir-prepare DIR    Read verified preparation from this separate root during run,
                       impute or merge. Missing preparation stops submission.
  --dir-work DIR       Separate work for each input. Overrides IMP_WORK
                       [ANALYSIS_ROOT/gen/impute]. Default full-cohort runs reuse
                       verified sibling impute-prepare plans when available.
                       Explicit --dir-work or IMP_WORK disables auto-discovery.
  --queue NAME         LSF queue [38 for run, 33 for other stages].
  --batch N            PSAM rows per batch [100000]. Only this option changes it.
                       Use the same value for prepare and run. Preserve placeholders.
  --submit hpc|local   Submit to LSF [hpc] or process batches serially on this host.
  --threads N          Threads per task [24 for run, 20 otherwise].
                       Default run on queue 38 requests 24 slots.
  --memory-gb N        Optional memory reservation. Omit for queue defaults.
  --hours N            Optional LSF wall time. Omit for queue defaults.
  --window-workers N   0 auto (up to 2 at 20+ threads and 160+ GiB), 1 serial.
                       Buffered intervals over 7 Mb run separately.
  --merge-workers N    Merge pipelines per node [0 auto, max 8].
  --bcf-level 1..9     Temporary BCF compression [1].
  --check-hds          Optionally round-trip ordered HDS on sampled sites.
  --pilot-samples N    Limit to the first N rows. Use separate pilot output.
  --window-bp N        Core window in native coordinates [5000000].
  --buffer-bp N        Buffer per side [1000000], extended to nearby anchors.
  --whole-chrom        One window per chromosome or ploidy segment.
  -h, --help           Show this help.

Outputs:
  Use an empty output directory for a fresh run. Only current work plans can resume.
  Exactly chrN.pgen, chrN.pvar, chrN.psam per chromosome under --dir-out.
  For dosage and genotype comparisons see ./compare.sh -h.
  A full 1-22,X,XY release contains 72 files. No hidden files are created.
  Status and resume use the work directory. Existing outputs are never overwritten.
  Only ordinary files are published. No work hard links or symbolic links.
  Ordered HDS is stored with PLINK precision. GT is called again from dosage.
  Original IMPUTE5 GT and separate DS are not archived. An external PGI
  stops publication with the staged files intact. Never discard a required PGI.
  The default verifies PGEN header, sample order and all INFO and allele rows.
  The BCF, CSI, sample map and INFO table are temporary work files.
  They are removed only after the three-file release has been verified.
  INFO/IMP5_BATCH preserves each original score, with labels in ygb_info_order.
  INFO/INFO is pooled from the nonmissing phased ALT probabilities, one per
  haplotype. An undefined pooled score is missing. Temporary batch BCFs are
  removed only after INFO readback and publication checks.

Examples:
  cd /work/sph-huangj/scripts/gen
  G=/work/sph-huangj/data/gen/ygb
  A=/work/sph-huangj/analysis/gen
  # Standard full run (24 threads, 24 LSF slots on queue 38):
  ./impute.sh run --chr autosome,X,XY --queue 38
  # Alternative with explicit preparation and work directories:
  unset IMP_LOCAL IMP_THREADS IMP_MEMORY_GB IMP_HOURS
  ./impute.sh prepare --chr autosome,X,XY --queue 38 --dir-in "$G/38/hap" --dir-work "$A/impute-prepare"
  ./impute.sh status --chr autosome,X,XY --dir-work "$A/impute-prepare"
  # After preparation succeeds:
  ./impute.sh run --chr autosome,X,XY --queue 38 --dir-in "$G/38/hap" --dir-out "$G/38/imp" --dir-prepare "$A/impute-prepare" --dir-work "$A/impute"

  # A new computation uses separate empty work and output directories:
  ./impute.sh run --chr autosome,X,XY --dir-in "$G/38/hap" --dir-work "$A/impute.new" --dir-out "$G/38/imp.new"
HELP
}

case ${1:-} in
    ""|-h|--help|help) usage; exit 0 ;;
    check-ref|prepare|impute|merge|run|status)
        for arg in "$@"; do
            case $arg in -h|--help) usage; exit 0 ;; esac
        done ;;
    worker) ;;
    *) printf 'Unknown module: %s\n' "$1" >&2; usage >&2; exit 2 ;;
esac

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# Frozen workers read all reference paths from config.json. The snapshot has no 0f tree.
export WORKFLOW_NEEDS_R=0
if [[ $1 == worker ]]; then
    # The submit directory may be replaced during a scripts update.
    # Keep PLINK and other children in the persistent chromosome plan.
    plan=$(CDPATH= cd -P -- "${2:?missing worker plan}" && pwd -P)
    cd -- "$plan"
    set -- worker "$plan" "${@:3}"
elif [[ $1 != status ]]; then
    source "$here/f/ref_paths.sh"
fi
export IMP_ENV=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}
export PATH="$IMP_ENV/bin:$PATH"
[[ $1 != run && $1 != impute && $1 != prepare && $1 != merge ]] || command -v impute5 >/dev/null || { echo 'impute5 must be in PATH on the submitting and compute nodes' >&2; exit 1; }
exec "$IMP_ENV/bin/python" -Bu "$here/f/imputation.py" "$@"
