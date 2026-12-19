#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
YGB | Phased genotype imputation with the CHM13v2.0 1KGP panel

Usage:
  ./install.sh env                 One-time installation or dependency check.
  ./impute.sh {prepare|impute|conc|merge|run} [options]
  ./impute.sh conc [--chr CHR] [--dir-conc PREFIX] [--format-conc pgen] [--dir-out DIR]
  ./impute.sh status --chr CHR [--dir-out DIR]

Modules:
  prepare                          Prepare native panel and comparison cache independently.
  impute                           Run sample batches only, after prepare.
  merge                            Merge and publish after validated concordance.
  run                              Impute each batch and compare to the existing GRCh38 PGEN.
                                   Write both QC plots, then merge and publish automatically.
  conc                             Compare completed batches or released BCF to an existing GRCh38 PGEN.
                                   Omitting --chr discovers completed chromosomes. No IMPUTE5 invocation.
Options:
  --chr all|CSV (e.g. 2-22,X,XY)                    Chromosomes [all = 1..22,X]. X is non-PAR. Request XY explicitly for both PARs.
  --dir-in DIR                     GRCh38 target PFILEs [/work/sph-huangj/data/gen/ygb/38/hap].
  --dir-out DIR                    New full-cohort output [/work/sph-huangj/data/gen/ygb/38/imp1].
  --dir-conc PREFIX                Read-only PFILE prefix [/work/sph-huangj/data/gen/ygb/38/imp/chr].
  --format-conc pgen               Comparison format [pgen]. Requires .pgen, .pvar and .psam.
  --bcf-level 1..9                 Batch and merged BCF compression [1, faster with larger files].
  --merge-workers N                Parallel autosome merge pipelines [0 auto, 1 serial, up to 8].
  --batch N                        Source PSAM rows per sample batch [10000]. Redacted rows retain missing calls.
  --pilot-samples N                Limit to the first N source rows. Pilot output defaults to the analysis directory.
  --window-bp N                    Imputation core window length in native CHM13 bp [5000000].
  --buffer-bp N                    Flanking buffer per side in bp [1000000], extended to nearby anchors.
  --whole-chrom                    Use one window per chromosome or ploidy segment, retaining sample batches.
  --threads N                      Compute threads per job [20].
  --memory-gb N                    Memory per job in GiB [64].
  --parallel N                     Optional array concurrency cap [0 = no cap].
  --queue NAME                     LSF queue [33].
  --hours N                        Requested LSF wall time in hours [120].
  --submit hpc|local               Submit LSF jobs or run locally [hpc].
  -h, --help                       Show this help.

Concordance output: $IMP_WORK/chrN/conc/ with two PNGs, three TSVs and qc.json.
The run command checks concordance by default. Standalone conc is for earlier releases.

Examples:
  ./impute.sh prepare --chr all
  ./impute.sh run --chr all
  ./impute.sh status --chr 2
  ./impute.sh conc --chr 1
  ./impute.sh run --chr 2,3
  ./impute.sh run --chr 22 --pilot-samples 10000
HELP
}

case ${1:-} in
    ""|-h|--help|help) usage; exit 0 ;;
    prepare|impute|conc|merge|run|status)
        for arg in "$@"; do
            case $arg in -h|--help) usage; exit 0 ;; esac
        done ;;
    worker) ;;
    *) printf 'Unknown module: %s\n' "$1" >&2; usage >&2; exit 2 ;;
esac

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ -z ${IMP_REF:-} && ! -d /work/sph-huangj/data/gen/1kg/chm13 && -d /work/sph-huangj/data/gen/1kg/38.t2t ]]; then
    export IMP_REF=/work/sph-huangj/data/gen/1kg/38.t2t
fi
source "$here/f/ref_paths.sh"
export IMP_ENV=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}
export IMP_CALLER_PYTHON=${IMP_CALLER_PYTHON:-$(command -v python3 || true)}
export PATH="$IMP_ENV/bin:$PATH"
[[ $1 != run && $1 != impute && $1 != prepare && $1 != merge ]] || command -v impute5 >/dev/null || { echo 'impute5 must be in PATH on the submitting and compute nodes' >&2; exit 1; }
exec "$IMP_ENV/bin/python" -Bu "$here/f/imputation.py" "$@"
