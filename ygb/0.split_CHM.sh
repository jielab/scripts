#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    ""|-h|--help)
        cat <<'HELP'
./0.split_CHM.sh run [--chr autosome,X,XY,Y,MT] [--panel biallelic.2504|all]
                     [--submit hpc|local] [--wait] [--threads 4] [--jobs 4]
Splits indexed native CHM13 BCFs from $IMP_REF/raw (default 1kg/chm13).
--chr autosome selects 1-22 (default). X = non-PAR. XY = PAR1 + PAR2.
Both use native chrX coordinates. Outputs are chrX.vcf.bgz and chrXY.vcf.bgz.
Absent chromosomes are skipped. An empty selection submits no jobs.
The default panel is written to vcf/chr*.vcf.bgz with CSI indexes.
--panel all also splits 2504, 3202 and biallelic.3202 into separate vcf/<version>/ directories.
By default, submits to LSF and returns. --wait waits for the array to finish.
HELP
        exit 0 ;;
    run|worker) ;;
    *) echo "Usage: ./0.split_CHM.sh run (see -h)" >&2; exit 2 ;;
esac
source "$here/f/ref_paths.sh"
export IMP_ENV=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}
export PATH="$IMP_ENV/bin:$PATH"
exec "$IMP_ENV/bin/python" "$here/f/chm_split.py" "$@"
