#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)

usage() {
    cat <<'HELP'
LE8 | Incident risk, interactions and molecular explanations

Usage:
  ./le8.sh run [options]
  ./le8.sh paper [options]

Modules:
  run                              Fit one analysis per outcome (default).
  paper                            Aggregate completed analyses locally.

Options:
  --Y CSV                          Ordered outcomes [cvd_afib,cvd_cad,cvd_hfail,cvd_pad,mi,stroke].
  --pgs CSV                        Score names without .pgs, including every outcome [same as --Y].
  --pgs-provenance SOURCE          unknown (default), external, out_of_fold or in_sample.
  --scores rebuild|stored          Rebuild baseline scores or use stored scores [rebuild].
  --data DIR                       Phenotype directory containing Rdata/ [DIR_YGB].
  --groups FILE                    KING component TSV with eid and group.
  --cutoff YYYY-MM-DD              Last follow-up date [from pheno.R].
  --all-ancestries                 Remove the default White ancestry restriction.
  --horizon YEARS                  Prediction horizon [10].
  --biom CSV                       Molecular layers [prot,met].
  --explain auto|always|off        In auto mode, require locked tuning AUC > 0.80 [auto].
  --seed N                         Random seed [2026].
  --bootstrap N                    Paired family draws [500, minimum 20].
  --iterations N                   Boosting steps [150].
  --trees N                        Proxy regressor trees [80].
  --budget N                       Marker cap per panel [50].
  --modules N                      Modules per panel [6].
  --analysis-root DIR              Output directory [DIR_ANALYSIS/le8].
  --submit auto|local|hpc          Execution mode [auto].
  --queue NAME                     LSF queue [HPC_CPU_QUEUE or 33].
  --cores N                        Threads per job [20].
  --plan-only                      Print the job plan without running analyses.
  -h, --help                       Show this help.

Outputs:
  main/<outcome>/                  Per-outcome results under the output directory.
  paper/distal/                    Aggregated results.

Examples:
  ./le8.sh run --plan-only
  ./le8.sh run --Y cvd_afib,cvd_cad,cvd_hfail,cvd_pad,mi,stroke \
    --pgs cvd_afib,cvd_cad,cvd_hfail,cvd_pad,mi,stroke \
    --biom prot,met --explain always --cores 20
HELP
}

if (( $# == 0 )); then
    usage
    exit 0
fi

mode=auto
args=("$@")
while (( $# )); do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        --submit)
            [[ $# -ge 2 ]] || { echo "Missing value for --submit" >&2; exit 2; }
            mode=$2
            shift
            ;;
        --submit=*) mode=${1#*=} ;;
    esac
    shift
done
set -- "${args[@]}"

export submit="$mode"
if [[ -r "$root/../0f/0os.sh" ]]; then
  source "$root/../0f/0os.sh"
elif [[ "$mode" == auto ]]; then
  if command -v bsub >/dev/null || [[ "$root" == /work/sph-huangj/* ]]; then
    export submit=hpc
  else
    export submit=local
  fi
fi
export PYTHONDONTWRITEBYTECODE=1
python_bin=${LE8_PYTHON:-${PYTHON_BIN:-python3}}
if [[ "$submit" == hpc && ! -x "$python_bin" && -x "/work/sph-huangj/.conda/envs/le8/bin/python3" ]]; then
  python_bin="/work/sph-huangj/.conda/envs/le8/bin/python3"
fi
exec "$python_bin" "$root/f/main.py" "$@"

