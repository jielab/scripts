#!/usr/bin/env bash
# Standalone VCF preparation. Both stages use only 0f/ and ygb/ code.
set -eo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* ]]; then
cat <<'HELP'
YGB | Archaic VCF preparation and GRCh37 → GRCh38 lift
Usage:
  ./gen.sh lift-gen --archaic-vcf [--chr autosome,X,XY] [options]
  ./gen.sh lift-gen --archaic-vcf --check [--final | --files-only]
  ./0.split_archaic.sh _lift [options]  (equivalent direct worker entry)
  ./0.split_archaic.sh check [options]   Inspect single-sample GRCh37 inputs
  ./0.split_archaic.sh run [options]     Create the merged eight-column panel

  Samples: Altai Altai.2013 Chagyr Denisova.2013 Denisova25 Denisova3 Goyet Vindija.
  Raw input: archaic/37/raw, falling back to archaic/37/vcf when raw/Altai is absent.
  check/run use --dir-in for source sample folders and --dir-out for 37/vcf.
  Goyet may lack X. An absent record stays missing. ALT=. sites are kept.
  QC: analysis/gu/0.split_archaic/qc. Use --replace TRUE only for an explicit rerun.

  --dir-in DIR       _lift reads data/gen/archaic/37/vcf
  --dir-out DIR      _lift writes data/gen/archaic/38/vcf
  --runtime DIR      Retain the original analysis/gu/0.split_archaic
  --source-fasta FILE  --ref-fasta FILE  --chain-file FILE
  --chr LIST         autosome,X,XY or subset. X and XY use the physical X contig
  --whole TRUE|FALSE  --keep-raw TRUE|FALSE  --replace TRUE|FALSE
  --submit auto|local|hpc  --queue 38  --memory-gb 8  --walltime 120:00
  --jobs-N N         Local workers [2]
  --wait TRUE|FALSE  --plan-only
Already completed the lift? Use the read-only check. Do not run both lift commands.

Examples:
  cd /work/sph-huangj/scripts/ygb
  ./gen.sh lift-gen --archaic-vcf --check --final
  # Only if rebuilding the 37 panel from raw samples
  ./0.split_archaic.sh check --chr 22
  ./0.split_archaic.sh run --chr autosome,X,XY --submit hpc --wait TRUE
  # Only if the 38 panel needs to be built from a completed 37 panel
  ./gen.sh lift-gen --archaic-vcf --chr autosome,X,XY --submit hpc --wait TRUE
  ./gen.sh lift-gen --archaic-vcf --check --final
  # Equivalent direct entry, use as an alternative to gen.sh
  ./0.split_archaic.sh _lift --chr autosome,X,XY --submit hpc --wait TRUE
HELP
exit 0
fi
case $1 in
    _lift|check|run) action=$1; shift ;;
    *) echo "See ./0.split_archaic.sh -h" >&2; exit 2 ;;
esac
export WORKFLOW_NEEDS_R=0 PYTHONDONTWRITEBYTECODE=1 jobs_N=${jobs_N:-2}
# Honour the already-installed gu prefix, plus explicit overrides used by VCF preparation.
export GU_ENV_PREFIX=${GU_ENV_PREFIX:-${DIR_WORK:-/work/sph-huangj}/.conda/envs/gu}
if [[ -x ${GU_ARCHAIC_PYTHON:-} ]]; then
    export PYTHON_BIN=$GU_ARCHAIC_PYTHON
elif [[ -x $GU_ENV_PREFIX/bin/python3 ]]; then
    export PYTHON_BIN=$GU_ENV_PREFIX/bin/python3
fi
source "$here/../0f/0os.sh"
workflow_args "$@"
if [[ -n ${GU_DATA_ROOT:-} ]]; then
    export GU_REF_ROOT=${GU_REF_ROOT:-$GU_DATA_ROOT/gen}
else
    export GU_REF_ROOT=${GU_REF_ROOT:-$DIR_GEN}
fi
export GU_ANALYSIS_BASE=${GU_ANALYSIS_BASE:-$ANALYSIS_ROOT/gu}
export IMP_CHAIN_DIR=${IMP_CHAIN_DIR:-${GU_FILES_ROOT:-$DIR_FILES}/liftOver}
source "$here/f/ref_paths.sh"
if [[ $action != _lift && -z ${GU_ARCHAIC37_ROOT:-} ]]; then
    panel37=$GU_REF_ROOT/archaic/37
    export GU_ARCHAIC37_ROOT=$panel37/raw
    if [[ ! -d $panel37/raw/Altai && -d $panel37/vcf/Altai ]]; then export GU_ARCHAIC37_ROOT=$panel37/vcf; fi
fi
py=${GU_ARCHAIC_PYTHON:-${GU_PYTHON:-$GU_ENV_PREFIX/bin/python3}}
if [[ ! -x $py && -z ${GU_ARCHAIC_PYTHON:-} && -z ${GU_PYTHON:-} ]]; then
    py=$(command -v python3 || true)
fi
[[ -x $py ]] || { echo "Set GU_ARCHAIC_PYTHON to Python >=3.10 with pysam" >&2; exit 2; }
exec "$py" "$here/f/archaic_panel.py" "$action" "${WORKFLOW_ARGS[@]}"
