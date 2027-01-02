#!/usr/bin/env bash
set -eo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* ]]; then
cat <<'HELP'
GU | Environment checks and dependencies | GRCh38
  ./install.sh check             Verify tools, libraries and C++17/OpenMP/zlib support
  ./install.sh run               Add missing dependencies to the existing GU environment
  --iqtree                       Include IQ-TREE
  GU_ENV_PREFIX                  Existing environment [/work/sph-huangj/.conda/envs/gu]
  GU_CONDA_EXE                   Conda executable for installation

  Install on a networked host. Use check on the offline cluster.
HELP
exit 0
fi
source "$base/f/runtime.env"
set -u
cd "$base/f"
action=${1:-check}
case $action in
    run|check) ;;
    -h|--help) echo './install.sh check|run [--iqtree]'; exit 0 ;;
    *) echo './install.sh check|run [--iqtree]' >&2; exit 2 ;;
esac
[[ $# -le 2 && ( -z ${2:-} || $2 == --iqtree ) ]] || exit 2
p=$GU_ENV_PREFIX
py=$p/bin/python3
echo "Existing GU environment: $p"
[[ -x $py && -d $p/conda-meta && ${p##*/} == gu ]] || { echo 'Set GU_ENV_PREFIX to the existing gu conda prefix. No new environment will be created.' >&2; exit 2; }
"$py" -c 'import sys; assert sys.version_info >= (3,10), "gu requires Python >=3.10"'
if [[ $action != check ]]; then
    [[ -z ${LSB_JOBID:-} ]] || { echo 'Run installation on the networked login node only.' >&2; exit 2; }
    pkgs=()
    for pair in numpy:numpy pysam:pysam Bio:biopython matplotlib:matplotlib-base pip:pip; do
        "$py" -c "import ${pair%%:*}" 2>/dev/null || pkgs+=("${pair#*:}")
    done
    [[ -x $p/bin/phyml ]] || pkgs+=(phyml)
    [[ -x $p/bin/VeryFastTree ]] || "$py" -c 'import veryfasttree,os; assert os.access(veryfasttree.VFT_BINARY, os.X_OK)' 2>/dev/null || pkgs+=(veryfasttree)
    if [[ ${2:-} == --iqtree ]]; then
        [[ -x $p/bin/iqtree || -x $p/bin/iqtree2 || -x $p/bin/iqtree3 ]] || pkgs+=('iqtree>=2')
    fi
    [[ -x $p/bin/x86_64-conda-linux-gnu-c++ ]] || pkgs+=(cxx-compiler)
    [[ -f $p/include/zlib.h ]] || pkgs+=(zlib)
    if (( ${#pkgs[@]} )); then
        owner=${GU_CONDA_EXE:-}
        if [[ ! -x $owner ]]; then owner=${CONDA_EXE:-$(type -P conda || true)}; fi
        [[ -x $owner ]] || { echo 'Set GU_CONDA_EXE to the conda executable.' >&2; exit 2; }
        "$owner" install --freeze-installed -y -p "$p" --override-channels -c conda-forge -c bioconda "${pkgs[@]}"
    fi
    "$py" -c 'import pgenlib; assert hasattr(pgenlib.PgenReader,"read_alleles_and_phasepresent")' 2>/dev/null ||
        "$py" -m pip install --disable-pip-version-check --no-deps 'pgenlib==0.95.2'
    if [[ -x $p/bin/x86_64-conda-linux-gnu-c++ ]]; then export CXX=$p/bin/x86_64-conda-linux-gnu-c++; fi
fi
"$py" - "${2:-}" <<'PY'
import sys, tempfile
from pathlib import Path
import numpy, pgenlib, pysam, matplotlib, Bio, ibd, trees
assert hasattr(pgenlib.PgenReader,"read_alleles_and_phasepresent"),"pgenlib phase reader missing"
print(sys.executable, "pgenlib", getattr(pgenlib,"__version__","unknown"), "pysam", pysam.__version__)
for name in ["fasttree", "phyml"] + (["iqtree"] if sys.argv[1] else []):
    print(name, trees.binary(name))
with tempfile.TemporaryDirectory() as d:
    ibd.build(Path(d))
print("GU ready")
PY
