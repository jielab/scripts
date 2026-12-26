#!/usr/bin/env bash
set -eo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* ]]; then
cat <<'HELP'
GU | 安装或检查既有 gu 环境
Usage:
  ./install.sh deploy /work/sph-huangj/scripts
  ./install.sh run [--iqtree]
  ./install.sh check [--iqtree]
deploy 在单独解压的包内运行。备份 gu/、受影响的 YGB 文件和 0f/ 下的 archaic_chain.py、cli_dirs.sh。
暂停使用旧脚本的任务后部署。旧代码备份在 scripts 同级 gu_backups/。
仅向现有 gu 环境补缺失依赖。run 仅在可联网的登录节点执行。
check 不安装软件，检查导入、建树程序与 C++17/OpenMP/zlib 编译。
GU_ENV_PREFIX 默认 /work/sph-huangj/.conda/envs/gu。
如果该目录不在默认位置，设置 GU_ENV_PREFIX。需要时设置 GU_CONDA_EXE。

Examples:
  # 在登录节点检查和补齐依赖
  cd /work/sph-huangj/scripts/gu
  ./install.sh run
  ./install.sh check
  ./gu.sh mask locate --chr 22
  # 仅使用 IQ-TREE 时需要以下附加命令
  ./install.sh run --iqtree
  ./install.sh check --iqtree
HELP
exit 0
fi
if [[ $1 == deploy ]]; then
    [[ $# == 2 ]] || { echo "Usage: ./install.sh deploy /work/sph-huangj/scripts" >&2; exit 2; }
    exec python3 -B "$base/f/deploy.py" "$2"
fi
source "$base/f/runtime.env"
set -u
cd "$base/f"
action=${1:-check}
if [[ $action == --check ]]; then action=check; fi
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
