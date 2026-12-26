#!/usr/bin/env bash
set -eo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* ]]; then
cat <<'HELP'
GU | GRCh38 结果汇总，读取已完成的 summary.tsv 和 plan.json
Usage:
  ./gu.paper.sh run|ibdmix|phyml [--target both|1kg|ygb] [options]
  --loci FILE        使用该 COJO 文件名定位局部树结果
  --dir-ibdmix DIR   指定 IBDmix 结果目录。单队列可指定包含 raw/ 的目录
  --dir-phyml DIR    指定单队列建树结果目录
  --dir-out DIR      默认 /work/sph-huangj/analysis/gu/paper/38
  --target both      合并报告要求两个队列均已完成。单队列请显式选择
仅汇总已生成的结果，默认本地执行。HTML 不含个体表型和样本名单。

Examples:
  cd /work/sph-huangj/scripts/gu
  L=/work/sph-huangj/data/gwas/brain/common/bald0/gwas/bald0.jma.cojo2
  [[ -s "$L" ]] || L=/work/sph-huangj/data/gwas/main/common/bald0/gwas/bald0.jma.cojo2
  ./gu.paper.sh ibdmix --target 1kg
  ./gu.paper.sh ibdmix --target ygb
  ./gu.paper.sh phyml --target ygb --loci "$L"
  ./gu.paper.sh run --loci "$L"
HELP
exit 0
fi
source "$base/f/runtime.env"
exec "$GU_PYTHON" "$base/f/report.py" "$@"
