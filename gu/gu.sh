#!/usr/bin/env bash
set -eo pipefail
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
GU | GRCh38 · 古人类片段与 COJO 局部单倍型树
Usage:
  ./gu.sh mask locate|check|run|verify [options]
  ./gu.sh ibdmix [check|plan|run] --target 1kg|ygb [options]
  ./gu.sh phyml [check|plan|run] --target ygb|1kg [--loci FILE] [options]
  ./gu.sh mask -h    ./gu.sh ibdmix -h    ./gu.sh phyml -h

默认使用已完成的 GRCh38 VCF、1KG pfile、YGB imp。首次分析先校验掩膜。
--submit hpc 使用 LSF，--wait TRUE 等待完成并检查结果。plan 不提交作业。
YGB 按 PSAM 原顺序每批 10000 行，487410 行时分为 49 批。
phyml 直接读取已定相的 PGEN，独立于 IBDmix。默认使用 VeryFastTree。
下列示例按顺序运行。已有合格掩膜时可直接从 mask verify 开始。

Examples:
  cd /work/sph-huangj/scripts/gu
  ./install.sh run
  ./install.sh check
  ../ygb/gen.sh lift-gen --archaic-vcf --check --final
  ./gu.sh mask locate --chr 22
  ./gu.sh mask check --chr autosome
  ./gu.sh mask run --chr autosome --submit hpc --wait TRUE
  ./gu.sh mask verify --chr autosome

  ./gu.sh ibdmix check --target 1kg --chr 22
  ./gu.sh ibdmix plan --target ygb --chr 22
  ./gu.sh ibdmix run --target 1kg --chr autosome --submit hpc --wait TRUE
  ./gu.sh ibdmix run --target ygb --chr autosome --batch-size 10000 --parallel-chr 2 --jobs 8 --submit hpc --wait TRUE

  L=/work/sph-huangj/data/gwas/brain/common/bald0/gwas/bald0.jma.cojo2
  [[ -s "$L" ]] || L=/work/sph-huangj/data/gwas/main/common/bald0/gwas/bald0.jma.cojo2
  ./gu.sh phyml check --target ygb --loci "$L"
  ./gu.sh phyml check --target 1kg --loci "$L"
  ./gu.sh phyml run --target ygb --loci "$L" --method fasttree --cores 8 --jobs 4 --submit hpc --wait TRUE
  ./gu.sh phyml run --target 1kg --loci "$L" --method fasttree --cores 8 --jobs 4 --submit hpc --wait TRUE
  ./gu.paper.sh run --loci "$L"

  # 可选，指定其他独立目录复核。直接运行 PhyML 时默认最多 256 种现代类型。
  ./gu.sh phyml run --target ygb --loci "$L" --method phyml --max-modern-tips 256 --dir-out /work/sph-huangj/analysis/gu/phyml/38/ygb/bald0_phyml --submit hpc
HELP
}
case ${1:-} in
  ""|help|-h|--help) usage; exit 0 ;;
  mask|ibdmix|phyml) ;;
  *) echo 'Unknown command. See ./gu.sh -h' >&2; exit 2 ;;
esac
for arg in "$@"; do
    if [[ $arg == -h || $arg == --help || $arg == help ]]; then
        if [[ $1 != mask ]]; then
            # main.py parses --help before importing the analysis libraries.
            if command -v python3 >/dev/null; then python3 -B "$base/f/main.py" "$1" --help || true; fi
        else
            cat <<'HELP'
mask [locate|check|run|verify] --chr autosome[,X,XY]
  --source-root DIR        Raw callability resources, default archaic/37/mask
  --dir-out DIR            Destination, default archaic/38/mask
  --chain-file FILE        hg19ToHg38.over.chain.gz
  --fasta37 FILE --fasta38 FILE --variants FILE --axt-dir DIR
  --cpg full|reference     Reference-only requires a separate output directory
  --archaic-gen LIST       Altai,Chagyr,Denisova3,Denisova25,Vindija
  --submit auto|local|hpc  --queue 38  --wait TRUE|FALSE
HELP
        fi
        usage
        exit 0
    fi
done
source "$base/f/runtime.env"
[[ -x $GU_PYTHON ]] || { echo "Missing $GU_PYTHON. Run ./install.sh check" >&2; exit 2; }
if [[ $1 == mask ]]; then shift; exec "$GU_PYTHON" "$base/f/masks.py" "$@"; fi
exec "$GU_PYTHON" "$base/f/main.py" "$@"
