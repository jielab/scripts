#!/usr/bin/env bash
set -eo pipefail
umask 077
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
cat <<'HELP'
GU | Archaic segments and local haplotype trees | GRCh38
  ./gu.sh phyml,ibdmix             Submit both modules independently for YGB
  ./gu.sh ibdmix,phyml             Submit the same modules in reverse order
  ./gu.sh ibdmix                   Single batch: one job. Multiple: prepare, batch array, merge
  ./gu.sh ibdmix --target ygb --chr 1-10
  ./gu.sh ibdmix --target ygb --chr 11-22,X,XY
  Final merge requires saved + selected chromosomes to cover 1-22,X,XY.
  ./gu.sh phyml                    Infer local haplotype trees at COJO leads
  ./gu.sh phyml,ibdmix check       Validate inputs and programs without submission
  ./gu.sh phyml,ibdmix plan        Preview the jobs without writing files
  ./gu.sh mask                     Build GRCh38 exclusion masks
  ./gu.sh mask verify              Verify GRCh38 exclusion masks
  ./gu.paper.sh ibdmix             Summarize published calls for one or both cohorts
  ./gu.paper.sh phyml              Summarize completed trees

  Input and output directories under /work/sph-huangj
    data/gen/archaic/38/vcf/       Indexed chrN.vcf.gz files
    data/gen/archaic/38/mask/      Verified exclusion masks for IBDmix
    data/gen/ygb/38/imp/           YGB imputed PGEN files
    data/gen/1kg/38/pfile/         1KG PGEN files
    data/gwas/main/common/bald0/gwas/bald0.jma.cojo2   Default PhyML loci
    analysis/gu/ibdmix/38/COHORT/  Jobs, batch files and merge checks
    data/gen/COHORT/38/ibdmix/     chrN/chrN.* plus summary.tsv and READY.json after full merge
    analysis/gu/phyml/38/COHORT/   Local trees by COJO filename

  --target ygb|1kg                 Cohort for all selected modules [ygb]
  --chr LIST                       IBDmix [autosome], phyml [autosome,X,XY]
  --batch-size N                   YGB PSAM rows per batch [100000]
  --parallel-chr N                 Maximum active YGB chromosomes [0 = unlimited]
  --jobs N                         Concurrent batch or tree tasks per chromosome array [8]
  --cores N                        Worker threads for IBDmix [5] or phyml [8]
  --submit auto|local|hpc          Execution [auto]
  --queue NAME --wait TRUE|FALSE   LSF queue [38], wait for completion [FALSE]
  --loci FILE                      GRCh38 COJO file for phyml
  --method LIST                    fasttree [default], phyml or iqtree

  --dir-out DIR                    With both modules, create one subdirectory per module
  --dir-publish DIR                Permanent IBDmix destination only
  --loci and --method apply only to phyml. Batch and mask options apply only to ibdmix.
  With --wait TRUE both LSF workflows are submitted before waiting. Local runs are sequential.

  ./gu.sh mask -h                  Mask preparation and verification
  ./gu.sh ibdmix -h                All IBDmix options
  ./gu.sh phyml -h                 All local tree options
HELP
}
case ${1:-} in
  ""|help|-h|--help) usage; exit 0 ;;
  mask|ibdmix|phyml|phyml,ibdmix|ibdmix,phyml) ;;
  *) echo 'Unknown module. See ./gu.sh -h' >&2; exit 2 ;;
esac
module=$1
shift
case " $* " in
  " help "*|*" -h "*|*" --help "*)
    if [[ $module == mask ]]; then
        cat <<'HELP'
GU | Exclusion masks | GRCh38
  ./gu.sh mask locate              Locate source resources
  ./gu.sh mask check               Check resources for the selected chromosomes
  ./gu.sh mask                     Project exclusions and generate per-chromosome QC
  ./gu.sh mask verify              Validate saved masks and receipts

  --chr LIST                       Chromosomes [autosome], X covers X and XY
  --dir-out DIR                    Output [data/gen/archaic/38/mask]
  --source-root DIR                Published mask resources [data/gen/archaic/37/mask]
  --chain-file FILE                hg19ToHg38 chain for mask projection
  --fasta37 FILE --fasta38 FILE    Indexed source and target FASTA
  --variants FILE --axt-dir DIR    Variant and alignment resources
  --cpg full|reference             CpG exclusions [full]. Use a separate output for reference
  --archaic-gen LIST               Altai,Chagyr,Denisova3,Denisova25,Vindija
  --submit auto|local|hpc          Execution [auto]
  --queue NAME --wait TRUE|FALSE   Queue [38], wait for completion [FALSE]
HELP
        exit 0
    fi
    exec "${GU_PYTHON:-python3}" -B "$base/f/main.py" "$module" --help
    ;;
esac
source "$base/f/runtime.env"
[[ -x $GU_PYTHON ]] || { echo "Missing $GU_PYTHON. Run ./install.sh check" >&2; exit 2; }
if [[ $module == mask ]]; then exec "$GU_PYTHON" "$base/f/masks.py" "$@"; fi
exec "$GU_PYTHON" "$base/f/main.py" "$module" "$@"
