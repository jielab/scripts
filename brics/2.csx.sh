#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
2.csx | Generate GRCh38 per-allele PRS weights from format.sh outputs.

Usage:
  ./2.csx.sh run|infer|inputs|prepare [options]
  ./2.csx.sh score|fit [brics.sh options]

Selection per trait:
  auto         At least two distinct ancestry panels -> PRS-CSx on those panels.
               Otherwise use PRS-CS-auto on the unsuffixed <trait>.gz only.
  cs           Require <trait>.gz. Default LD panel EUR, configurable per trait.
  csx          Require at least two distinct labelled GWASs. Ignore pooled inputs.
  inputs       Prepare target and LD metadata, align alleles and resolve sample size.
  score / fit  Score joint posteriors or calibrate the genome-wide CSx comparator.

Locations:
  <root>       ${DIR_GWAS}/main/common  (on HPC /work/sph-huangj/data/gwas/main/common)
  Inputs       <root>/<trait>/gwas/<trait>[.<label>].gz
               Also <root>/<trait>.<label>/gwas/<trait>.<label>.gz or flat files.
               Use rsID in SNP, EA NEA BETA SE/P and a valid N (or inference.n_gwas).
  Scores       <root>/<trait>/pgs/<trait>.<label>.gz   (all selected autosomes)
               <root>/<trait>/pgs/<trait>.weights.tsv (input, LD panel, N, phi, SNP count)
               <root>/<trait>/pgs/brics/manifest.tsv   (BRICS per-chromosome models)
  Workers      <root>/.brics/{jobs,logs} and <root>/<trait>/pgs/.runs/
  Labels       EUR, AFR, EAS, SAS, AMR. HIS uses AMR LD and AFA uses AFR LD by
               configured mapping. Output labels follow the input names.
               Check sample independence and LD suitability before inference.

Options:
  --traits CSV            Base trait names [discover GWAS files in the selected root].
  --method auto|cs|csx    Choose algorithm separately per trait [auto].
  --dir-gwas DIR          Formatted input root (alias --gwas-dir).
  --dir-weights DIR       Output root [same as input unless configured].
  --genotype-dir DIR      Target GRCh38 PVAR directory. Alias --dir-imp.
  --panels CSV            Restrict eligible LD panels before auto selection.
  --cs-controls TRUE|FALSE
                          Additional independent control models for BRICS paper [FALSE].
  --config FILE           Defaults in config/brics.yml. Public CSx phi follows
                          benchmark.input_phi (0.01). CS uses auto.
  --grch 38               Target build [38].
  --submit auto|local|hpc Execution environment [auto].
  --queue NAME            LSF CPU queue. Use --queue 38 on QiMing.
  --cores N               Per-job CPU budget.
  --wait TRUE|FALSE       Wait for LSF jobs [FALSE].
  --replace TRUE|FALSE    New fit or reuse matching weights [FALSE].
  --plan-only             Check files and write job plans without submitting jobs.
  -h, --help              Show this help.

Examples:
  ./2.csx.sh run --traits ad,anxiety,cad,dementia,edu,height,ldl,mdd,sleep,stroke_i,t2dm --plan-only
  ./2.csx.sh run --traits ad,anxiety,cad,dementia,edu,height,ldl,mdd,sleep,stroke_i,t2dm --submit hpc --queue 38
  ./2.csx.sh run --traits ad --method cs --wait TRUE
  ./2.csx.sh run --traits height,ldl,t2dm --panels EUR,AFR,EAS,SAS --cs-controls TRUE --wait TRUE
  ./3.disco.sh run --traits height,ldl,t2dm
  ./brics.sh run --traits height,ldl,t2dm
HELP
}
case "${1:-}" in ""|help) usage; exit 0;; esac
for arg in "$@"; do case "$arg" in -h|--help) usage;exit 0;; esac; done
case "$1" in
  score|fit)
    stage=csx.score; [[ $1 != fit ]] || stage=csx
    shift; exec bash "$root/brics.sh" run --method "$stage" "$@";;
  *) exec bash "$root/f/run_entry.sh" weights "$@";;
esac
