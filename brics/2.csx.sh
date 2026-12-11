#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
2.csx: estimate PRS-CS or PRS-CSx posterior SNP weights from raw discovery GWASs.

Usage:
  ./2.csx.sh run|MODULE [options]

Modules:
  run | infer                     Harmonize, infer by chromosome, publish the per-trait weights.
  inputs | prepare                Resolve sample sizes and prepare LD and target SNP metadata.
  score | fit                     Downstream four-panel target scoring or CSx benchmark;
                                  delegates to brics.sh (see ./brics.sh -h).

Methods (selected independently for each trait):
  auto                            Two or more labelled panels -> csx; otherwise -> cs [default].
  cs                              Independent PRS-CS-auto for one discovery GWAS.
  csx                             Joint PRS-CSx for 2-4 labelled GWASs, plus independent CS controls.
  An unsuffixed trait.gz is the primary single GWAS when present, including alongside
  labelled panels. Otherwise use single_gwas.population_by_trait, EUR by default when
  available, then the first available in EUR, AFR, EAS, SAS order. Fig3 needs all four.

Inputs and outputs:
  Raw GWAS                        ${DIR_GWAS}/4brics/common/{trait}[.EUR|.AFR|.EAS|.SAS].gz
                                  rsID, effect/other alleles, BETA or OR, SE or P, discovery N.
                                  Binary traits: effective N, case/control counts or configured N.
  Weight catalog                  ${DIR_GWAS}/4brics/csx_weights/<trait>/weights/manifest.tsv
  Per-chromosome weights          <trait>/weights/<score_name>.chr<N>.tsv (GRCh38 target).
  Preparation and raw sampler     <trait>/runs/<generation>/ ; LSF plans/logs under jobs/ and logs/.

Options for run, infer, inputs and prepare:
  --traits CSV                    Trait names [discover raw GWASs in --dir-gwas].
  --method auto|cs|csx            Discovery inference method [auto].
  --dir-gwas DIR                  Raw GWAS directory [inputs.gwas_dir]; alias --gwas-dir.
  --dir-weights DIR               Shared posterior root [inputs.weights_dir or DIR_GWAS/4brics/csx_weights].
  --config FILE                   Paths, discovery panels, N, chromosomes and MCMC [config/brics.yml].
  --grch 38                       Target genome build [38].
  --submit auto|local|hpc         Select local execution or LSF [auto].
  --queue NAME                    LSF CPU queue [shared HPC_CPU_QUEUE or 33].
  --cores N                       Per-job CPU budget [shared workflow default].
  --wait TRUE|FALSE               Wait for submitted LSF jobs [FALSE].
  --replace TRUE|FALSE            Refit into a new generation or reuse verified weights [FALSE].
  --plan-only                     Write the plan without running or submitting it.
  -h, --help                      Show this help.

Examples:
  ./2.csx.sh run --traits height,ldl,t2dm --method auto --wait TRUE
  ./2.csx.sh run --traits ad --method cs --dir-gwas /data/raw_gwas --plan-only
  ./2.csx.sh run --traits ldl --method csx --dir-weights data/gwas/4brics/csx_weights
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
