#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
NHB education study (default, no income or physical activity adjustment)
  ./flt.sh run --adjustments none --queue 38 --cores 20
  ./flt.paper.sh run --queue 38 --cores 8
The second command can be submitted after the first returns its LSF receipts.
The new integrated edu study requires both component GWAS and uses HDL when available. It adds
all preparation-specific HDL fits, joint conditioning, 36 planned MR tests,
six PLACO+ scans and offline annotation. See study/Run_zh.md.
For non-article work use a module or set FLT_ARTICLE=0.

FLT: food-liking traits, cohort associations and genetic follow-up.

Usage:
  ./flt.sh run [MODULE] [options]
  ./flt.sh resume [options]

Modules:
  run                             Full analysis and selected outcome follow-ups.
  prepare                         Build references and cohort inputs for this run.
  baseline | cross-section        Baseline summaries and cross-sectional associations.
  cox | cox-sensitivity            Survival associations and sensitivity analyses.
  uvmr | covariate-mr | mvmr       Bidirectional, covariate and multivariable MR.
  ldsc                            Genetic correlations; HDL when available.
  ea-discovery                    Education-specific overlap-aware discovery.
  screen                          Select pairs for downstream follow-up.
  pair-cohort | pair-overlap       Cohort validation and sample-overlap assessment.
  placo | loci | smr               Shared signals, loci and SMR follow-up.
  annotation | coloc | phewas      Annotation, colocalization and phenome follow-up.
  references                      Alias for prepare; no separate references job.
  resume                          Retry failed or expired jobs and submit missing stages. Reuse completed tasks.
  Publication                     Use ./flt.paper.sh for publication outputs.

GWAS inputs:
  --dir-gwas-X DIR                 Exposure GWAS [DIR_GWAS/flt/common].
  --dir-gwas-Y DIR                 Outcome GWAS [DIR_GWAS/main/common].
  --gwas-Y CSV                     Outcomes [ad,asthma,dementia,edu,mdd].
                                   Each GWAS uses ID/gwas/ID.gz, then ID.EUR/gwas/ID.EUR.gz.
  --dir-gwas-cov DIR               Covariate GWAS [DIR_GWAS/covs/common].
  --gwas-cov CSV                   Covariates [none in the article run].
  --traits FILE                   X metadata TSV: gwas_id, name, item_raw, category.
                                  Default: item182 sheet in FLT_DICTIONARY.
  --outcomes FILE                 Y metadata TSV; replaces the default Y selection.
  --adjustments FILE|none          Covariate metadata TSV, or no covariates.
                                  Replaces the default covariate selection.
  --panel available|primary|extended
                                  Panel/output label [available]; registry filtering
                                  applies when no explicit/default Y list is active.

  0f/0os.sh detects DIR_GWAS. Paths beginning data/gwas/ use that root;
  absolute paths are used directly; other relative paths use the working directory.
  X IDs come from the trait metadata. Y and cov IDs come from the selected lists
  and their metadata registries. Only file discovery can add a .EUR suffix.
  Auxiliary .thin.gz, .sumstats.gz and .tab.gz files are not separate inputs.
  Explicit --gwas-Y/--gwas-cov lists also filter a supplied metadata TSV.

Options:
  --design integrated|gwas         Cohort plus genetics, or genetics only [integrated].
  --dir-output DIR                 Analysis root [ANALYSIS_ROOT/flt].
  --followup-per-outcome N         Follow-ups per rule per outcome [0: retain all].
  --followup-shards N              Food-pair partitions per outcome [3].
  --followup-layout trait|parallel|compact  Default: trait. One follow-up LSF job per Y.
  --jobs-N N                       Maximum simultaneous local jobs within --cores.
  --submit auto|local|hpc          Execution mode detected through 0f/0os.sh [auto].
  --queue NAME                    CPU queue [38 on LSF unless overridden].
  --cores N                       CPU budget [20 per analysis job on LSF, shared default locally].
  --whole-node                    Reserve a full node in queue 38 or 33.
  --python FILE                   Python interpreter override.
  --rscript FILE                  Local R launcher override (HPC uses shared R).
  --check-inputs                  Check selected inputs and software without submission.
  --dry-run                       Print the dependency graph without writing a plan.
  --plan-only                     Write a plan without executing or submitting jobs.
  -h, --help                      Show this help.

  run MODULE includes prerequisites in a new isolated run.
  HPC run submits the full dependency graph and returns after submission receipts.
  Each Y includes paired sweet-drink follow-up, joint LDSC, and integrated MRI/prot/met/WebQ fits.
  One pooled job runs preparation, cohort analyses, MR, LDSC and outcome screening.
  On LSF the default trait layout builds BrainMeta concurrently in a one-core job.
  Completed panels persist under cis-eQTL-brain/merged within the eQTL reference directory.
  Each Y then has one follow-up job. One single-core job completes the run.
  --dry-run prints one line per planned scheduler job.
  Fresh runs create their own references, cohort files and MR instruments.
  Set FLT_GCTA and FLT_COJO_LD38 for a new conditional selection on an rsID panel.
  Without those settings the primary selection uses fresh PLINK EUR clumping.
  With edu, the full run also looks up eduYcog and eduNcog in --dir-gwas-Y
  using the same exact-ID then .EUR search order.
  The labels in tables remain Cog and NonCog. Both files must have usable N.
  QTL inputs: DIR_FILES/eqtl/{cis-eQTL-brain,cis-eQTL-SMR,cis-eQTL-FDR0.05.gz,gtex}.
  The GTEx GCT, lookup table and v8 tissue files are read directly.
  GWAS Catalog: DIR_FILES/flt/gwas-catalog.tsv for offline lead-rsID PheWAS.
  Other FLT resources and the ygb_tracts27 directory are read only from DIR_FILES/flt.
  --check-inputs validates selected GWAS, required references and the runtime.
  Results: <analysis-root>/main/.
  Selected pairs: screen/pairs.tsv; frozen input selection: design/.

Examples:
  ./flt.sh run --plan-only
  ./flt.sh run --dir-gwas-X data/gwas/flt/common --dir-gwas-Y data/gwas/main/common --gwas-Y ad,asthma,dementia,edu,mdd --adjustments none
  ./flt.sh run uvmr --gwas-Y anxiety,mdd --gwas-cov income,physical_activity --plan-only
  ./flt.sh run --queue 38 --cores 20
  ./flt.sh resume
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
if [[ "$1" == run && ( $# == 1 || "$2" == -* || "$2" == run ) ]]; then
    export FLT_ARTICLE="${FLT_ARTICLE:-1}"
    if [[ "$FLT_ARTICLE" == 1 && " $* " != *" --adjustments "* && " $* " != *" --adjustments="* && " $* " != *" --gwas-cov"* ]]; then
        set -- "$@" --adjustments none
    fi
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/f/entry.sh"
