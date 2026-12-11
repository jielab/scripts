#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
FLT: food-liking traits, cohort associations and genetic follow-up.

Usage:
  ./flt.sh run [MODULE] [options]
  ./flt.sh resume [options]

Modules:
  run                             Full analysis and selected outcome follow-ups.
  prepare                         Check/reuse references and prepare cached cohort inputs.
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
  resume                          Submit only jobs without a confirmed submission ID.
  Publication                     Use ./flt.paper.sh for publication outputs.

GWAS inputs:
  --dir-gwas-X DIR                 Exposure GWAS [DIR_GWAS/flt/common].
  --dir-gwas-Y DIR                 Outcome GWAS [DIR_GWAS/main/common].
  --gwas-Y CSV                     Outcomes [anxiety,bald0,bmi,edu,mdd].
  --dir-gwas-cov DIR               Covariate GWAS [DIR_GWAS/covs/common].
  --gwas-cov CSV                   Covariates [income,physical_activity].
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
  Input layout: <common>/<ID>/gwas/<ID>.gz. X IDs come from the trait metadata;
  Y and cov IDs come from the selected lists and their metadata registries.
  Auxiliary .thin.gz, .sumstats.gz and .tab.gz files are not separate inputs.
  Explicit --gwas-Y/--gwas-cov lists also filter a supplied metadata TSV.

Options:
  --design integrated|gwas         Cohort plus genetics, or genetics only [integrated].
  --dir-output DIR                 Analysis root [ANALYSIS_ROOT/flt].
  --cohort-rds FILE                Replacement cohort exposures: eid, p20750 (Date), traits.
  --followup-per-outcome N         Follow-ups per rule per outcome [0: retain all].
  --followup-shards N              Food-pair partitions per outcome [3].
  --followup-layout trait|parallel|compact  Default: trait. One follow-up LSF job per Y.
  --jobs-N N                       Maximum simultaneous local jobs within --cores.
  --submit auto|local|hpc          Execution mode detected through 0f/0os.sh [auto].
  --queue NAME                    CPU queue [shared HPC_CPU_QUEUE].
  --cores N                       CPU budget [40 per analysis job on LSF, shared default locally].
  --whole-node                    Reserve at least one full node in queue 33.
  --python FILE                   Python interpreter override.
  --rscript FILE                  R launcher override.
  --check-inputs                  Check selected inputs and software without submission.
  --dry-run                       Print the dependency graph without writing a plan.
  --plan-only                     Write a plan without executing or submitting jobs.
  -h, --help                      Show this help.

  run MODULE includes prerequisites in a new isolated run.
  HPC run submits the full dependency graph and returns after submission receipts.
  Each Y includes paired sweet-drink follow-up, joint LDSC, and integrated MRI/prot/met/WebQ fits.
  One pooled job runs preparation, cohort analyses, MR, LDSC and outcome screening.
  Each Y then has one follow-up job. One single-core job completes the run.
  --dry-run prints one line per planned scheduler job.
  prepare reuses cache/references and cache/prepare when inputs/code match.
  Changing Y reuses base inputs; clinical endpoint/measurement changes rebuild
  the final cohort. Incomplete or damaged preparation caches are rebuilt.
  Results: <analysis-root>/main/results/<panel>/<run>/.
  Selected pairs: screen/pairs.tsv; frozen input selection: design/.

Examples:
  ./flt.sh run --plan-only
  ./flt.sh run --dir-gwas-X data/gwas/flt/common --dir-gwas-Y data/gwas/main/common --gwas-Y anxiety,bald0,bmi,edu,mdd --dir-gwas-cov data/gwas/covs/common --gwas-cov income,physical_activity
  ./flt.sh run uvmr --gwas-Y anxiety,mdd --gwas-cov income,physical_activity --plan-only
  ./flt.sh run --queue 33 --cores 40
  ./flt.sh resume
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
source "$(dirname -- "${BASH_SOURCE[0]}")/f/entry.sh"
