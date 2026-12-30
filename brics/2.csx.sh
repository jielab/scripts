#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
    cat <<'HELP'
2.csx | Generate GRCh38 per-allele PRS weights from format.sh outputs.

Usage:
  ./2.csx.sh run|infer|inputs|prepare [options]
  ./2.csx.sh score|fit [brics.sh options]

Selection per base trait:
  auto         One input -> PRS-CS-auto. Two or more distinct LD panels -> PRS-CSx.
  cs           Require one input (use --panels to select a single labelled panel).
  csx          Require two or more distinct labelled GWASs.
  inputs       Prepare target and LD metadata, align alleles and resolve N.
  score / fit  Score joint posteriors or calibrate the CSx comparator using brics.sh.

Locations:
  <root>       Default /work/sph-huangj/data/gwas/main/common on HPC.
  Input        <root>/<id>/gwas/<id>.gz. Unsuffixed IDs default to EUR.
               Ignore .ALL, .META, .DIV and .MULTI. A pooled file is never an LD channel.
               EUR, AFR, EAS, SAS and AMR supported. HIS uses AMR LD. AFA uses AFR LD.
               Verify rsIDs, EA NEA BETA SE/P, N and sample independence.
  Output       <root>/<id>/gwas/<id>.csx.gz and <id>.csx.tsv
               ad/gwas/ad.csx.gz, mdd/gwas/mdd.csx.gz, cvd_cad.HIS/gwas/cvd_cad.HIS.csx.gz
               cvd_cad.ALL/gwas/cvd_cad.ALL.csx.gz for the META from the joint model.
               gwas/<id>.csx.raw/ is a real directory containing manifest.tsv, posterior.json
               and the per-chromosome weights. No directory symlinks.
  Runtime      <analysis-root>/2.csx/{jobs,logs,tmp}. Each plan includes traits.tsv.

Options:
  --traits CSV            Base trait names [discover GWAS files in the selected root].
  --method auto|cs|csx    Choose algorithm separately per trait [auto].
  --dir-gwas DIR          Formatted input root (alias --gwas-dir).
  --analysis-root DIR     Analysis workspace [ANALYSIS_ROOT/brics].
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
  ./2.csx.sh run --plan-only
  ./2.csx.sh run --traits ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
  ./2.csx.sh run --dir-gwas /work/sph-huangj/data/gwas/main/common --submit hpc --queue 38 --wait TRUE
  ./2.csx.sh run --traits ad,cd,cvd_cad,mdd --plan-only
  ./2.csx.sh run --traits height,ldl,t2dm --panels EUR,AFR,EAS,SAS --cs-controls TRUE --wait TRUE
  ./brics.sh run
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
