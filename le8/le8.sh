#!/usr/bin/env bash
set -euo pipefail
umask 077
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
cat <<'HELP'
LE8 | Same score, different profiles | YGB GRCh38
  ./le8.sh run [options]           One local or LSF task per trait
  ./le8.sh paper [--traits CSV]    Pool matching completed analyses via LSF on HPC
  ./le8.paper.sh run [options]     Same as paper

  --traits CSV, --Y CSV            Default (one matching PGS per trait)
    ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,mdd,poag,ra,stroke_i,t2dm,uc
  --protein-source cojo|OmicsPred|OOF|FinnGen|off   Paired explanations [cojo]
  --pgs-panel auto|compact|all      auto scans all scored proteins in CAD and compact in others
                                   compact = original YS, NG reference and 3 named candidates
  --flux auto|off|required         auto looks for prior event histories for CAD, AF and stroke
                                   required insists on dated events for each requested disease
  --flux-root DIR                   analysis/flux or its main/data directory
  --cojo-root DIR                  Protein PGS root [DIR_GWAS/prot/common]
  --protein-scores FILE            External pPGS wide TSV[.gz] with eid + protein columns
  --pathways GMT[.gz]              Offline human Reactome GMT included
  --dir-pgs DIR                    GWAS common root [DIR_GWAS/main/common]
  --pgs-format csx|top|cojo        Read Y/pgs/METHOD/Y.METHOD.pgs[.gz] [csx]
  --component-pgs FILE             Optional M4 TSV. Header: component<TAB>trait
                                   or component<TAB>path (absolute or relative to TSV)
                                   Disabled by default. Explicit maps need all components:
                                   diet pa smoke sleep bmi nonhdl hba1c bp
                                   Columns #IID, TRAIT.ALLELE_CT, TRAIT.SCORE_SUM.
                                   M4 subtracts each fit-centered PGS effect in points,
                                   then averages and adds covariates. Exploratory only.
                                   Missing inputs or incomplete coverage skip M4 alone.
                                   See mean_projection.csv for each component.
  --pgs-provenance SOURCE          unknown|external|out_of_fold|in_sample [unknown]
  --data DIR                       YGB directory with Rdata/ [DIR_YGB]
  --groups FILE                    Validated eid/group TSV [KING map or pairs]
  --scores rebuild|stored          RDS clinical components [rebuild]
  --all-ancestries                 Include all eligible participants [default White]
  --cutoff YYYY-MM-DD              Last observable date [shared pheno.R cutoff]
  --history linked|icd             Baseline exclusion [all available linked history]
  --death competing|censor         Death as a competing outcome or censored [competing]
  --horizon YEARS                  Fixed horizon from baseline [10]
  --lag YEARS                      Event-free landmark [0], horizon stays fixed
  --explain always|auto|off        All diseases regardless of AUC [always]
                                   auto is a compatibility alias for always
  --biom prot,met                  Assay layers for incident outcomes [prot,met]
  --modules N --budget N           Modules [6] and max markers [50] per panel
  --trees N --iterations N         Proxy trees [80], boosting iterations [150]
  --bootstrap N --seed N           Paired family resamples [500, min 20], seed [2026]
  --analysis-root DIR              Output [DIR_ANALYSIS/le8]
  --submit auto|local|hpc          Execution [auto]
  --queue NAME --cores N           LSF queue [38] and CPU budget [24]
  Tail audit is automatic for incident endpoints, all 8 scores and fit-only tails.
  Reports: paper/tail_P95.csv (BMI, bb_LDL, BP and LE8), Tail.xlsx and tail_*.csv. No effect on M1-M6 or assay selection.
  Matched peers are unrelated clinical matches, not biological twins.
  --tables-only                    Paper mode only. Skip paper/ figures and XLSX
  --plan-only                      Print requested jobs without reading inputs
  --check-only                     Build cohorts and audits only into checks/Y
  -h, --help                       Show this page

Examples
  ./le8.sh run --plan-only
  ./le8.sh run --check-only --traits cvd_cad,edu
  ./le8.sh run --traits cvd_cad,cvd_afib,stroke_i
  ./le8.sh run --submit hpc --queue 38 --cores 24
  ./le8.paper.sh run
HELP
}
if (($#==0)); then usage; exit; fi
case "$1" in run|paper) ;; -h|--help) usage; exit ;; *) usage; exit 2 ;; esac
mode=auto
args=("$@")
while (($#)); do
    case "$1" in
        -h|--help) usage; exit ;;
        --submit) mode=${2:?missing submit mode}; shift ;;
        --submit=*) mode=${1#*=} ;;
        --plan-only|paper) export WORKFLOW_NEEDS_R=0 ;;
    esac
    shift
done
export submit="$mode"
if [[ " ${args[*]} " == *" --plan-only "* ]]; then
    export PYTHON_BIN="$(command -v python3)"
fi
[[ -r "$root/../0f/trait_runner.py" ]] || { echo 'Install le8/ next to the scripts/0f/ directory.' >&2; exit 2; }
source "$root/../0f/0os.sh"
export PYTHONDONTWRITEBYTECODE=1
python_bin=${LE8_PYTHON:-${PYTHON_BIN:-python3}}
if [[ $submit == hpc && ! -x $python_bin ]]; then
    for bin in "${PYTHON_BIN:-}" "$SHARED_PYTHON"; do
        if [[ -x $bin ]]; then python_bin=$bin; break; fi
    done
fi
exec "$python_bin" "$root/f/main.py" "${args[@]}"
