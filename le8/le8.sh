#!/usr/bin/env bash
set -euo pipefail
umask 077
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
usage() {
cat <<'HELP'
LE8 | LE8-Former, matched tails and dated imaging | YGB GRCh38
  ./le8.sh run [options]           One local or LSF task per trait
  ./le8.sh paper [--traits CSV]    Pool matching completed analyses via LSF on HPC
  ./le8.paper.sh run [options]     Same as paper

  --traits CSV, --Y CSV            Default (one matching PGS per trait)
    ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,mdd,poag,ra,stroke_i,t2dm,uc
  --protein-source cojo|OmicsPred|OOF|FinnGen|off   Only with optional prot [cojo]
  --depth extended|standard         Default extended adds random controls, exact matches, module
                                   deletions, full follow-up tests and optional genetic decomposition
  --null-draws N                    Per random control [100 for CAD, 20 for other diseases]
  --pair-repeats N                  Repeat pairing [25, first for inference, reuse across draws]
  --pgs-panel auto|compact|all      Optional protein analyses only. auto scans all scored proteins in CAD and compact in others
                                   compact = original YS, NG reference and 3 named candidates
  --flux auto|off|required         auto looks for prior event histories for CAD, AF and stroke
                                   required insists on dated events for each requested disease
  --flux-root DIR                   analysis/le8/2.flux or its main/data directory
  --cojo-root DIR                  Protein PGS root [DIR_GWAS/prot/common]
  --protein-scores FILE            External pPGS wide TSV[.gz] with eid + protein columns
  --pathways GMT[.gz]              Offline human Reactome GMT included
  --dir-pgs DIR                    GWAS common root [DIR_GWAS/main/common]
  --pgs-format csx|top|cojo        Read Y/pgs/METHOD/Y.METHOD.pgs[.gz] [csx]
  --seek on|off|required           Behaviour mapping with bbc.raw or all and met.raw [on]
  --outer-folds N --inner-folds N  Family folds for held-out proxy discovery [10 by 3]
  --cv-folds 10|0                  Ten rotating CVD outcome test folds [10], disable with 0
  --stack-folds N                  Proxy cross-fitting inside each clinical fit [3]
  --screen N --max-markers N       Per domain preselection and final cap [120,20]
  M1 mean + C                       M2 mean + C + disease PGS
  M3 nonlinear profile + C          M4 nonlinear profile + C + disease PGS
  Both profiles include pairwise interactions. M4 also includes gene interactions.
  Tails use matched counts, risk differences, RR, precision and recall.
  Biom compares each assay panel to the same questionnaire definition.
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
  --explain always|auto|off        Additional mechanism panels, independent of --seek [always]
                                   auto is a compatibility alias for always
  --biom met                       NMR explanations [met]. Explicit prot,met adds proteins.
  --modules N --budget N           Modules [6] and max markers [50] per panel
  --trees N --iterations N         Mechanism trees [80], legacy iterations [150]
  --bootstrap N --seed N           Paired family resamples [500, min 20], seed [2026]
  --analysis-root DIR              Output [DIR_ANALYSIS/le8]
  --submit auto|local|hpc          Execution [auto]
  --queue NAME --cores N           LSF queue [38] and CPU budget [24]
  Tail audit is automatic for incident endpoints, all 8 scores and fit-only tails.
  Three CVD outcomes lead. Other traits are checks only.
  Reports: paper/Former.xlsx, CVD.xlsx, CVD.csv, Validation.xlsx, Standard.xlsx, Four.xlsx, Tail.xlsx, Biom.xlsx, index.html and CSV tables.
  Matched peers are unrelated clinical matches, not biological twins.
  --former all|clinical|objective|off  CVD ten-fold neural analyses [all], independent of --cv-folds
  --imaging auto|required|off          Use dated IDPs from 2.flux [auto], audit when absent
  --image-years N                      Follow-up after first suitable MRI [5]
  --idp-map FILE                       Optional reviewed TSV field,label (replaces built-in list)
  --epochs N --patience N              Maximum epochs [12], early stopping [3]
  --former-batch N                     PyTorch batch size [1024]
  --former-device auto|cpu|cuda        Default auto, GPU only when available in allocation
  LE8_TORCH_PYTHON                     Optional explicit Python for PyTorch only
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
