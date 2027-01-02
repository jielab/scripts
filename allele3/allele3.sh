#!/usr/bin/env bash
set -euo pipefail
# The default study and report are independent of the previous rank-first pipeline.
entry_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    ''|-h|--help|help) exec bash "$entry_dir/f/three.sh" run --help ;;
    run|archive|paper|check) exec bash "$entry_dir/f/three.sh" "$@" ;;
    --plan-only) exec bash "$entry_dir/f/three.sh" run "$@" ;;
    legacy) shift ;;
esac

# Keep project submissions on the same queue unless the user overrides it.
export ALLELE_JOB_QUEUE="${ALLELE_JOB_QUEUE:-38}"

# The rank, ancient control and final aggregation routes share one LSF launcher.
paper_help(){
cat <<'HELP'
./allele3.paper.sh run [--analysis-root DIR] [--submit auto|hpc|local] [--queue 38] [--wait TRUE|FALSE]
  Read validated main/rank_gradient/{source,results,reich} directories. No genome scan or network.
  ./allele3.paper.sh figures SOURCE_DATA [--out DIR]  Redraw PNGs from exported CSVs.
  Write Results.md, Main_Results.tsv, Reich_QC.tsv, Paired_Sites.tsv, Figures/*.png and Source_Data/*.csv in paper/.
  Explicit overrides: --source DIR --rank DIR --reich DIR
  ./allele3.paper.sh run
HELP
}
study_job(){
here=$(cd -- "$(dirname -- "$0")" && pwd)
show_help(){
cat <<'HELP'
allele3 | Frequency, rank and fixed-allele predictions over 10,000 years
Usage
  ./allele3.sh reich,modern            Refresh ancient and modern analyses in one job.
                                       Missing rank tables are rebuilt from main/ and prepared inputs.
  ./allele3.sh run                     Full downstream study, including rank, Reich, architecture and modern.
  ./allele3.sh architecture [options]   Dated partition, pooling, selection and controls
  ./allele3.sh modern [options]         Cross-catalogue contrast from step 3
  ./allele3.sh rank   [options]   Modern scan, dated linkage and PNG figures
  ./allele3.sh reich [options]   Check Fig. 3, all 479 published leads and LD sensitivity
  ./allele3.sh audit [options]   Recompute contrasts from the validated source folder
Options
  --submit auto|hpc|local  --cores 6  --queue 38  --wait TRUE|FALSE  --plan-only
  --python FILE  --analysis-root DIR  --source DIR  --scan-root DIR  --atlas DIR
  --from-products                Freeze current main/ numeric results before rank
  --chroms autosome|21,22   --masks auto|none  --exclude-bed BED  --refresh
  --ancient auto|required|off     Re-read existing PGEN for a PC-balanced four-period test
  --out DIR                      Default main/rank_gradient/results, or main/rank_gradient/reich for a standalone control run.
Examples
  ./allele3.sh reich,modern
  ./allele3.sh rank,modern             Rebuild rank, Reich and modern from current products.
  ./allele3.sh rank --chroms 21,22
  ./allele3.sh audit --submit local --source /path/to/source
Only PNG figures. Run ./allele3.paper.sh run to write paper/ from the completed analyses. No network calls.
HELP
}
if [[ $# == 0 || $1 == -h || $1 == --help ]];then show_help;exit 0;fi
selection=$1; shift
if [[ $selection == paper ]];then show_help(){ paper_help; };fi
IFS=, read -ra stages <<< "$selection"
action=${selection//,/.}
case $selection in ,*|*,|*,,*) echo 'Empty study stage' >&2; exit 2 ;; esac
for stage in "${stages[@]}"; do
    case $stage in
        rank|reich|audit|architecture|modern) ;;
        paper) [[ $selection == paper ]] || { echo 'Use ./allele3.paper.sh run separately' >&2; exit 2; } ;;
        *) echo "Unknown study stage: $stage" >&2; exit 2 ;;
    esac
done
mode=auto; slots=6; queue_name=$ALLELE_JOB_QUEUE; py=; waitjob=FALSE; plan=0; args=()
case $selection in audit|paper|architecture) slots=1 ;; reich) slots=2 ;; esac
while (($#)); do
    if [[ $1 == --*=* ]];then v=$1;shift;set -- "${v%%=*}" "${v#*=}" "$@";fi
    case $1 in
        --grch) [[ $2 == 38 ]] || exit 2;shift 2;;
        --submit) mode=$2;shift 2;;
        --queue) queue_name=$2;shift 2;;
        --cores) slots=$2;shift 2;;
        --wait) waitjob=${2^^};shift 2;;
        --plan-only) plan=1;shift;;
        --python) py=$2;shift 2;;
        --analysis-root) ALLELE_ANALYSIS_ROOT=$(realpath -m -- "$2");export ALLELE_ANALYSIS_ROOT; shift 2;;
        --source|--scan-root|--atlas|--out|--exclude-bed|--rank|--reich) args+=("$1" "$(realpath -m -- "$2")");shift 2;;
        --chroms|--masks|--ancient) args+=("$1" "$2");shift 2;;
        --from-products|--refresh) args+=("$1");shift;;
        --help|-h) show_help;exit 0;;
        *) echo "Unknown option $1" >&2;exit 2;;
    esac
done
[[ $mode =~ ^(auto|hpc|local)$ && $slots =~ ^[1-9][0-9]*$ && $waitjob =~ ^(TRUE|FALSE)$ ]] || { echo 'Invalid submission options' >&2; exit 2; }
if ((${#stages[@]}>1 && ${#args[@]}>0)); then
    echo 'Use shared job options for comma lists. Pass module-specific options to a single stage.' >&2
    exit 2
fi
export submit="$mode" WORKFLOW_NEEDS_R=0
if [[ -f "$here/../0f/0os.sh" && -f "$here/allele3.env" ]];then
    source "${ALLELE_OS_CONFIG:-$here/../0f/0os.sh}"
    set -a
    source "${ALLELE_CONFIG:-$here/allele3.env}"
    set +a
fi
if [[ $submit == auto ]];then
    if command -v bsub >/dev/null;then submit=hpc;else submit=local;fi
fi
: "${ALLELE_ANALYSIS_ROOT:?Specify --analysis-root or use allele3.env}"
if [[ -z $py && $submit == local && -x ${DIR_WORK:-}/.conda/envs/allele3-evolution/bin/python ]];then py="$DIR_WORK/.conda/envs/allele3-evolution/bin/python";fi
if [[ $submit == hpc && -f "$here/f/scientific_python.py" ]];then
    py=$("${ALLELE_PLANNER_PYTHON:-${SHARED_PYTHON:-python3}}" "$here/f/scientific_python.py" "$py")
else
    py=$(command -v "${py:-${ALLELE_PYTHON:-python3}}")
fi
jobname="allele3.$action"
log="$ALLELE_ANALYSIS_ROOT/jobs/$action/logs"
mkdir -p "$log"
job=$(mktemp "$log/job.XXXXXX")
trap 'rm -f -- "$job"' EXIT
{
    printf '#!/usr/bin/env bash\nset -euo pipefail\ncd -- %q\n' "$PWD"
    printf 'export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=%q\n' "$log/mpl"
    # Retain the site's 0f/0os.sh settings even when LSF filters the login environment.
    for k in WORKFLOW_NEEDS_R SHARED_PYTHON DIR_WORK CXX ZLIB_ROOT ZLIB_PREFIX ZLIB_INCLUDE_DIR ZLIB_LIBRARY_DIR \
             ALLELE_RESULT_ROOT ALLELE_SCAN_STORE ALLELE_AVI_STORE PCA3D_OUT ALLELE_ERV_JOINED ALLELE_HERV_REFERENCE_BED ALLELE_HERV_SCAN_STORE ALLELE_ARCHAIC_CACHE ALLELE_SELECTION_STATS ALLELE_ANCIENT_DIR ALLELE_ANALYSIS_ROOT ALLELE_SUMMARY_STORE ALLELE_ATLAS_DIR ALLELE_LOW_MAPPABILITY_BED ALLELE_REPEAT_MASK_BED ALLELE_METADATA ALLELE_COORDINATES ALLELE_FASTA ALLELE_FASTA37 ALLELE_CHAIN38TO37 ALLELE_CHAIN37TO38 PCA3D_PGEN_PREFIX PCA3D_HQ_VARIANTS PCA3D_REUSE_BASIS; do
        if [[ -v $k ]];then printf 'export %s=%q\n' "$k" "${!k}";fi
    done
    # Use one allocation. set -e stops before the next stage on any error.
    for stage in "${stages[@]}"; do
        task=$stage
        case $stage in
            architecture|modern) entry=architecture.py ;;
            paper) entry=paper.py ;;
            rank) entry=rank_gradient.py; task=run ;;
            *) entry=rank_gradient.py ;;
        esac
        printf 'echo %q\n' "[allele3] Starting $stage"
        printf '%q -u %q %q --cores %q ' "$py" "$here/f/$entry" "$task" "$slots"
        if [[ $selection == reich,modern && $stage == reich ]];then
            printf '%s ' --ensure-rank
        elif [[ $selection == rank,modern && $stage == rank ]];then
            printf '%s ' --from-products --ancient required
        fi
        if ((${#args[@]}));then printf '%q ' "${args[@]}";fi
        printf '\n'
    done
    printf 'echo %q\n' "[allele3] Completed $selection"
} > "$job"
if ((plan));then cat "$job";exit 0;fi
if [[ $submit == hpc && -z ${LSB_JOBID:-} ]];then
    opt=(-J "$jobname" -q "$queue_name" -n "$slots" -R 'span[hosts=1]' -oo "$log/$action.%J.log" -eo "$log/$action.%J.err")
    if [[ $waitjob == TRUE ]];then opt+=(-K);fi
    bsub "${opt[@]}" < "$job"
else
    bash "$job" 2>&1 | tee -a "$log/$action.log"
fi

}
case ${1:-} in
    rank|reich|audit|paper|architecture|modern|rank,*|reich,*|audit,*|architecture,*|modern,*)
        study_job "$@"; exit $? ;;
esac
usage() {
    cat <<'HELP'
allele3 | integrated 6.4 | modern allele ranks and dated human genomes

Usage:
  ./allele3.sh reich,modern            Refresh ancient and modern results. Build missing rank inputs from main/.
  ./allele3.sh run                    Run the full downstream study on prepared inputs.
  ./allele3.paper.sh run              Generate paper/ after successful analysis.
  ./allele3.sh MODULE [options]

Modules:
  run                             Downstream analyses using prepared scan/PCA inputs:
                                  environment check, hotspots, density, HERV enrichment,
                                  allele_time, space, base_simulation, cross_cohort, population, hypotheses,
                                  spectrum, enrichment and impact tests, rank (includes audit, reich and
                                  architecture), then modern. Existing validated inputs are reused.
                                  Run ./allele3.paper.sh run separately after successful completion.
  spectrum                        Rank changes in the same two bases across populations and 10,000 years, impact and ERV1.
  cross_cohort, population, hypotheses   Cross-catalog anchors, sampling and hypothesis tests.
  MODULE1,MODULE2,...             Run a list of upstream modules or a list of study stages.
                                  Study stages share one job and stop on the first failure.
  hotspots                        Discover/characterize multi-allelic hotspots.
  density                         Genome-window density analysis.
  herv_enrichment                 HERV analysis; optional stage token after module.
  base_simulation                 Base-occupancy simulation workflow.
  base_occupancy SUBCOMMAND       Specialized occupancy/space/time analyses.
  burden                          Burden workflow; use burden --help for its options.
  batch                           Batch workflows; use batch --help for its options.
  check-inputs                    Read-only retained-input inventory, including external PCA and Atlas.
  avi_window_enrichment           AVI gradient tails, allele-count interaction and matched distance profiles.
  alt_impact_similarity           AF-ranked ALT distances on AVI RAW, PHRED and direct splicing predictions.
  herv_region_enrichment          Family-specific enrichment among eligible variants in reference HERV intervals.
  archaic_tract_enrichment        Multi-ALT enrichment for each GU cohort (1kg, ygb), in GRCh38.
  architecture                    Decompose dated frequency changes and compare both X statistics.
  modern                          Cross-catalogue contrast from step 3 summary shards.
  rank                            Rank gradient, ancient comparisons and LD checks. Included at the end of run.
  reich                           Refresh only ancient controls and paired frequency uncertainty.
  audit                           Audit the existing source tables.
  Publication                     After all jobs succeed, ./allele3.paper.sh run summarizes paper/ directly.

Runtime: project runtime paths are resolved by f/product_paths.py.
  Permanent results: analysis/allele3/main/<module>/.
  Tables and HTML are directly in each module directory; keep metadata and artifacts.
  The artifacts directory supplies the inputs for downstream analyses.
  One canonical module directory; no 38/ wrapper or compatibility soft links.
  base_occupancy/{allele_time,space} holds products; its jobs/logs/qc/tmp are centralized.
  Explicit --out takes precedence. run --out sets the orchestration root;
  ALLELE_RESULT_ROOT selects permanent result roots for configured steps.

Options:
  --dir-out-allele3_scan DIR       Summary root [${ALLELE_ANNOTATION_ROOT}/3.allele3_scan].
                                  gnomad/ and allofus/ are created beneath it.
  --dir-out-gnomad_detailed DIR    Detailed store [${ALLELE_ANNOTATION_ROOT}/3.allele3_scan/gnomad_detailed].
  --dir-out-avi_scan DIR           AVI store [${ALLELE_ANNOTATION_ROOT}/4.avi_scan].
  --grch 38                       Target build [38]; no extra 38/ analysis directory.
  --out DIR                       Output root/directory for the selected workflow.
  --replace TRUE|FALSE            Recompute / reuse completed results [FALSE].
  --python FILE                   Scientific interpreter [ALLELE_PYTHON].
  --job-memory-gb N               Local execution budget; LSF sets HPC memory.
  --memory-limit-gb N             Scientific module RAM (individual modules only).
  --submit auto|local|hpc         Select execution environment [auto].
  --queue NAME                    LSF queue [38].
  --cores N                       CPU budget from shared 0f/0os.sh.
  HPC memory and run time follow LSF queue settings.
  HPC schedules all ready jobs; local concurrency is configured in 0f/0os.sh.
  --job-dir DIR                   Generated command/job directory.
  --write-cmd                     Write a reviewable command file.
  --wait TRUE|FALSE               Wait for completion [FALSE; HPC returns after submission].
  --plan-only                     Write plan without executing/submitting.
  --help-full                     Native full help for the selected scientific module.
  --config FILE                   run only: ordered steps [config/workflow.json].
  --mane-gtf FILE                 Optional GRCh38 GENCODE GTF with MANE_Select tags for
                                  coding consequences in hypotheses [ALLELE_MANE_GTF].
  --confirm-vcf FILE_OR_PATTERN    Optional indexed GRCh38 genotype VCF/BCF for two-extra
                                  sites. Use {chrom} for chr1 or {n} for 1 in a quoted
                                  chromosome file pattern [ALLELE_CONFIRM_VCF_PATTERN].
  --scan-dir DIR                  Module input: completed detailed scan.
  --metadata TSV                  HERV/module sample metadata.
  --coordinates FILE              HERV/module shared PCA coordinates.
  --basis-dir DIR                 HERV/module PCA basis directory.
  --stages CSV                    HERV stage selection.
  --archaic-dir DIR                Single archaic_tract_enrichment input: <cohort>/raw.
  --ibdmix TRUE|FALSE             Separate historical HERV branch [FALSE].
  --screen-log-interval N         Scientific progress interval.
  --verbose-screen                Detailed scientific progress.
  -h, --help                      Show this help.

Permanent paths above are defaults under the configured data root (HPC:
  /work/sph-huangj/data). CLI directory options override environment defaults;
  explicit --out overrides the selected task output. Relative CLI paths use cwd.
  --replace FALSE (default) checks completion receipts and required files:
  complete downstream outputs are reused. --replace TRUE recomputes downstream analyses.
  run reads prepared scan/PCA stores and does not rerun the four preparation scripts.
  Missing prepared inputs are reported; run the corresponding preparation script first.
  Preserve 0.split_allofus (0.split_allofus.sh runtime), 1.ancient_pca through 4.avi_scan,
  and data/gen/ancient/38/pca3d. GU cohorts are 1kg and merged ygb, never ygb0XX.

Additional options:
  --dry-run                        Preview the requested operation.
  --dir-analysis-root DIR          Analysis root for the selected module.
  --ref NAME                       Reference annotation for the selected enrichment analysis.

Examples:
  ./allele3.sh run
  ./allele3.sh run --plan-only
  ./allele3.sh reich,modern
  ./allele3.sh hotspots --grch 38 --scan-dir /work/sph-huangj/data/annot/allele3/38/3.allele3_scan/gnomad_detailed --plan-only
  ./allele3.sh herv_enrichment --help
  ./allele3.sh base_occupancy --help
  ./allele3.sh avi_window_enrichment --target gnomad --plan-only
  ./allele3.sh alt_impact_similarity --target gnomad --plan-only
  ./allele3.paper.sh run
HELP
}
case "${1:-}" in
    ""|-h|--help|help) usage; exit 0 ;;
esac
if [[ $1 == --plan-only ]]; then set -- run "$@"; fi
# Genome-first discovery; the permanent completed scan is a read-only input.
set -euo pipefail

module_usage() {
case "${1:-}" in
herv_enrichment) cat <<'HELP'
Usage: ./allele3.sh herv_enrichment [STAGE] [OPTIONS]

Stages:
    primary -> summary -> spatial -> windows -> alleles -> time
            -> selection -> candidates -> genotypes -> ld -> report
    IBDmix is disabled by default. Inputs include a completed scan and shared PCA.

Options:
    --out DIR --scan-dir DIR --stages CSV --ibdmix TRUE|FALSE
    --metadata TSV --coordinates FILE --basis-dir DIR
    --replace TRUE|FALSE [FALSE]
    --submit hpc|local|auto --queue NAME --cores N --job-hours N
    --job-dir DIR --write-cmd --wait TRUE|FALSE --plan-only --help-full

Use allele3.sh run for downstream analyses using the completed inputs.
Use this entry after its inputs exist to run only the HERV analysis.
HELP
;;
*) printf 'Unknown help topic: %s\n' "$1" >&2; exit 2 ;;
esac

}
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ ${ALLELE_BATCH_WORKER:-0} != 1 ]]; then
    case $1 in
        *,*|cross_cohort|population|hypotheses|spectrum|environment|allele_time|space)
            for option in "$@"; do case $option in -h|--help) usage; exit 0 ;; esac; done
            selection=$1
            shift
            set -- run --modules "$selection" "$@" ;;
    esac
    if [[ $1 == run ]]; then export SUBMIT_WAIT=FALSE; fi
fi
if [[ ${1:-} == check-inputs ]]; then
    shift
    [[ $# == 0 ]] || { echo 'Usage: ./allele3.sh check-inputs' >&2; exit 2; }
    source "${ALLELE_OS_CONFIG:-$ROOT/../0f/0os.sh}"
    set -a
    source "${ALLELE_CONFIG:-$ROOT/allele3.env}"
    set +a
    exec "${ALLELE_PLANNER_PYTHON:-python3}" "$ROOT/f/all_workflow.py" study-workflow check
fi
# Summary help needs only Bash, even without the scientific environment.
case "${1:-}" in
    run)
        case "${2:-}" in -h|--help|help)
            usage; exit 0 ;; esac ;;
    herv_enrichment)
        case "${2:-}" in -h|--help|help) module_usage herv_enrichment; exit 0 ;; esac ;;
esac
# Three primary workflows plus explicit base_occupancy modules; other worker routes are internal.
case "${1:-}" in
    run|hotspots|density|herv_enrichment|avi_window_enrichment|herv_region_enrichment|archaic_tract_enrichment|alt_impact_similarity|enrich_test|allele_test|base_occupancy|base_simulation|burden|batch|--version|help) ;;
    pipeline|primary|archaic|summary|spatial|alleles|candidates|genotypes|windows|time|selection|ld|report)
        [[ ${ALLELE_BATCH_WORKER:-0} == 1 ]] || { printf 'Use hotspots, density or herv_enrichment; see --help.\n' >&2; exit 2; } ;;
    *) printf 'Unknown module: %s. Use hotspots, density, herv_enrichment or base_occupancy; GWAS uses ../gwas/gwas.sh.\n' "$1" >&2; exit 2 ;;
esac
if [[ ${1:-} == burden ]]; then
    shift
    source "$ROOT/../0f/workflow_env.sh"
    workflow_init allele3-burden "$@"
    export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
    exec "${ALLELE_PLANNER_PYTHON:-python3}" "$ROOT/f/burden_plan.py" "${WORKFLOW_ARGS[@]}"
fi
WORKFLOW_NAME=allele3
# Prepare the shared GRCh38 segmental-duplication BED before planning run.
allele_prepare_inputs() (
    [[ ${1:-} == run ]] || return 0
    local previous=
    for arg in "$@"; do
        case "$arg" in -h|--help|help|--help-full|--version|--plan-only) return 0 ;; esac
        if [[ $previous == --modules && $arg =~ ^(cross_cohort|population|hypotheses|spectrum)(,(cross_cohort|population|hypotheses|spectrum))*$ ]]; then return 0; fi
        previous=$arg
    done
    bash "$ROOT/f/prepare_repeat_mask.sh"
)

# shellcheck source=f/0.run.sh
source "$ROOT/f/0.run.sh"

usage_herv() { module_usage herv_enrichment; }


base_occupancy_main() {
    local module=${1:-help} arg python=${ALLELE_PYTHON:-}
    (($# == 0)) || shift
    local memory=${ALLELE_MEMORY_LIMIT_GB:-16} interval=${ALLELE_SCREEN_LOG_INTERVAL:-300}
    local analysis_root=${ALLELE_ANALYSIS_ROOT:-${ANALYSIS_ROOT}/allele3}
    local result_root=${ALLELE_RESULT_ROOT:-${ALLELE_ANALYSIS_ROOT}}
    local out=$result_root/base_occupancy/${module//-/_}
    case "$module" in hotspots|density|base_simulation) out=$result_root/$module ;; esac
    if [[ $module == cohort && ${1:-} =~ ^(plan|summarize)$ ]]; then out=$out/$1; fi
    local dry_run=0 native=0 verbose=0 out_explicit=0
    local -a args=("$module")
    case "$module" in
        help|-h|--help) native=1 ;;
        hotspots|genome-windows|density|hotspot-characterize|window-selection|data|allofus|allofus-cache|mfi|mapped-targets|panel|atlas|atlas-allofus|balance|space|allele-time|domains|cohort|archaic-alleles|decompose|opportunity|opportunity-model|functional|strata|joint-counts|regions|base_simulation|review) ;;
        *) fail "Unknown base_occupancy module: $module (use base_occupancy --help)" ;;
    esac
    while (($#)); do
        if [[ $1 == --*=* ]]; then arg=$1; shift; set -- "${arg%%=*}" "${arg#*=}" "$@"; fi
        case "$1" in
            --python) need_value "$@"; python=$2; shift 2 ;;
            --memory-limit-gb) need_value "$@"; memory=$2; shift 2 ;;
            --screen-log-interval) need_value "$@"; interval=$2; shift 2 ;;
            --verbose-screen) verbose=1; shift ;;
            --dry-run) dry_run=1; shift ;;
            --out) need_value "$@"; out=$2; out_explicit=1; args+=("$1" "$2"); shift 2 ;;
            -h|--help|--help-full) native=1; args+=(--help); shift ;;
            *) args+=("$1"); shift ;;
        esac
    done
    if (( ! native && ! out_explicit )); then args+=(--out "$out"); fi
    positive_integer --memory-limit-gb "$memory"
    positive_integer --screen-log-interval "$interval"
    workflow_memory_check "$memory"
    python=$(workflow_python "$python" ${DIR_HOME}/anaconda3/envs/allele3-evolution/bin/python3 \
        "$HOME/anaconda3/envs/allele3-evolution/bin/python3")
    export ALLELE_LOG_STYLE=pipeline WORKFLOW_CONSOLE="$ROOT/f/console.py"
    # launch_workflow separates module logs from atomic stage outputs.
    launch_workflow "$module" "$python" "$ROOT/f/base_occupancy.py" "$out" "$memory" "$interval" \
        "$verbose" "$dry_run" "$((1-native))" "$native" "${args[@]}"
}

herv_main() {
    if [[ ${1:-} == base_occupancy ]]; then shift; base_occupancy_main "$@"; return; fi
    case "${1:-}" in
        -h|--help|help) usage_herv; return 0 ;;
        --version) printf 'allele3 6.4\n'; return 0 ;;
        pipeline|primary|archaic|summary|spatial|alleles|candidates|genotypes|windows|time|selection|ld|report|"") ;;
        -*) ;;
        *) fail "Unknown analysis stage: $1. PCA, individual HERV and scan have separate 1.ancient_pca.sh / 2.herv_scan.sh / 3.allele3_scan.sh entry points." ;;
    esac
    local command=pipeline arg python=${ALLELE_PYTHON:-}
    local memory=${ALLELE_MEMORY_LIMIT_GB:-16} interval=${ALLELE_SCREEN_LOG_INTERVAL:-300}
    local analysis_root=${ALLELE_ANALYSIS_ROOT:-${ANALYSIS_ROOT}/allele3}
    local out=${ALLELE_HERV_FOCUS_OUT:-${ALLELE_RESULT_ROOT}/herv_enrichment} verbose=0 native=0
    local -a args=()
    if (($#)) && [[ $1 != -* ]]; then command=$1; shift; fi
    args+=("$command")
    [[ -z ${ALLELE_METADATA:-} ]] || args+=(--metadata "$ALLELE_METADATA")
    [[ -z ${ALLELE_COORDINATES:-} ]] || args+=(--coordinates "$ALLELE_COORDINATES")
    while (($#)); do
        if [[ $1 == --*=* ]]; then arg=$1; shift; set -- "${arg%%=*}" "${arg#*=}" "$@"; fi
        case "$1" in
            -h|--help) usage_herv; return 0 ;;
            --help-full) args=(--help); native=1; shift ;;
            --version) printf 'allele3 6.4\n'; return 0 ;;
            --python) need_value "$@"; python=$2; shift 2 ;;
            --memory-limit-gb) need_value "$@"; memory=$2; shift 2 ;;
            --screen-log-interval) need_value "$@"; interval=$2; shift 2 ;;
            --verbose-screen) verbose=1; shift ;;
            --preflight|--dry-run) args+=("$1"); native=1; shift ;;
            --dir-analysis-root) need_value "$@"; analysis_root=$2; args+=("$1" "$2"); shift 2 ;;
            --dir-out|--out) need_value "$@"; out=$2; shift 2 ;;
            *) args+=("$1"); shift ;;
        esac
    done
    positive_integer --memory-limit-gb "$memory"
    positive_integer --screen-log-interval "$interval"
    workflow_memory_check "$memory"
    python=$(workflow_python "$python" ${DIR_HOME}/anaconda3/envs/allele3-evolution/bin/python3 \
        "$HOME/anaconda3/envs/allele3-evolution/bin/python3")
    out=$("$python" -c 'import sys; sys.path.insert(0, sys.argv[1]); from herv import resolve_output_dir; print(resolve_output_dir(sys.argv[2], sys.argv[3]))' \
        "$ROOT/f" "$analysis_root" "$out")
    args+=(--dir-out "$out")
    export ALLELE_LOG_STYLE=pipeline WORKFLOW_CONSOLE="$ROOT/f/console.py"
    launch_workflow "$command" "$python" "$ROOT/f/herv.py" "$out" "$memory" "$interval" \
        "$verbose" 0 "$((1-native))" "$native" "${args[@]}"
}

research_main() {
    local module=$1; shift
    local engine=$module fixed_ref=
    case $module in
        avi_window_enrichment) fixed_ref=alphagenome;;
        herv_region_enrichment) fixed_ref=herv;;
        archaic_tract_enrichment) fixed_ref=archaic;;
        alt_impact_similarity) engine=allele_test;;
    esac
    [[ -z $fixed_ref ]] || engine=enrich_test
    local target=gnomad reference=${fixed_ref:-alphagenome} out= python=${ALLELE_PYTHON:-}
    local memory=${ALLELE_MEMORY_LIMIT_GB:-16} interval=${ALLELE_SCREEN_LOG_INTERVAL:-300}
    local -a args=()
    while (($#)); do
        case "$1" in
            --target) need_value "$@";target=$2;args+=("$1" "$2");shift 2;;
            --ref) need_value "$@";reference=$2;args+=("$1" "$2");shift 2;;
            --out) need_value "$@";out=$2;shift 2;;
            --python) need_value "$@";python=$2;shift 2;;
            --memory-limit-gb) need_value "$@";memory=$2;shift 2;;
            --screen-log-interval) need_value "$@";interval=$2;shift 2;;
            --help-full|-h|--help) exec "${python:-python3}" "$ROOT/f/research_tests.py" --help;;
            *) args+=("$1");shift;;
        esac
    done
    if [[ -z $out ]]; then
        out="$ALLELE_RESULT_ROOT/$module/$target"
        [[ $module != enrich_test ]] || out="$ALLELE_RESULT_ROOT/$module/${reference}_${target}"
    fi
    if [[ -n $fixed_ref ]]; then
        [[ $reference == "$fixed_ref" ]] || fail "$module requires --ref $fixed_ref"
        args+=(--ref "$fixed_ref")
    fi
    python=$(workflow_python "$python" "$HOME/anaconda3/envs/allele3-evolution/bin/python")
    export WORKFLOW_LOG_DIR=$("$python" "$ROOT/f/product_paths.py" "$out" --kind logs)
    workflow_launch "$module" "$python" "$ROOT/f/research_tests.py" "$out" "$memory" "$interval" 0 0 1 \
        "$engine" --out "$out" --replace "${ALLELE_REPLACE:-FALSE}" "${args[@]}"
}

main() {
    case "${1:-}" in
        -h|--help|help) usage ;;
        --version) printf 'allele3 6.4\n' ;;
        run) fail "The workflow must be launched through its generated command file" ;;
        base_occupancy) shift; base_occupancy_main "$@" ;;
        avi_window_enrichment|herv_region_enrichment|archaic_tract_enrichment|alt_impact_similarity|enrich_test|allele_test) research_main "$@" ;;
        hotspots) shift; base_occupancy_main hotspots "$@" ;;
        density) shift; base_occupancy_main density "$@" ;;
        base_simulation) shift; base_occupancy_main base_simulation "$@" ;;
        herv_enrichment) shift; herv_main "$@" ;;
        pipeline|primary|archaic|summary|spatial|alleles|candidates|genotypes|windows|time|selection|ld|report)
            herv_main "$@" ;;
        *) fail "Unknown module: $1 (use --help)" ;;
    esac
}

main "$@"

