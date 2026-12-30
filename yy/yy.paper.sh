#!/usr/bin/env bash
set -euo pipefail
if [[ $# == 0 || ${1:-} == -h || ${1:-} == --help ]]; then
    cat <<'HELP'
YY | Publication figures and tables from completed YY analyses

Usage:
  ./yy.paper.sh                      Show this help.
  ./yy.paper.sh run|each|ehj|each,ehj|final|ehj-figures|verify|cad|submission|duration|incident [options]

Modules:
  twins                            Summarize saved history and risk twin analyses (default CAD).
  run                              Publish selected trait reports and BWAS summaries. The default six-outcome, three-assay run also builds the final CAD submission and fits the incident CAD models for Table S13.
  each                             Render each full-follow-up report from the saved estimates. report and paper are aliases.
  ehj                              Link all six saved studies and build one CAD-led clinical research article.
  final                            Rebuild final CAD Figures 1–5, S1–S8, graphical abstract and table sources.
                                   Accepts --source-book XLSX for an aggregate-only redraw and --output-dir DIR.
  ehj-figures                      Draw EHJ Figures 1-4, S1-S7 and both abstract layouts from aggregate data.
                                   Use --snapshot for the bundled release or --analysis-root DIR for a live YY run.
                                   Use --verify-submission DIR_OR_ZIP to compare the drawings to the Word and PPTX files.
  verify                           Compare final results and image fingerprints with the submission.
                                   Accepts --output-dir DIR and --exact-images.
  cad                              Rebuild the four main CAD figures, eight supplementary figures and editable graphical abstract.
                                   Accepts --analysis-root DIR, --source-book CAD_figure_data.xlsx and --output-dir DIR.
  submission                       Redraw CAD submission figures, the graphical abstract, supplements and the five-figure PowerPoint deck.
                                   Accepts --analysis-root DIR, --source-book XLSX and --output-dir DIR.
  incident                         Ten-year incident CAD in the all-source-screened cohort. Write Supplementary Table S13.
                                   Accepts --supp-template DOCX to use a later supplement with Tables S1–S12.
  duration                         Reproduce the earlier CAD fixed-duration sensitivity analysis.
                                   Add --ygb-phe DIR for full-horizon NMR and blood panels.
  each,ehj                         Schedule the article after all six trait summaries succeed.

Options:
  --Y CSV                          Outcomes [cvd_cad,stroke_i,cvd_pad,cvd_afib,cvd_hfail,mi].
  --biom prot,met,bbc              Assays [all three]. Accepts a comma-separated subset.
  --python FILE                    Python environment for workbook input and plotting.
  --analysis-root DIR              Project analysis directory.
  --plan-dir DIR                   Directory for the generated plan.
  --queue NAME                     LSF CPU queue [33].
  --cores N                        CPU budget per analysis job [HPC 20, local 16].
  --jobs-N N                       Concurrent local jobs.
  --submit auto|local|hpc           Auto-detect local execution or LSF [auto].
  --wait TRUE|FALSE                Wait for submitted jobs [FALSE].
  --plan-only                      Write the plan and commands without starting work.
  -h, --help                       Show this help.

Outputs:
  analysis/yy/paper/ehj/incident_cad/  Updated supplement with Table S13 and CAD_incident_glmnet.xlsx.
  analysis/yy/paper/ehj/cad_final/  Final submission figures, Figure5.jpg and CAD_figure_data.xlsx.
  analysis/yy/paper/bwas/          YY_BWAS.xlsx and CAD_BWAS_priority.pdf for the default run.
  analysis/yy/paper/ehj/cad_submission/ Revised CAD plates, editable graphical abstract and aggregate source workbook.
  analysis/yy/paper/ehj/submission/ Five main figures and available FigS17–FigS22 candidates.
  analysis/yy/paper/ehj/           One manuscript, structured abstracts, six main figures, 16 supplements and Six_outcomes.xlsx.
  analysis/yy/paper/<trait>/full_followup/  Date distributions, joint timing, AUCs and marker profiles.
  analysis/yy/paper/ehj/full_followup/      Six-outcome comparison and CAD figures.
  analysis/yy/paper/<trait>/       Fig1–5, Figs1–12 and GraphicalAbstract, each with PDF, 600-dpi PNG and .out.xlsx.
                                   A single-assay report uses a prot/ or met/ subdirectory.

Examples:
  ./yy.paper.sh run
  ./yy.paper.sh ehj-figures --snapshot
  ./yy.paper.sh each --Y cvd_cad --biom prot,met
HELP
    exit 0
fi
root=$(cd -- "$(dirname -- "$0")" && pwd -P)
if [[ ${1:-} == ehj-figures ]]; then
    shift
    project_root=${DIR_WORK:-$(dirname "$(dirname "$root")")}
    default_python=python3
    if [[ -x "$project_root/.conda/envs/le8/bin/python3" ]]; then
        default_python="$project_root/.conda/envs/le8/bin/python3"
    fi
    export PYTHONDONTWRITEBYTECODE=1
    export MPLBACKEND=Agg
    exec "${YY_PYTHON:-${LE8_PYTHON:-$default_python}}" "$root/f/ehj_submission.py" "$@"
fi
if [[ ${1:-} == twins || ${1:-} == verify || ${1:-} == final || ${1:-} == cad || ${1:-} == submission || ${1:-} == duration ]]; then
    module=$1
    shift
    source "$root/../0f/local_runtime.sh"
    project_root=${DIR_WORK:-$(dirname "$(dirname "$root")")}
    default_python=$(workflow_local_runtime le8 python3 python3)
    if [[ -x "$project_root/.conda/envs/le8/bin/python3" ]]; then
        default_python="$project_root/.conda/envs/le8/bin/python3"
    fi
    python_bin=${YY_PYTHON:-${LE8_PYTHON:-$default_python}}
    if [[ $module == twins ]]; then
        exec "$python_bin" "$root/f/twin_report.py" --analysis-root "${YY_ANALYSIS_ROOT:-$project_root/analysis/yy}" "$@"
    fi
    if [[ $module == verify ]]; then
        exec "$python_bin" "$root/f/ehj_verify.py" --output-dir "${YY_ANALYSIS_ROOT:-$project_root/analysis/yy}/paper/ehj/cad_final" "$@"
    fi
    if [[ $module == final ]]; then
        exec "$python_bin" "$root/f/ehj_revision.py" --final --analysis-root "${YY_ANALYSIS_ROOT:-$project_root/analysis/yy}" "$@"
    fi
    if [[ $module == cad ]]; then
        exec "$python_bin" "$root/f/ehj_revision.py" --analysis-root "$project_root/analysis/yy" "$@"
    fi
    if [[ $module == duration ]]; then
        exec "$python_bin" "$root/f/cad_history_duration.py" --yy-dir "$root" --analysis-root "$project_root/analysis/yy" "$@"
    fi
    exec "$python_bin" "$root/f/submission_paper.py" "$@"
fi
action=paper
case "${1:-}" in incident) action=incident; shift ;; run) action=publish; shift ;; each,ehj) action=each_ehj; shift ;; ehj) action=ehj; shift ;; each|report|paper) shift ;; ""|--*) ;; *) echo "Expected each, ehj, or each,ehj" >&2; exit 2 ;; esac
source "$root/f/entry.sh" "$action" "$@"
