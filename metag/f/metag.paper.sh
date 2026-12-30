#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
METAG: summarize completed ranked splits for a manuscript.

Usage:
  ./metag.paper.sh run --dat-list england,Wxiamen [options]

Modules:
  run                             Summarize completed samples and generate cohort tables
                                  and figures. No arguments prints this help.

Options:
  --dat-list CSV                  Include all completed ranked samples in the named datasets.
  --sample DATASET/SAMPLE         Select a specific completed sample; repeatable.
  --result-dir DIR                Read one completed ranked sample directly.
                                  Without selectors, run includes all completed datasets.
  --diagnostic-pairs N            Uniform pair sample per sample [100000]; 0 for existing tables only.
  --metadata FILE                 Optional sample, sample_type, library_type TSV for diagnostics.
  --diagnostic-seed N             Same seed as metag.sh [66137].
  --diagnostic-confidence X       Reclassify sampled pairs on the same full DB (repeatable).
  --diagnostic-library DIR        Contrast a second METAG full library at original confidence.
  --check-bins                    Also stream output FASTQ and assignments for integrity/QC.
  --raw-check                     Also verify original R1/R2 and assignment-to-bin order.
  --truth FILE                    Independent TSV (also .gz): ordinal,true_taxid.
                                  For multiple samples include sample (DATASET/SAMPLE).
  --out DIR                       Report root [analysis/metag/paper].
  --config FILE                   Project configuration override.
  --root DIR                      Root override for root-relative configuration paths.
  --submit auto|local|hpc         Execution mode [auto].
  --queue NAME                    LSF queue [v3-6t, 6T RAM nodes].
  --cores N                       Report job CPU allocation [2].
  --mem-gib N                     Report job RAM [2048 GiB; full index preload].
  --hours N                       Report job duration [24].
  --plan-only                     Write job files without submitting.
  -h, --help                      Show this help.

Output:
  metag_diagnostics.zip           Portable diagnostic HTML, TSV, SVG and key ranked results.
  main/index.html                 Links to diagnostics and the original explorer.
  main/ranked/explore.html        Self-contained interactive report with table/SVG export.
  main/ranked/report.html         Detailed QC, manuscript tables and figures.
  main/ranked/                    Tables (TSV), figures (PDF, PNG), sample and evidence data.
  main/ranked/species_evidence_by_dataset.tsv  Human, plant, other mammal and virus calls,
                                  decision evidence, concentration and sequence audit coverage.
  main/ranked/evidence_qc.tsv     Sample-level discrepancies shown in the interactive QC view.
  main/ranked/seal_*.tsv          Seal audit status, per-bin outcomes and occupied windows.
  jobs/run*/                      Commands and parameters. HPC job name: metag.paper.
  logs/run*/                      Status, report log and scheduler output.

Examples:
  ./metag.paper.sh run --dat-list england,Wxiamen
  ./metag.paper.sh run --sample england/ERR14374050 --raw-check
HELP
}

case "${1:-}" in
    ""|-h|--help|--help-full|help) usage; exit 0 ;;
    run) case "${2:-}" in -h|--help) usage; exit 0 ;; esac ;;
    *) printf 'Expected run. Use ./metag.paper.sh -h for help.\n' >&2; exit 2 ;;
esac
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
source "$ROOT/../0f/paper_name.sh"
workflow_paper_name "${BASH_SOURCE[0]}"
source "$ROOT/f/env.sh"
exec "$METAG_PYTHON" "$ROOT/f/rank_paper.py" "$@"
