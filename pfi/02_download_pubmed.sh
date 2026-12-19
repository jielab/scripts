#!/usr/bin/env bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../0f" && pwd)/output_dirs.sh"
script_output_directory_args "${BASH_SOURCE[0]}" "$@" || { return 2 2>/dev/null || exit 2; }
set -- "${SCRIPT_OUTPUT_DIRECTORY_ARGS[@]}"

# Public help returns before runtime setup, input access or job submission.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    case "${1:-}" in
        ""|-h|--help|help)
            cat <<'PUBLIC_ENTRY_HELP'
PFI: Download PubMed baseline and update files.

Usage:
  ./02_download_pubmed.sh run [options]

Modules:
  run                              Download PubMed baseline and update files.

Permanent output directories (legacy options remain accepted):
  --dir-out-pfi_raw DIR
                                  Raw XML and reusable parquet [${DIR_BIG}/pfi]; shared input/output root.

Options:
  --submit auto|local|hpc          Execution mode [auto].
  --plan-only                      Write a local/LSF .cmd without running
  --job-hours N --queue NAME       Requested job duration in hours and LSF queue.
  --download-tool NAME             Download backend
  --concurrent-downloads N --connections-per-server N Download limits
  -h, --help                       Show this help.

Stage settings (environment):
  PFI_PYTHON_BIN [python]
  PFI_DOWNLOAD_TOOL [aria2]
  PFI_DOWNLOAD_MAX_TRIES [20]
  PFI_DOWNLOAD_RETRY_WAIT [30]
  PFI_DOWNLOAD_TIMEOUT [60]
  PFI_DOWNLOAD_CONNECT_TIMEOUT [30]
  PFI_TEST_MODE [0]

Examples:
  ./02_download_pubmed.sh run --plan-only
  ./02_download_pubmed.sh run
PUBLIC_ENTRY_HELP
            exit 0 ;;
        all) printf 'Use run for the complete workflow; see -h.\n' >&2; exit 2 ;;
    esac
fi
# Resolve shared roots from this checkout, independent of the current directory.
_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
submit=${submit:-${SUBMIT:-auto}}
source "$_paths_directory/0f/0os.sh"
unset _paths_directory


# Resolve --dir-dat/--dir-big/--dir-tmp through the shared path table.
source "$SCRIPTS_ROOT/0f/project_entry.sh"
project_workflow_init "$@" || exit $?
set -- "${WORKFLOW_ARGS[@]}"
if [[ ${1:-} == run ]]; then shift; fi

# Public directory options use --dir-XXX; legacy spellings remain compatible.
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    source "${SCRIPTS_ROOT}/0f/cli_dirs.sh"
    script_directory_args "$(realpath -- "${BASH_SOURCE[0]}")" "$@"
    set -- "${SCRIPT_DIRECTORY_ARGS[@]}"
    unset SCRIPT_DIRECTORY_ARGS
fi
set -euo pipefail


# Command-line help
usage() {
	bash "${BASH_SOURCE[0]}" --help
}

ANALYSIS_ROOT=${PFI_ANALYSIS_ROOT:-${ANALYSIS_ROOT}/pfi}
RAW_ROOT=${PFI_RAW_ROOT:-${RAW_ROOT:-${DIR_BIG}/pfi}}
PFI_PYTHON_BIN=${PFI_PYTHON_BIN:-python}
PFI_DOWNLOAD_TOOL=${PFI_DOWNLOAD_TOOL:-aria2}
ARIA2_MAX_CONCURRENT_DOWNLOADS=${ARIA2_MAX_CONCURRENT_DOWNLOADS:-2}
ARIA2_MAX_CONNECTION_PER_SERVER=${ARIA2_MAX_CONNECTION_PER_SERVER:-1}
ARIA2_SPLIT=${ARIA2_SPLIT:-1}
ARIA2_MIN_SPLIT_SIZE=${ARIA2_MIN_SPLIT_SIZE:-20M}
PFI_DOWNLOAD_MAX_TRIES=${PFI_DOWNLOAD_MAX_TRIES:-20}
PFI_DOWNLOAD_RETRY_WAIT=${PFI_DOWNLOAD_RETRY_WAIT:-30}
PFI_DOWNLOAD_TIMEOUT=${PFI_DOWNLOAD_TIMEOUT:-60}
PFI_DOWNLOAD_CONNECT_TIMEOUT=${PFI_DOWNLOAD_CONNECT_TIMEOUT:-30}
PFI_TEST_MODE=${PFI_TEST_MODE:-0}


# Command-line arguments
while (($#)); do
	case "$1" in
		--analysis-root)
			ANALYSIS_ROOT=${2:?ERROR: --analysis-root requires DIR}
			shift 2
			;;
		--raw-root)
			RAW_ROOT=${2:?ERROR: --raw-root requires DIR}
			shift 2
			;;
		--python)
			PFI_PYTHON_BIN=${2:?ERROR: --python requires FILE}
			shift 2
			;;
		--download-tool)
			PFI_DOWNLOAD_TOOL=${2:?ERROR: --download-tool requires aria2 or wget}
			shift 2
			;;
		--concurrent-downloads)
			ARIA2_MAX_CONCURRENT_DOWNLOADS=${2:?ERROR: --concurrent-downloads requires N}
			shift 2
			;;
		--connections-per-server)
			ARIA2_MAX_CONNECTION_PER_SERVER=${2:?ERROR: --connections-per-server requires N}
			shift 2
			;;
		--split)
			ARIA2_SPLIT=${2:?ERROR: --split requires N}
			shift 2
			;;
		--min-split-size)
			ARIA2_MIN_SPLIT_SIZE=${2:?ERROR: --min-split-size requires SIZE}
			shift 2
			;;
		--max-tries)
			PFI_DOWNLOAD_MAX_TRIES=${2:?ERROR: --max-tries requires N}
			shift 2
			;;
		--retry-wait)
			PFI_DOWNLOAD_RETRY_WAIT=${2:?ERROR: --retry-wait requires SEC}
			shift 2
			;;
		--timeout)
			PFI_DOWNLOAD_TIMEOUT=${2:?ERROR: --timeout requires SEC}
			shift 2
			;;
		--connect-timeout)
			PFI_DOWNLOAD_CONNECT_TIMEOUT=${2:?ERROR: --connect-timeout requires SEC}
			shift 2
			;;
		--test-mode)
			case "${2,,}" in true | 1 | yes) PFI_TEST_MODE=1 ;; false | 0 | no) PFI_TEST_MODE=0 ;; *)
				echo "ERROR: --test-mode requires TRUE or FALSE" >&2
				exit 2
				;;
			esac
			shift 2
			;;
		-h | --help)
			usage
			exit 0
			;;
		*)
			echo "ERROR: unknown option: $1" >&2
			usage >&2
			exit 2
			;;
	esac
done
case "$PFI_DOWNLOAD_TOOL" in aria2 | wget) ;; *)
	echo "ERROR: --download-tool must be aria2 or wget" >&2
	exit 2
	;;
esac
export PFI_ANALYSIS_ROOT=$ANALYSIS_ROOT
export ANALYSIS_ROOT RAW_ROOT PFI_PYTHON_BIN PFI_TEST_MODE


# Shell options, paths, and shared inputs
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PFI_ROOT="$SCRIPT_DIR"
cd "$PFI_ROOT"
source "$PFI_ROOT/conf/pfi_paths.sh"
check_raw_mounts

mkdir -p "$PUBMED_BASELINE_DIR" "$PUBMED_UPDATE_DIR" "$LOG_DIR"

LOG_FILE="$LOG_DIR/02_download_pubmed.log"
exec > >(tee -a "$LOG_FILE") 2>&1
echo "===== 02_download_pubmed.sh started at $(date -Is) ====="
echo "Logging to: $LOG_FILE"

# NCBI FTP/HTTPS can intermittently close TLS handshakes when many files are
# opened in parallel. Use conservative defaults; override from the shell if needed.

download_dir() {
	local url="$1"
	local outdir="$2"
	local listfile="$3"
	local limit="$4"
	local missing_listfile="${listfile%.txt}_missing.txt"
	local pattern='pubmed*.xml.gz'

	mkdir -p "$outdir"
	echo "Creating URL list from: $url"

	"$PFI_PYTHON_BIN" f/make_url_list_from_ncbi_dir.py \
		--url "$url" \
		--pattern 'pubmed.*\.xml\.gz$' \
		--out "$listfile" \
		--limit "$limit"

	local n
	n=$(wc -l <"$listfile")
	if [[ "$n" -eq 0 ]]; then
		echo "ERROR: no pubmed*.xml.gz URLs found from $url" >&2
		exit 1
	fi

	"$PFI_PYTHON_BIN" - "$listfile" "$outdir" "$missing_listfile" <<'PY'
import os
import sys
from urllib.parse import urlparse

listfile, outdir, missing_listfile = sys.argv[1:]
missing = []

with open(listfile, encoding="utf-8") as f:
    for line in f:
        url = line.strip()
        if not url:
            continue
        name = os.path.basename(urlparse(url).path)
        target = os.path.join(outdir, name)
        aria2 = target + ".aria2"
        if not os.path.exists(target) or os.path.exists(aria2):
            missing.append(url)

with open(missing_listfile, "w", encoding="utf-8") as f:
    for url in missing:
        f.write(url + "\n")
PY

	local n_missing
	n_missing=$(wc -l <"$missing_listfile")
	echo "Found $n URLs; $n_missing need download/resume in $outdir"
	if [[ "$n_missing" -eq 0 ]]; then
		local downloaded
		local incomplete
		downloaded=$(find "$outdir" -maxdepth 1 -name "$pattern" | wc -l)
		incomplete=$(find "$outdir" -maxdepth 1 -name '*.aria2' | wc -l)
		rm -f "$missing_listfile"
		echo "Download status for $outdir:"
		echo "  URL list: $n"
		echo "  Directory has $downloaded .xml.gz files"
		echo "  Directory has $incomplete .aria2 resume files"
		echo "  Still need download/resume: 0"
		echo "OK: PubMed download complete for $outdir."
		return 0
	fi

	echo "Downloading/resuming $n_missing files to $outdir"
	echo "aria2 parallel settings:"
	echo "  max concurrent downloads: $ARIA2_MAX_CONCURRENT_DOWNLOADS"
	echo "  max connections per server: $ARIA2_MAX_CONNECTION_PER_SERVER"
	echo "  split per file: $ARIA2_SPLIT"
	echo "  min split size: $ARIA2_MIN_SPLIT_SIZE"
	local download_status=0
	if [[ "$PFI_DOWNLOAD_TOOL" == "aria2" && -n "$(command -v aria2c || true)" ]]; then
		local aria2_args=(
			--continue=true
			--max-concurrent-downloads="$ARIA2_MAX_CONCURRENT_DOWNLOADS"
			--max-connection-per-server="$ARIA2_MAX_CONNECTION_PER_SERVER"
			--split="$ARIA2_SPLIT"
			--min-split-size="$ARIA2_MIN_SPLIT_SIZE"
			--dir="$outdir"
			--input-file="$missing_listfile"
			--allow-overwrite=false
			--auto-file-renaming=false
			--file-allocation=none
			--max-tries="$PFI_DOWNLOAD_MAX_TRIES"
			--retry-wait="$PFI_DOWNLOAD_RETRY_WAIT"
			--timeout="$PFI_DOWNLOAD_TIMEOUT"
			--connect-timeout="$PFI_DOWNLOAD_CONNECT_TIMEOUT"
			--lowest-speed-limit=1K
			--summary-interval=60
			--console-log-level=warn
			--log="${missing_listfile%.txt}.aria2.log"
			--log-level=notice
		)
		set +e
		aria2c "${aria2_args[@]}"
		download_status=$?
		set -e
	else
		echo "Using wget downloader. Select it explicitly with: ./02_download_pubmed.sh --download-tool wget"
		local wget_args=(
			--continue
			--tries="$PFI_DOWNLOAD_MAX_TRIES"
			--waitretry="$PFI_DOWNLOAD_RETRY_WAIT"
			--timeout="$PFI_DOWNLOAD_TIMEOUT"
			--no-use-server-timestamps
			--directory-prefix="$outdir"
			--input-file="$missing_listfile"
		)
		set +e
		wget "${wget_args[@]}"
		download_status=$?
		set -e
	fi

	"$PFI_PYTHON_BIN" - "$listfile" "$outdir" "$missing_listfile" <<'PY'
import os
import sys
from urllib.parse import urlparse

listfile, outdir, missing_listfile = sys.argv[1:]
missing = []

with open(listfile, encoding="utf-8") as f:
    for line in f:
        url = line.strip()
        if not url:
            continue
        name = os.path.basename(urlparse(url).path)
        target = os.path.join(outdir, name)
        aria2 = target + ".aria2"
        if not os.path.exists(target) or os.path.exists(aria2):
            missing.append(url)

with open(missing_listfile, "w", encoding="utf-8") as f:
    for url in missing:
        f.write(url + "\n")
PY

	local downloaded
	local incomplete
	local remaining
	downloaded=$(find "$outdir" -maxdepth 1 -name "$pattern" | wc -l)
	incomplete=$(find "$outdir" -maxdepth 1 -name '*.aria2' | wc -l)
	remaining=$(wc -l <"$missing_listfile")

	echo "Download status for $outdir:"
	echo "  URL list: $n"
	echo "  Directory has $downloaded .xml.gz files"
	echo "  Directory has $incomplete .aria2 resume files"
	echo "  Still need download/resume: $remaining"

	if [[ "$download_status" -ne 0 || "$remaining" -ne 0 || "$incomplete" -ne 0 ]]; then
		echo "ERROR: PubMed download is incomplete for $outdir." >&2
		echo "Re-run this script to resume: ./02_download_pubmed.sh" >&2
		if [[ "$remaining" -gt 0 ]]; then
			echo "First missing/incomplete URLs are listed in: $missing_listfile" >&2
			head -20 "$missing_listfile" >&2
		fi
		if [[ "$download_status" -eq 0 ]]; then
			return 1
		fi
		return "$download_status"
	fi

	rm -f "$missing_listfile"
	echo "OK: PubMed download complete for $outdir."
}

limit=0
if [[ "$PFI_TEST_MODE" == "1" ]]; then
	limit=3
	echo "Test mode: downloading only the first 3 baseline/update files."
fi

echo "Downloading PubMed baseline XML files to: $PUBMED_BASELINE_DIR"
download_dir "https://ftp.ncbi.nlm.nih.gov/pubmed/baseline/" \
	"$PUBMED_BASELINE_DIR" "$LOG_DIR/pubmed_baseline_urls.txt" "$limit"

echo "Downloading PubMed daily update XML files to: $PUBMED_UPDATE_DIR"
download_dir "https://ftp.ncbi.nlm.nih.gov/pubmed/updatefiles/" \
	"$PUBMED_UPDATE_DIR" "$LOG_DIR/pubmed_update_urls.txt" "$limit"

echo "Downloaded baseline files:"
find "$PUBMED_BASELINE_DIR" -name 'pubmed*.xml.gz' | wc -l

echo "Downloaded update files:"
find "$PUBMED_UPDATE_DIR" -name 'pubmed*.xml.gz' | wc -l
