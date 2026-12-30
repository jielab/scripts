#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case "${1:-}" in
    ""|-h|--help|help) exec python3 "$root/f/audit/main.py" --help ;;
    run) shift ;;
    *) echo 'Usage: ./audit.sh run [options]' >&2; exit 2 ;;
esac
case "${1:-}" in -h|--help) exec python3 "$root/f/audit/main.py" --help ;; esac
source "$root/f/env.sh"
exec "$METAG_PYTHON" -B "$root/f/audit/main.py" "$@"
