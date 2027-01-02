#!/usr/bin/env bash
# Keep the repository's original merger as the only conversion implementation.
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    ""|-h|--help|help) set -- --help ;;
    run) shift ;;
esac
exec "${ALLELE_PYTHON:-python3}" "$here/0.split_alphag.py" --queue "${ALLELE_JOB_QUEUE:-38}" "$@"
