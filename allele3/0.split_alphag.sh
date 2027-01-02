#!/usr/bin/env bash
# Keep the repository's original merger as the only conversion implementation.
set -euo pipefail
export WORKFLOW_NEEDS_R=0
unset WORKFLOW_JOB_NAME
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    ""|-h|--help|help) set -- --help ;;
    run) shift ;;
esac
exec "${ALLELE_PYTHON:-python3}" "$here/0.split_alphag.py" --queue "${ALLELE_JOB_QUEUE:-38}" "$@"
