#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ ${1:-} == run ]]; then shift; fi
exec bash "$root/5c.sh" paper "$@"
