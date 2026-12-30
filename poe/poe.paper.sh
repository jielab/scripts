#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$here/f/env.sh"
source "$here/../0f/matplotlib.sh"
py=$(matplotlib_python)
export MPLBACKEND=Agg
exec "$py" -Bu "$here/f/paper.py" "$@"
