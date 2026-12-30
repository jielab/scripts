#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$here/f/env.sh"
if [[ $# == 0 || $1 == help || $1 == -h || $1 == --help ]]; then
    exec python3 -B "$here/f/poe.py" -h
fi
case $1 in
    run|check|tools|worker) poe_execute "$@" ;;
    *) echo 'Use ./1.king.sh, ./2.phase.sh or ./poe.sh run. See ./poe.sh --help.' >&2; exit 2 ;;
esac
