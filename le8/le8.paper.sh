#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    run) shift; exec bash "$root/le8.sh" paper "$@" ;;
    ""|-h|--help) echo "Usage: ./le8.paper.sh run [--traits CSV] [--submit auto|hpc|local] [--tables-only]"
        echo "Read main/Y and pool compatible runs into paper/. CVD.xlsx, Validation.xlsx, Standard.xlsx, Four.xlsx, Tail.xlsx, Biom.xlsx,
Proxy.xlsx and Evidence.xlsx with optional mechanism layers." ;;
    *) echo "Specify run or -h." >&2; exit 2 ;;
esac
