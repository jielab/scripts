#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    run) shift; exec bash "$root/le8.sh" paper "$@" ;;
    ""|-h|--help) echo "Usage: ./le8.paper.sh run [--traits CSV] [--submit auto|hpc|local] [--tables-only]"
        echo "Read main/Y. Write paper/ (flat). M6 vs M3, exploratory M4, interactions, molecular and pathway validation. tail_P95.csv includes measured BMI, LDL-C and joint BP. Tail.xlsx includes zero scores, tail PPV, recall and matched counts. Proxy.xlsx contains plasma assignment, genetic adjustment, both assays, transport and longitudinal validation." ;;
    *) echo "Specify run or -h." >&2; exit 2 ;;
esac
