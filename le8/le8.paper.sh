#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case ${1:-} in
    run) shift; exec bash "$root/le8.sh" evaluate_predictions "$@" ;;
    ""|-h|--help) echo "Usage: ./le8.paper.sh run [--traits CSV] [--submit auto|hpc|local] [--tables-only]"
        echo "Alias for ./le8.sh evaluate_predictions. Read fit_risk_models/, prepare_cv_folds/ and weights under --model-root.
Run frozen inference on CPU, then evaluate and rebuild paper/. No GPU job." ;;
    *) echo "Specify run or -h." >&2; exit 2 ;;
esac
