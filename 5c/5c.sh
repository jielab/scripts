#!/usr/bin/env bash
set -eo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
mode=auto
if [[ $# -eq 0 ]]; then set -- --help; fi
args=("$@")
for ((j=0;j<$#;j++)); do
  case "${args[j]}" in
    --submit) mode=${args[j+1]} ;;
    --submit=*) mode=${args[j]#*=} ;;
  esac
done
case "${1:-}" in -h|--help|'') mode=local ;; esac
export submit="$mode"
if [[ -r "$root/../0f/0os.sh" ]]; then
  source "$root/../0f/0os.sh"
elif [[ "$mode" == auto ]]; then
  if command -v bsub >/dev/null || [[ "$root" == /work/sph-huangj/* ]]; then
    export submit=hpc
  else
    export submit=local
  fi
fi
export PYTHONDONTWRITEBYTECODE=1
python_bin=${FIVEC_PYTHON:-${PYTHON_BIN:-python3}}
if [[ "$submit" == hpc && ! -x "$python_bin" && -x "/work/sph-huangj/.conda/envs/py311/bin/python3" ]]; then
  python_bin="/work/sph-huangj/.conda/envs/py311/bin/python3"
fi
exec "$python_bin" "$root/f/main.py" "${args[@]}"

