#!/usr/bin/env bash
set -euo pipefail
cd /work/sph-huangj
du -x -B1 --threshold=1099511627777 --exclude='./analysis/metag' --null . |
LC_ALL=C gawk -v RS='\0' -v root="$PWD" '
{
  size = $1
  path = substr($0, index($0, "\t")+1)
  if (!(path in parent))
    printf "%.4f TiB\t%s%s\n", size/1099511627776, root, substr(path,2)
  if (sub(/\/[^/]+$/, "", path)) parent[path]=1
}' | sort -nr
