#!/usr/bin/env bash
# Run one ancestry per LSF job. Publish only after every fileset is verified.
set -euo pipefail
pop=${1:-}
case "$pop" in
    AFR|AMR|EAS|SAS) ;;
    *) echo "Usage: bash prepare_1kg_pgen.sh AFR|AMR|EAS|SAS [1kg/38 root]" >&2; exit 2 ;;
esac
root=${2:-/work/sph-huangj/data/gen/1kg/38}
base=$root/pfile
keep=$root/id/$pop.id.2col
out=$base/$pop
[[ -s $keep && -s $base/chr1.pgen ]] || { echo "Missing inputs under $root" >&2; exit 1; }
exec 9>"$base/.$pop.lock"
flock -n 9 || { echo "$pop is already running" >&2; exit 1; }
if [[ -e $out || -L $out ]]; then
    echo "Existing $out left untouched. Check it before rebuilding." >&2
    exit 1
fi
tmp=$(mktemp -d "$base/.$pop.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export LC_ALL=C
for file in "$base"/chr*.pgen; do
    src=${file%.pgen}
    dst=$tmp/${src##*/}
    flags=()
    if [[ -s $src.pvar.zst ]]; then flags=(vzs); fi
    awk 'NR==FNR {gsub(/\r/,""); ids[$1 FS $2]=1; next}
         !/^#/ && ($1 FS $2) in ids {print $1,$2}' "$keep" "$src.psam" | sort > "$tmp/expected"
    [[ -s $tmp/expected ]] || { echo "No $pop samples for $src" >&2; exit 1; }
    plink2 --pfile "$src" "${flags[@]}" --keep "$keep" \
        --threads 4 --memory 12000 --make-pgen vzs --out "$dst"
    [[ -s $dst.pgen && -s $dst.pvar.zst && -s $dst.psam ]]
    awk '!/^#/ {print $1,$2}' "$dst.psam" | sort | cmp - "$tmp/expected"
    echo "Verified ${src##*/} $pop ($(wc -l < "$tmp/expected") samples)"
done
rm -- "$tmp/expected"
mv -T -- "$tmp" "$out"
trap - EXIT
echo "Complete: $out"
