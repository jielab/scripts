#!/usr/bin/env bash
set -euo pipefail
bed=${ALLELE_REPEAT_MASK_BED:-$DIR_GEN/1hgp/38/genomicSuperDups.bed}
[[ -f $bed ]] && exit 0
raw=$DIR_GEN/1hgp/38/genomicSuperDups.txt.gz
[[ -f $raw ]] || { echo "Missing segmental-duplication source: $raw" >&2; exit 1; }
mkdir -p -- "$(dirname -- "$bed")"
tmp=$(mktemp "${bed}.tmp.XXXXXX")
trap 'rm -f -- "$tmp"' EXIT
# UCSC fields 2-4 already use BED0 half-open coordinates; do not shift.
gzip -cd -- "$raw" | awk 'BEGIN { OFS="\t" }
    $2 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {
        if ($3 !~ /^[0-9]+$/ || $4 !~ /^[0-9]+$/ || $4 <= $3) exit 1
        print $2,$3,$4
    }' | LC_ALL=C sort -u > "$tmp"
[[ -s $tmp ]] || { echo "No valid canonical intervals in $raw" >&2; exit 1; }
mv -f -- "$tmp" "$bed"
echo "[mask ready] $bed"
