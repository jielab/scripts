#!/usr/bin/env bash
# Per-chromosome LD pruning and final BED publication for gwas.sh sparseGRM.
set -euo pipefail
mode=$1
out=$2
shift 2
work=$(mktemp -d -- "${out%/*}/.typed-panel.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

case $mode in
    prune)
        src=$1
        chr=$2
        mhc=$3
        shift 3
        # Remaining arguments are the PLINK executable and its resource options.
        qc=(--maf .01 --mac 100 --max-alleles 2 --geno .1 --hwe 1e-15 0)
        # A build conversion retains source row order and marks failed lifts with -1.
        # Only sorted, single-chromosome inputs with positive positions can skip sorting.
        if ! awk '!/^#/ && NF {
            if ($2 <= 0 || (seen && ($1 != chr || $2+0 < prev))) exit 1
            seen=1; chr=$1; prev=$2+0
        }' "$src.pvar"; then
            "$@" --pfile "$src" --chr "$chr" "${qc[@]}" --make-pgen --sort-vars --out "$work/sorted"
            src="$work/sorted"
            qc=()
        fi
        region=(--chr "$chr" --from-bp 1)
        [[ $chr != 6 ]] || region+=(--exclude bed1 "$mhc")
        "$@" --pfile "$src" "${region[@]}" "${qc[@]}" --indep-pairwise 1000kb 0.1 --out "$out"
        # Reapply the same region/QC when extracting by ID. This also excludes
        # a filtered-out record that happens to share a retained variant's ID.
        "$@" --pfile "$src" "${region[@]}" "${qc[@]}" --extract "$out.prune.in" --force-intersect \
            --make-bed --out "$work/panel"
        ;;
    merge)
        "$@" --make-bed --out "$work/panel"
        mv -fT -- "$work/panel.log" "$out.log"
        ;;
    *) echo "Unknown typed-panel operation: $mode" >&2; exit 2 ;;
esac

# Stage PLINK output before replacing any public names: a lifted typ.prune.bed
# or .fam may still be a symlink to GRCh37. Rename over the link itself.
for ext in bed bim fam; do
    [[ -s $work/panel.$ext ]] || { echo "Missing PLINK output $work/panel.$ext" >&2; exit 1; }
done
for ext in bed fam bim; do mv -fT -- "$work/panel.$ext" "$out.$ext"; done
