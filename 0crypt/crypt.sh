#!/usr/bin/env bash
set -euo pipefail
umask 077
if [[ $# == 0 || $1 == -h || $1 == --help ]]; then
    cat <<'HELP'
YGB | Code the IDs of one BED or BGEN dataset at a time.

Usage:
  ./crypt.sh --dir-in DIR --gen-format bed|bgen --dir-out DIR --chr LIST --key-file FILE [--check]

  --dir-in      Directory with original genotype files and the manually renamed sample files.
  --gen-format  bed   reads chrN.bed, chrN.bim and chrN.fam.raw
                bgen  reads chrN.bgen and chrN.sample.raw
  --dir-out     Write chrN.fam or chrN.sample and a hidden validation record.
                May equal --dir-in. In another directory, only the ID files and validation
                records are placed there. Pass that directory to gen.sh ref-allele --dir-samples.
  --chr         autosome,X,XY,Y,MT or a subset. Absent chromosomes skip. Partial filesets fail.
  --key-file    Use the same key file as for the phenotype IDs.
  --check       Check every requested output against the raw input and key without writing.

No renaming, genotype changes, all.sample access or .link output. Existing different files stop the command.
Runs in the foreground. Wait for PASS on each dataset before starting its ref-allele job.

Examples:
G=/work/sph-huangj/data/gen/ygb
C=autosome,X,XY,Y,MT
K=/work/sph-huangj/files/ygb.key

# One-time setup, only for original uncoded files. Skip this block if .raw already exists.
(
    set -e
    for c in {1..22} X XY Y MT; do
        for f in "$G/37/typ.bed🈲/chr$c.fam" "$G/37/hap.bgen🈲/chr$c.sample" "$G/37/imp.bgen🈲/chr$c.sample"; do
            if [[ -f "$f" && ! -e "$f.raw" && ! -L "$f.raw" ]]; then
                test ! -L "$f"
                test ! -e "${f%/*}/.${f##*/}.crypt.json"
                mv -vn -- "$f" "$f.raw"
            fi
        done
    done
)

./crypt.sh --dir-in "$G/37/typ.bed🈲"  --gen-format bed  --dir-out "$G/37/typ.bed🈲"  --chr "$C" --key-file "$K"
./crypt.sh --dir-in "$G/37/hap.bgen🈲" --gen-format bgen --dir-out "$G/37/hap.bgen🈲" --chr "$C" --key-file "$K"
./crypt.sh --dir-in "$G/37/imp.bgen🈲" --gen-format bgen --dir-out "$G/37/imp.bgen🈲" --chr "$C" --key-file "$K"

# Optional read-only check of typ
./crypt.sh --dir-in "$G/37/typ.bed🈲" --gen-format bed --dir-out "$G/37/typ.bed🈲" --chr "$C" --key-file "$K" --check
HELP
    exit 0
fi
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
py=${CRYPT_PYTHON:-${PHASE_SOFTWARE:-${DIR_WORK:-/work/sph-huangj}/software/phase}/py/bin/python}
if [[ ! -x $py && -z ${CRYPT_PYTHON:-} ]]; then py=python3; fi
exec "$py" -Bu "$here/ygb_ids.py" "$@"
