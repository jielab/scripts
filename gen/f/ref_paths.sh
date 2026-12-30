# shellcheck shell=bash
# Resolve the genome root for standalone WSL and HPC commands as well as callers.
_ygb_gen_root=${DIR_GEN:-}
if [[ -z $_ygb_gen_root ]]; then
    _ygb_gen_root=$(
        source "$(dirname -- "${BASH_SOURCE[0]}")/../../0f/0os.sh" || exit 1
        printf '%s' "$DIR_GEN"
    ) || return 1
fi
# Prefer the canonical .fasta.gz. An explicit IMP_FASTA37/38 always wins.
ygb_reference_path() {
    local build=$1 name
    local root=$_ygb_gen_root/1hgp/$1 base
    for base in "$root/fasta" "$root"; do
        for name in "GRCH$build.fasta.gz" "GRCH$build.gz" "GRCH$build.fa.gz"; do
            if [[ -s $base/$name ]]; then printf '%s\n' "$base/$name"; return; fi
        done
    done
    printf '%s\n' "$root/fasta/GRCH$build.fasta.gz"
}
export IMP_FASTA37=${IMP_FASTA37:-$(ygb_reference_path 37)}
export IMP_FASTA38=${IMP_FASTA38:-$(ygb_reference_path 38)}
unset -f ygb_reference_path
export IMP_CHAIN_DIR=${IMP_CHAIN_DIR:-/work/sph-huangj/files/liftOver}

# Native CHM13v2.0 panel.
export IMP_REF=${IMP_REF:-$_ygb_gen_root/1kg/chm13}
unset _ygb_gen_root
