#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$here/f/env.sh"
case ${1:-run} in
    check|run) ;;
    test) exec "$POE_PYTHON" -B "$here/f/test_poe.py" ;;
    -h|--help|help)
        cat <<'HELP'
YGB POE | Linux x86_64, existing gen/phase.sh and gen/impute.sh runtimes
  ./install.sh run     Fetch missing THORIN, KING, REGENIE, sex-specific maps and chain
  ./install.sh check   Offline tool check only
  ./install.sh test    Offline numerical and PLINK tests
Examples
  cd /work/sph-huangj/scripts/poe
  ./install.sh run
  ./poe.sh check
  ./1.king.sh
  # After king.poe/READY.json, run ./2.phase.sh
Set POE_SOFTWARE to relocate the installation. Compute jobs never download files.
HELP
        exit 0 ;;
    *) exit 2 ;;
esac
root=$POE_SOFTWARE
get_file(){
    local url=$1 out=$2 expected=$3
    if [[ ! -s $out ]]; then
        curl -fLS --retry 4 --connect-timeout 30 "$url" -o "$tmp/file"
        printf '%s  %s\n' "$expected" "$tmp/file" | sha256sum -c -
        mv "$tmp/file" "$out"
    else
        printf '%s  %s\n' "$expected" "$out" | sha256sum -c -
    fi
}
if [[ ${1:-run} == run ]]; then
    [[ $(uname -sm) == 'Linux x86_64' ]] || exit 2
    mkdir -p "$root/bin"
    tmp=$(mktemp -d "$root/.install.XXXXXX")
    trap 'rm -rf -- "$tmp"' EXIT
    if [[ $THORIN == "$root/bin/thorin" ]]; then
        get_file https://raw.githubusercontent.com/RJHFMSTR/THORIN/76ece99787ef1be60cf63857d9fbd7d6d04865b8/bin/thorin_v1.3_static "$THORIN" 7c4fb8db5625c6e7d33b008e2088cce9a81853e9d38a4fc296bf21a5447d9ba4
        chmod 755 "$THORIN"
    fi
    if ! command -v "$KING" >/dev/null; then
        get_file https://www.kingrelatedness.com/Linux-king.tar.gz "$tmp/king.tgz" cbe78fc5a3b35e05ded2e51a4491cf709026391ff4aa2db6186ca255f64e33a9
        tar -xzf "$tmp/king.tgz" -C "$tmp" king
        install -m 755 "$tmp/king" "$root/bin/king"
    fi
    if ! command -v "$REGENIE" >/dev/null; then
        get_file https://github.com/rgcgithub/regenie/releases/download/v4.1.3/regenie_v4.1.3.gz_x86_64_Linux.zip "$tmp/reg.zip" 6e271dbcbeee2326fbba67de6297a137b56e6b2661b1aa510a62c40dba286b10
        "$POE_PYTHON" -m zipfile -e "$tmp/reg.zip" "$tmp/"
        install -m 755 "$tmp/regenie_v4.1.3.gz_x86_64_Linux" "$root/bin/regenie"
    fi
    get_file https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz "$root/back.chain.gz" 14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1
    if [[ ! -e "$root/Refined_EUR_genetic_map_b37" ]]; then
        get_file https://raw.githubusercontent.com/cbherer/Bherer_etal_SexualDimorphismRecombination/0456f74ab8a2dce4d5172914bb799ff3d26d0b43/Refined_EUR_genetic_map_b37.tar.gz "$tmp/maps.tgz" eae6191c837a8dc3f9e418b590d69e92a44cb0a3281d7fc5341b4987265b29ec
        tar --warning=no-unknown-keyword -xzf "$tmp/maps.tgz" -C "$tmp" --no-same-owner
        mv "$tmp/Refined_EUR_genetic_map_b37" "$root/"
    fi
fi
exec bash "$here/poe.sh" tools
