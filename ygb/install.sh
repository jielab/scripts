#!/usr/bin/env bash
set -euo pipefail
case ${1:-} in
    env|run|phase) mode=$1 ;;
    ""|-h|--help|help)
        echo 'Usage: ./install.sh env|run|phase'
        echo '  env   Check or install the imputation tools.'
        echo '  phase Install SHAPEIT5 5.1.2, its private Python runtime and GRCh38 maps on the login node.'
        echo '  run   Also check IMPUTE5 and the reference files.'
        exit 0 ;;
    *) echo 'Usage: ./install.sh env|run|phase' >&2; exit 2 ;;
esac
[[ $# == 1 ]] || { echo 'Usage: ./install.sh env|run|phase' >&2; exit 2; }
caller_python=$(command -v python3 || true)
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# Run only on the login node. This installation is independent of ygb-impute.
if [[ $mode == phase ]]; then
    [[ -z ${LSB_JOBID:-} ]] || { echo 'Run ./install.sh phase on the Internet-connected login node.' >&2; exit 2; }
    [[ $(uname -sm) == 'Linux x86_64' ]] || { echo 'This SHAPEIT5 build needs Linux x86_64.' >&2; exit 2; }
    root=${PHASE_SOFTWARE:-${DIR_WORK:-/work/sph-huangj}/software/phase}
    mkdir -p -- "$root"
    root=$(cd "$root" && pwd -P)
    exec 8>"$root/install.lock"
    flock 8
    mkdir -p "$root"/{pkgs,maps}
    unset PYTHONHOME PYTHONPATH PIP_TARGET PIP_PREFIX PIP_USER PIP_ROOT PIP_PYTHON
    export PYTHONNOUSERSITE=1
    phase_fetch() {
        local url=$1 out=$2 sha=$3
        if [[ -s $out ]] && printf '%s  %s\n' "$sha" "$out" | sha256sum --check --quiet 2>/dev/null; then return; fi
        echo "Fetching ${out##*/}"
        curl -fsSL --retry 3 --connect-timeout 20 --max-time 600 "$url" -o "$out.part"
        printf '%s  %s\n' "$sha" "$out.part" | sha256sum --check --quiet
        mv -f -- "$out.part" "$out"
    }
    # Keep the package versions and integrity checks inside the installer.
    phase_packages() {
        cat <<'PACKAGES'
47aeeeed31b42cd8c8c41c4b5feb14a4bf616c228e4f287f44d405c4d129c9b8  conda-forge/linux-64/libgcc-15.3.0-h3363355_8.conda
1c8eed71afb44eb91bb021853327bf9ae32d42087cb099a2af129000b1cebabb  conda-forge/linux-64/liblzma-5.8.5-h7cc23a3_0.conda
0b0ff174da9faea7d76cbb844cc6bc566a1bb2ab7a03d1d4d2959ea984d247c3  conda-forge/linux-64/libzlib-1.3.2-hc0fcb76_4.conda
82e134c8a08b1eed9a2ed8ab578b89aa1730dcde3dea8dd87645ed0637878e54  conda-forge/linux-64/libdeflate-1.25-hd45a770_1.conda
e546a3e062696e7376fb7c16aede6169a1e0a4aefbce0f4164c1bc83d89dbb7e  conda-forge/linux-64/libstdcxx-15.3.0-h934c35e_8.conda
1a0d382c515ebf55f8ee1f38c8b81bc95af5c2acc42ad53b66bc5df932032f96  conda-forge/linux-64/bzip2-1.0.8-hda65f42_10.conda
47d682b9f6d6ec9eb1a6e6c3e75ea6273e899e78fb7fc59f81d39745009fbc60  conda-forge/linux-64/zstd-1.5.7-hb78ec9c_7.conda
dc19dfc636c363871763384219269ce6a027fcf3831f17e018caeecb2ffbb20a  conda-forge/linux-64/libboost-1.85.0-h0ccab89_4.conda
fe38caf42d82a056ad53cd975b8bfd9bc4917bf39972f33a7681dcdc295aae48  bioconda/linux-64/shapeit5-5.1.2-h2f8506a_1.conda
PACKAGES
    }
    digest=$(phase_packages | sha256sum | cut -d' ' -f1)
    tool="$root/shapeit/bin/SHAPEIT5_phase_common"
    if [[ ! -x $tool || ! -s $root/shapeit/.ygb-phase || $(cat "$root/shapeit/.ygb-phase" 2>/dev/null) != "$digest" ]]; then
        phase_fetch https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2 \
            "$root/pkgs/micromamba.tar.bz2" 9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b
        tar -xjf "$root/pkgs/micromamba.tar.bz2" -C "$root" bin/micromamba
        printf '@EXPLICIT\n' > "$root/explicit.txt"
        while read -r sha path; do
            pkg="$root/pkgs/${path##*/}"
            phase_fetch "https://conda.anaconda.org/$path" "$pkg" "$sha"
            printf 'file://%s#%s\n' "$pkg" "$sha" >> "$root/explicit.txt"
        done < <(phase_packages)
        action=create
        if [[ -d $root/shapeit/conda-meta ]]; then action=install; fi
        MAMBA_ROOT_PREFIX="$root/mamba" "$root/bin/micromamba" "$action" -y --no-rc --offline \
            -p "$root/shapeit" -f "$root/explicit.txt"
        printf '%s\n' "$digest" > "$root/shapeit/.ygb-phase"
    fi
    "$tool" --help >"$root/version.txt"
    grep -E 'Version.*5\.1\.2([ /]|$)' "$root/version.txt"
    grep -q -- '--haploids' "$root/version.txt"
    if [[ ! -x $root/py/bin/python ]]; then
        py=""
        envs=${DIR_WORK:-/work/sph-huangj}/.conda/envs
        for x in "${PYTHON312:-}" \
                 "${IMP_ENV:-$envs/ygb-impute}/bin/python" "$envs/py311/bin/python3" \
                 "$(command -v python3.12 || true)" "$caller_python"; do
            if [[ -x $x ]] && "$x" -I -c 'import sys,venv; sys.exit(not ((3,10)<=sys.version_info[:2]<=(3,12)))' 2>/dev/null; then
                py=$x; break
            fi
        done
        [[ -n $py ]] || { echo 'Set PYTHON312 to a Python 3.10-3.12 executable and retry.' >&2; exit 1; }
        "$py" -m venv --without-pip "$root/py"
    fi
    py="$root/py/bin/python"
    "$py" -I -c 'import os,sys; assert sys.prefix != sys.base_prefix and os.path.samefile(sys.prefix,sys.argv[1])' "$root/py"
    check='import numpy,cyvcf2,pgenlib,pysam.bcftools; from importlib.metadata import version; assert version("pycryptodome") and numpy.__version__=="1.26.4" and version("cyvcf2")=="0.31.1" and version("pgenlib")=="0.95.2"'
    if ! "$py" -I -c "$check" 2>/dev/null; then
        pip_cmd=("$py" -m pip)
        if ! "$py" -m pip --version &>/dev/null && ! "$py" -m ensurepip --upgrade; then
            pip_cmd=("$caller_python" -m pip --python "$py")
        fi
        "${pip_cmd[@]}" install --disable-pip-version-check --no-user --only-binary=:all: \
            numpy==1.26.4 cyvcf2==0.31.1 pgenlib==0.95.2 'pysam>=0.22,<0.25' 'pycryptodome>=3.20,<4'
        "$py" -I -c "$check"
    fi
    maps=https://raw.githubusercontent.com/odelaneau/shapeit/c34d4db3e99a2f7e23deb727671ae260901a5886/resources/maps/b38
    map_list=$("$py" -B "$here/f/phase.py" --list-install-maps)
    [[ $(wc -l <<< "$map_list") == 25 ]] || { echo "Expected 25 GRCh38 maps" >&2; exit 1; }
    while read -r sha file; do
        phase_fetch "$maps/$file" "$root/maps/$file" "$sha"
    done <<< "$map_list"
    (cd "$root/maps" && sha256sum --quiet -c - <<< "$map_list")
    echo "SHAPEIT5 and 25 GRCh38 maps ready at $root"
    exit 0
fi

source "$here/f/ref_paths.sh"
base=$IMP_REF
software=${IMP_SOFTWARE:-/work/sph-huangj/software/impute}
if [[ ! -v IMP_SOFTWARE && ! -f $software/micromamba.tar.bz2 && -f $base/software/micromamba.tar.bz2 ]]; then
    software=$base/software
fi
envdir=${IMP_ENV:-/work/sph-huangj/.conda/envs/ygb-impute}
manifest=$here/2.software.url
lock_id=""
if [[ -s $manifest ]]; then
    lock_id=$(sha256sum "$manifest" | cut -d' ' -f1)
fi
mkdir -p "$(dirname "$envdir")"
exec 9>"$envdir.install.lock"
flock 9
if [[ -z $lock_id ]]; then
    # Existing HPC installations can be checked without the original download manifest.
    if [[ ! -x $envdir/bin/python ]]; then
        echo "No existing imputation environment at $envdir. Restore $manifest and the original offline packages for a fresh base installation." >&2
        exit 1
    fi
    printf 'Checking existing imputation environment %s\n' "$envdir"
elif [[ ! -s $envdir/.ygb-lock || $(<"$envdir/.ygb-lock") != "$lock_id" || ! -x $envdir/bin/python ]]; then
    software=$(cd -- "$software" && pwd -P)
    export MAMBA_ROOT_PREFIX="$software/mamba-cache"
    mkdir -p "$MAMBA_ROOT_PREFIX" "$software/bootstrap"
    explicit=$(mktemp "$software/bootstrap/explicit.XXXXXX")
    trap 'rm -f -- "$explicit"' EXIT
    echo '@EXPLICIT' > "$explicit"
    while read -r rel digest; do
        file="$software/$rel"
        # Some transfers flatten pkgs/linux-64 and pkgs/noarch into pkgs/.
        if [[ ! -f $file && $rel == pkgs/* && -f $software/pkgs/${rel##*/} ]]; then
            file="$software/pkgs/${rel##*/}"
            [[ ! -e $file.aria2 ]] || { echo "Incomplete software download: $file" >&2; exit 1; }
            alias_path="$software/bootstrap/$rel"
            mkdir -p "$(dirname -- "$alias_path")"
            ln -sfn -- "$file" "$alias_path"
            file=$alias_path
        fi
        [[ -s $file && ! -e $file.aria2 ]] || { echo "Incomplete software download: $file" >&2; exit 1; }
        printf '%s  %s\n' "$digest" "$file" | sha256sum --check --quiet
        if [[ $rel == pkgs/* ]]; then printf 'file://%s#%s\n' "$file" "$digest" >>"$explicit"; fi
    done < <(awk '/^  out=software\// {path=substr($0,length("  out=software/")+1)}
        /^  checksum=sha-256=/ && path!="" {print path,substr($0,length("  checksum=sha-256=")+1); path=""}' "$manifest")
    tar -xjf "$software/micromamba.tar.bz2" -C "$software/bootstrap" bin/micromamba
    action=create; [[ ! -d $envdir/conda-meta ]] || action=install
    "$software/bootstrap/bin/micromamba" "$action" -y --no-rc --offline -p "$envdir" -f "$explicit"
fi
export PATH="$envdir/bin:$PATH"
if [[ $mode == run ]]; then command -v impute5 >/dev/null || { echo "Missing impute5 in PATH" >&2; exit 1; }; fi
for cmd in plink2 bcftools samtools liftOver; do [[ -x "$envdir/bin/$cmd" ]] || { echo "Missing $cmd in $envdir" >&2; exit 1; }; done
"$envdir/bin/python" -c 'import pysam'
if [[ -n $lock_id ]]; then printf '%s\n' "$lock_id" >"$envdir/.ygb-lock"; fi
plink2 --version

if [[ $mode == env ]]; then
    echo "Environment ready: $envdir"
    exit 0
fi
for input in "$IMP_FASTA37" "$IMP_FASTA38" "$IMP_FASTA37.fai" "$IMP_FASTA38.fai" \
             "$IMP_CHAIN_DIR"/{hg19ToHg38,hs1ToHg38}.over.chain.gz; do
    [[ -s $input && ! -e $input.aria2 ]] || { echo "Missing or incomplete: $input" >&2; exit 1; }
done
for fasta in "$IMP_FASTA37" "$IMP_FASTA38"; do
    case $fasta in *.gz|*.bgz|*.bgzf) [[ -s $fasta.gzi ]] || { echo "Missing $fasta.gzi" >&2; exit 1; } ;; esac
done
echo "Environment and references ready. See ./impute.sh -h for panel preparation and resource settings."
