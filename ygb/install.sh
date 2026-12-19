#!/usr/bin/env bash
set -euo pipefail
case ${1:-} in
    env|run) mode=$1 ;;
    ""|-h|--help|help)
        echo 'Usage: ./install.sh env|run'
        echo '  env   Check or install the imputation tools and concordance dependencies.'
        echo '  run   Also check IMPUTE5 and the reference files.'
        echo '  Existing Python environments are tried first, then local concordance wheels, then pip.'
        echo '  Set IMP_CONC_OFFLINE=1 to forbid package downloads, or IMP_CONC_PACKAGES to the bundle directory.'
        exit 0 ;;
    *) echo 'Usage: ./install.sh env|run' >&2; exit 2 ;;
esac
[[ $# == 1 ]] || { echo 'Usage: ./install.sh env|run' >&2; exit 2; }
caller_python=$(command -v python3 || true)
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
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

# The read-only comparison uses an independent interpreter when the existing
# imputation environment lacks a dependency. Do not upgrade its NumPy or pysam.
install_concordance() (
    set -euo pipefail
    local parent dest packages verify py x fallback digest
    parent=$(dirname -- "$envdir")
    dest=${IMP_CONC_ENV:-$parent/ygb-conc}
    packages=""
    verify='import sys,numpy,pgenlib,cyvcf2,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot; sys.exit(sys.version_info < (3,10) or not hasattr(pgenlib.PgenReader,"read_dosages_list"))'
    if [[ -n ${IMP_CONC_PYTHON:-} ]]; then
        "$IMP_CONC_PYTHON" -B -c "$verify"
        printf 'Concordance Python ready: %s\n' "$IMP_CONC_PYTHON"
        exit 0
    fi
    for x in "$envdir/bin/python" "$dest/bin/python" "$caller_python" \
             "$parent/brics/bin/python" "$parent/allele3-evolution/bin/python"; do
        if [[ -x $x ]] && "$x" -B -c "$verify" 2>/dev/null; then
            if [[ $x == "$dest/bin/python" && -f $dest/.ygb-conc-incomplete ]]; then
                rm -f -- "$dest/.ygb-conc-incomplete"
            fi
            printf 'Concordance Python ready: %s\n' "$x"
            exit 0
        fi
    done
    if [[ -e $dest && ! -f $dest/.ygb-conc-incomplete ]]; then
        printf 'Preserving existing environment %s. Set IMP_CONC_ENV to a new path or IMP_CONC_PYTHON to a working interpreter.\n' "$dest" >&2
        exit 1
    fi
    # Git checkouts may contain the manifest alone or no conc_packages at all.
    # Hash the sorted manifest of the actual wheels, even if SHA256SUMS was omitted.
    local -a dirs=("$here/conc_packages" "$software/conc_packages")
    if [[ -n ${IMP_CONC_PACKAGES:-} ]]; then dirs=("$IMP_CONC_PACKAGES"); fi
    for x in "${dirs[@]}"; do
        if compgen -G "$x/wheels/*.whl" >/dev/null; then
            packages=$(cd -- "$x" && pwd -P)
            break
        fi
    done
    if [[ -n $packages ]]; then
        digest=$(cd -- "$packages" && export LC_ALL=C && sha256sum wheels/*.whl | sha256sum)
        if [[ ${digest%% *} != 7d9e10f73eec5c0aef86125a27463d79b6c8ecffcc84f83e7ab99f4436f0ef4c ]]; then
            echo "Incomplete or changed wheel bundle at $packages. Restore the complete conc_packages directory." >&2
            exit 1
        fi
        printf 'Verified offline concordance wheels in %s\n' "$packages"
    elif [[ ${IMP_CONC_OFFLINE:-0} == 1 || -n ${IMP_CONC_PACKAGES:-} ]]; then
        echo "No offline wheels found. Extract ygb_install_offline.zip in $here or set IMP_CONC_PACKAGES to the directory containing wheels/." >&2
        exit 1
    fi
    py=""
    fallback=""
    for x in "${PYTHON312:-}" "$envdir/bin/python" "$(command -v python3.12 || true)" \
             "$caller_python" "$parent/allele3-evolution/bin/python" "$parent/brics/bin/python"; do
        [[ -x $x ]] || continue
        if "$x" -I -c 'import sys,platform,venv; sys.exit(not (sys.version_info[:2] == (3,12) and sys.implementation.name=="cpython" and sys.platform=="linux" and platform.machine()=="x86_64"))' 2>/dev/null; then
            py=$x
            break
        fi
        if [[ -z $packages && -z $fallback ]] && "$x" -I -c 'import sys,venv; sys.exit(sys.version_info < (3,10))' 2>/dev/null; then
            fallback=$x
        fi
    done
    local -a deps=(numpy==1.26.4 pgenlib==0.95.2 cyvcf2==0.31.1 matplotlib==3.9.4)
    if [[ -z $py ]]; then
        # For other Python versions let pip choose compatible binary releases.
        py=$fallback
        deps=(numpy pgenlib cyvcf2 matplotlib)
    fi
    if [[ -z $py ]]; then
        echo 'Set PYTHON312 to a Python with venv (offline wheels require Linux x86-64 CPython 3.12), or point IMP_CONC_PYTHON at a working concordance environment.' >&2
        exit 1
    fi
    unset PYTHONPATH PYTHONHOME PIP_TARGET PIP_PREFIX PIP_USER PIP_ROOT PIP_PYTHON
    export PYTHONNOUSERSITE=1
    mkdir -p "$dest"
    touch "$dest/.ygb-conc-incomplete"
    "$py" -m venv --without-pip "$dest"
    "$dest/bin/python" -I -c 'import os,sys; sys.exit(sys.prefix == sys.base_prefix or not os.path.samefile(sys.prefix, sys.argv[1]))' "$dest" || {
        echo "Expected an isolated Python environment at $dest. Stopping before pip install." >&2
        exit 1
    }
    if [[ -n $packages ]]; then
        local pip_wheel=("$packages"/wheels/pip-*.whl)
        PIP_CONFIG_FILE=/dev/null PYTHONPATH="${pip_wheel[0]}" "$dest/bin/python" -m pip --isolated install \
            --disable-pip-version-check --no-index --no-cache-dir --only-binary=:all: \
            --find-links="$packages/wheels" "${deps[@]}"
    else
        printf 'No bundled wheels. Using the configured pip source for %s only.\n' "$dest"
        local -a pip_cmd=("$dest/bin/python" -m pip)
        if ! "$dest/bin/python" -m pip --version >/dev/null 2>&1 && \
           ! "$dest/bin/python" -m ensurepip --upgrade >/dev/null 2>&1; then
            # Some Conda interpreters ship pip without ensurepip.
            pip_cmd=()
            for x in "$py" "$envdir/bin/python" "$caller_python"; do
                if [[ -x $x ]] && "$x" -m pip --python "$dest/bin/python" --version >/dev/null 2>&1; then
                    pip_cmd=("$x" -m pip --python "$dest/bin/python")
                    break
                fi
            done
            if (( ! ${#pip_cmd[@]} )); then
                echo "No usable pip or ensurepip. Extract ygb_install_offline.zip in $here and retry ./install.sh env." >&2
                exit 1
            fi
        fi
        if ! "${pip_cmd[@]}" install --disable-pip-version-check --no-user --only-binary=:all: \
            --retries 1 --timeout 15 "${deps[@]}"; then
            echo "Could not install concordance packages. For an offline host, extract ygb_install_offline.zip in $here and retry ./install.sh env." >&2
            exit 1
        fi
    fi
    "$dest/bin/python" -B -c "$verify"
    rm -f -- "$dest/.ygb-conc-incomplete"
    printf 'Concordance Python installed: %s/bin/python\n' "$dest"
)
install_concordance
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
echo "Environment and references ready. For an existing split panel, use ./impute.sh run --chr 2."
