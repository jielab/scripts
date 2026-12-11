#!/usr/bin/env bash
set -eo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
usage() {
cat <<'HELP'
Usage: ./sweet/flt.sweet.sh check | run | profile | genetics | bounds | help
run: one LSF job on HPC, direct on local hosts. Source participant data stay local.
Optional: SWEET_COHORT (fpq-cross-section.rds), FLT_PROJECT, FLT_YGB,
FLT_MRI_DICTIONARY, FLT_GWAS, FLT_LDSC_REF, FLT_RSCRIPT, FLT_PYTHON,
SWEET_OUT, SWEET_QUEUE, SWEET_CORES (default 4), SWEET_MEMORY_MB (default 64000).
The four standardised genetics input overrides and optional delay-discounting
GWAS are documented in sweet/README.md. Bounds needs Python only.
HELP
}
case ${1:-help} in help|-h|--help) usage;exit;;check|run|bounds|worker|profile|genetics);;*) usage >&2;exit 2;;esac
action=$1
mode=$action
[[ $action != worker ]] || mode=${2:-run}
source "$here/../0f/0os.sh"
root=${FLT_PROJECT:-$ANALYSIS_ROOT/flt}
outroot=${SWEET_OUT:-$root/paper/sweet}
py=${FLT_PYTHON:-$(command -v python3)}
[[ -n ${FLT_PYTHON:-} || ! -x ${SHARED_PYTHON:-/absent} ]] || py=$SHARED_PYTHON
if [[ -z ${FLT_PYTHON:-} && -x ${LE8_PYTHON:-/absent} ]];then py=$LE8_PYTHON;fi
if [[ $action == bounds ]];then
    mkdir -p "$outroot"
    "$py" "$here/sweet/bounds.py" "$here/sweet/data/cog.csv" "$here/sweet/data/noncog.csv" "$outroot/component_bounds.csv"
    exit
fi
cores=${SWEET_CORES:-4}
[[ $cores =~ ^[1-9][0-9]*$ ]] || { echo "Invalid SWEET_CORES" >&2;exit 2; }
if [[ ( $action == run || $action == profile || $action == genetics ) && $submit == hpc && -z ${LSB_JOBID:-} ]]; then
    mkdir -p "$outroot/logs"
    queue=(); [[ -z ${SWEET_QUEUE:-} ]] || queue=(-q "$SWEET_QUEUE")
    exec bsub "${queue[@]}" -n "$cores" -R "span[hosts=1] rusage[mem=${SWEET_MEMORY_MB:-64000}]" -J flt-sweet -oo "$outroot/logs/%J.out" -eo "$outroot/logs/%J.err" "$here/sweet/flt.sweet.sh" worker "$mode"
fi
if [[ $submit == hpc && -z ${FLT_RSCRIPT:-} ]];then os_r_setup; r=$OS_RSCRIPT_HPC; else r=${FLT_RSCRIPT:-Rscript};fi
if [[ -d ${FLT_R_LIBRARY:-$DIR_SOFTWARE/flt/R-library} ]];then export R_LIBS_USER="${FLT_R_LIBRARY:-$DIR_SOFTWARE/flt/R-library}:${R_LIBS_USER:-}";fi
ygb=${FLT_YGB:-$DIR_YGB}; gwas=${FLT_GWAS:-$DIR_GWAS}
dict=${FLT_MRI_DICTIONARY:-$DIR_FILES/diet/MRI_analysis_dictionary.csv}
ld=${FLT_LDSC_REF:-${FLT_LDREF:-$DIR_LD}/ldsc/hm3}
base=${SWEET_COHORT:-}
if [[ -z $base && $mode == genetics ]];then
    base="$root/no-cohort-required/cohort/fpq-cross-section.rds"
elif [[ -z $base ]];then
    base=$("$py" "$here/sweet/resolve.py" "$root")
fi
if [[ $mode != genetics ]];then
for f in "$base" "$dict" "$ygb"/Rdata/{prot.raw,met.raw,img.raw,img.visits}.rds "$ygb/rap/diet.tab.gz";do
    [[ -r $f ]] || { echo "Missing input: $f" >&2; exit 2; }
done
fi
cache=$(dirname "$(dirname "$base")")/ldsc
if [[ $mode != profile ]];then
[[ -r $ld/w_hm3.snplist ]] || { echo "Missing LDSC reference $ld" >&2;exit 2; }
for id in G738 G855 Cog NonCog;do
    key=SWEET_SUMSTATS_${id^^}; group=edu
    if [[ $id == G* ]];then group=flt;fi
    f=${!key:-}
    [[ -n $f ]] || { f="$gwas/$group/common/$id/gwas/$id.gz"; [[ $group != flt || ! -f $cache/flt-$id-ldsc.sumstats.gz ]] || f="$cache/flt-$id-ldsc.sumstats.gz"; }
    [[ -r $f ]] || { echo "Missing $id input: $f (or set $key)" >&2;exit 2; }
done
"$r" -e 'stopifnot(requireNamespace("data.table",quietly=TRUE),requireNamespace("GenomicSEM",quietly=TRUE))'
fi
"$py" -c 'import pandas, scipy, numpy'
if [[ $action == check ]];then echo "Inputs located; cohort: $base";exit;fi
umask 077
mkdir -p "$outroot"
run=$(mktemp -d "$outroot/run-$(date +%Y%m%d-%H%M%S)-XXXX")
echo "Working directory: $run"
staging=$(mktemp -d "${TMPDIR:-$run}/sweet-cache-XXXX")
trap 'rm -rf -- "$staging"' EXIT
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
if [[ $mode != genetics ]];then
"$r" "$here/sweet/export.R" "$base" "$ygb" "$staging" "$dict"
mkdir -p "$run/tables" "$run/genetics"
"$py" "$here/sweet/bounds.py" "$here/sweet/data/cog.csv" "$here/sweet/data/noncog.csv" "$run/tables/component_bounds.csv"
"$py" "$here/sweet/models.py" "$staging" "$run/tables" groups
pids=()
for layer in img prot met webq;do
    "$py" "$here/sweet/models.py" "$staging" "$run/tables" "$layer" >"$run/$layer.log" 2>&1 &
    pids+=("$!")
    if (( ${#pids[@]} >= cores ));then
        failed=0;for pid in "${pids[@]}";do wait "$pid" || failed=1;done
        if (( failed ));then echo "Layer failed: see $run/*.log" >&2;exit 1;fi
        pids=()
    fi
done
failed=0;for pid in "${pids[@]}";do wait "$pid" || failed=1;done
if (( failed ));then echo "Layer failed: see $run/*.log" >&2;exit 1;fi
"$py" "$here/sweet/reform.py" "$staging" "$ygb" "$run/tables"
cp "$staging/R_session.txt" "$run/"
"$py" "$here/sweet/report.py" "$run"
fi
if [[ $mode != profile ]];then
    mkdir -p "$run/genetics"
    "$r" "$here/sweet/joint.R" "$run/genetics" "$gwas" "$ld" "$cache"
fi
printf '%s\n' "$mode" > "$run/COMPLETE"
echo "Completed: $run"
