# Sourced by all entry points. No activation, downloads or profile edits.
export DIR_WORK=${DIR_WORK:-/work/sph-huangj}
export DIR_SOFTWARE=${DIR_SOFTWARE:-$DIR_WORK/software}
export DIR_GEN=${DIR_GEN:-$DIR_WORK/data/gen}
export DIR_YGB=${DIR_YGB:-$DIR_WORK/phe/ygb}
export DIR_ANALYSIS=${DIR_ANALYSIS:-$DIR_WORK/analysis}
export PHASE_SOFTWARE=${PHASE_SOFTWARE:-$DIR_SOFTWARE/phase}
export IMP_ENV=${IMP_ENV:-$DIR_WORK/.conda/envs/ygb-impute}
export POE_SOFTWARE=${POE_SOFTWARE:-$DIR_SOFTWARE/poe}
export POE_MAPS=${POE_MAPS:-$PHASE_SOFTWARE/maps}
export POE_PYTHON=${POE_PYTHON:-$PHASE_SOFTWARE/py/bin/python}
export PATH="$POE_SOFTWARE/bin:$DIR_SOFTWARE/bin:$PHASE_SOFTWARE/shapeit/bin:$IMP_ENV/bin:$PATH"
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export THORIN=${THORIN:-$POE_SOFTWARE/bin/thorin}
export SHAPEIT5=${SHAPEIT5:-SHAPEIT5_phase_common}
export PLINK2=${PLINK2:-plink2}
export REGENIE=${REGENIE:-regenie}
export KING=${KING:-king}

poe_execute() {
    [[ -x $POE_PYTHON ]] || { echo "Missing $POE_PYTHON (see gen/install.sh phase)" >&2; exit 2; }
    exec "$POE_PYTHON" -Bu "$here/f/poe.py" "$@"
}
