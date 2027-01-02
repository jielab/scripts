#!/usr/bin/env bash
set -e
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
shared=${FLT_SHARED:-$here/../../0f}
source "$shared/0os.sh"
export FLT_R_LIBRARY="${FLT_R_LIBRARY:-$DIR_SOFTWARE/flt/R-library}"
if [[ $submit == hpc ]]; then
    # Keep the FLT libraries first. The shared R installation also supplies readxl.
    fallback="$DIR_SOFTWARE/diet/R-library"
    if [[ ! -d $FLT_R_LIBRARY/readxl && -d $fallback/readxl && :$WORKFLOW_R_LIBS_USER: != *":$fallback:"* ]]; then
        export WORKFLOW_R_LIBS_USER="$WORKFLOW_R_LIBS_USER:$fallback"
    fi
    exec bash "$WORKFLOW_RSCRIPT" "$@"
fi
launcher=${FLT_RSCRIPT:-Rscript}
if [[ $launcher == *.sh ]]; then exec bash "$launcher" "$@"; fi
if [[ ${launcher##*/} == R ]]; then launcher="${launcher%R}Rscript"; fi
export R_LIBS_USER="$FLT_R_LIBRARY${R_LIBS_USER:+:$R_LIBS_USER}"
exec "$launcher" "$@"
