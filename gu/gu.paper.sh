#!/usr/bin/env bash
set -eo pipefail
umask 077
base=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $# == 0 || $1 == help || " $* " == *" -h "* || " $* " == *" --help "* ]]; then
cat <<'HELP'
GU | Cohort reports | GRCh38
  ./gu.paper.sh run                Summarize IBDmix and local trees
  ./gu.paper.sh ibdmix             Read data/gen/COHORT/38/ibdmix/
  ./gu.paper.sh phyml              Read analysis/gu/phyml/38/COHORT/COJO_FILE/

  --target both|1kg|ygb            Cohorts [both]. Each selected result must be complete
  --loci FILE                      Identify the COJO run by filename
  --dir-ibdmix DIR                 Published IBDmix directory for a single cohort
  --dir-phyml DIR                  Tree directory for a single cohort
  --dir-out DIR                    Tables and HTML [analysis/gu/paper/38]
HELP
exit 0
fi
source "$base/f/runtime.env"
exec "$GU_PYTHON" "$base/f/report.py" "$@"
