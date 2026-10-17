#!/bin/bash
# =====================================================================
#  01_download.sh -- fetch the public input files   [LOGIN NODE]
#
#  Run this directly, not through qsub: on most clusters a compute node
#  cannot reach the outside.
#
#      nohup bash pbs/01_download.sh > pbs/01_download.log 2>&1 &
#      tail -f pbs/01_download.log
#
#  A few minutes. Resumable: a file already in data/ is integrity-checked
#  and skipped if sound, re-fetched if damaged.
# =====================================================================
set -u
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf
setup_env
command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

echo "===== R/01_download.R ====="
Rscript R/01_download.R || { echo "FAILED"; exit 1; }
echo
echo "done. now: bash pbs/submit_compute.sh"
