#!/bin/bash
# =====================================================================
#  04_enrichr.sh -- the Enrichr queries   [LOGIN NODE]
#
#  Needs the internet AND the gene lists, so it runs after the compute
#  job 02_analysis, not before it. Run it directly, not through qsub.
#
#      nohup bash pbs/04_enrichr.sh > pbs/04_enrichr.log 2>&1 &
#      tail -f pbs/04_enrichr.log
#
#  30-60 minutes: 450 requests at one per second by design. Resumable --
#  a (list, library) pair already on disk is never requested twice, so
#  if the login node kills this, just start it again.
#
#  It can run while 03_atac is still in the queue; the two do not touch
#  each other's output.
# =====================================================================
set -u
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf
setup_env
command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

if [ ! -f results/genes/CRS3_3h_selected.txt ]; then
  echo "no gene lists in results/genes/." >&2
  echo "Run pbs/submit_compute.sh and let 02_analysis finish first." >&2
  exit 1
fi

echo "===== R/07_enrichment.R ====="
Rscript R/07_enrichment.R || { echo "FAILED"; exit 1; }
echo
echo "done. now: bash pbs/submit_output.sh"
