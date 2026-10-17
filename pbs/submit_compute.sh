#!/bin/bash
# =====================================================================
#  submit_compute.sh -- queue the two compute jobs
#
#      bash pbs/01_download.sh      (login node, first)
#      bash pbs/submit_compute.sh
#
#  02_analysis produces the gene lists; 03_atac is the memory peak and
#  is kept separate. They are chained with -W depend=afterok, so a
#  failure stops the second rather than running it on missing input.
#
#  When 02_analysis has finished, run pbs/04_enrichr.sh on the login
#  node -- it does not wait for 03_atac and the two can overlap.
# =====================================================================
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf

q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

if [ ! -f data/bulkRNA_GeneCounts.csv ]; then
  echo "data/ is not ready: run pbs/01_download.sh on a login node first." >&2
  exit 1
fi

J1=$(qsub $(q) -l "$SELECT_ANALYSIS" -l "walltime=$WALL_ANALYSIS" pbs/02_analysis.sh)
echo "02_analysis  $J1"
J2=$(qsub $(q) -l "$SELECT_ATAC"     -l "walltime=$WALL_ATAC" \
         -W depend=afterok:"$J1" pbs/03_atac.sh)
echo "03_atac      $J2"

cat <<MSG

watch:    qstat -u "$USER"
logs:     tail -f pbs/02_analysis.log

when 02_analysis is done (results/genes/ is filled):
          nohup bash pbs/04_enrichr.sh > pbs/04_enrichr.log 2>&1 &
then:     bash pbs/submit_output.sh

If a job is killed by walltime, resubmit that one job: the finished
runs are cached under results/cache/ and are not recomputed.
MSG
