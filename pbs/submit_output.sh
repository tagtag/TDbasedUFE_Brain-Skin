#!/bin/bash
# =====================================================================
#  submit_output.sh -- the last compute job: tables, figures, checks
#
#      bash pbs/submit_output.sh
#
#  Needs 03_atac to have finished and pbs/04_enrichr.sh to have run.
# =====================================================================
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf

q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

for f in results/table4_atac.csv results/enr_long.csv; do
  [ -f "$f" ] || { echo "missing $f -- 03_atac or 04_enrichr has not finished." >&2; exit 1; }
done

J=$(qsub $(q) -l "$SELECT_OUTPUT" -l "walltime=$WALL_OUTPUT" pbs/05_output.sh)
echo "05_output    $J"

cat <<MSG

watch:    qstat -u "$USER"
logs:     tail -f pbs/05_output.log
on exit:  qstat -xf $J | grep -E 'resources_used|Exit_status'

The last step is R/10_verify.R. A zero Exit_status and the line
"All checks pass" mean the pipeline reproduced the paper.
MSG
