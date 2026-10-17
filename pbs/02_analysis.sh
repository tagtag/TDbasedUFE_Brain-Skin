#!/bin/bash
#PBS -N bskin_analysis
#PBS -j oe
#PBS -o pbs/02_analysis.log
# Resources come from pbs/site.conf via pbs/submit_compute.sh -- do not put
# -l or -q here, or they will override it.

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env
command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

## The product tensor: Tables 1, 2, 3, 5 and every gene list.
## Steps 03 and 04 cache each run under results/cache/, so if this job
## is killed by walltime, resubmitting it continues from where it
## stopped rather than starting over.
for s in R/02_prepare.R R/03_product_tensor.R R/05_overlap.R R/06_direction.R; do
  echo "===== $s ====="
  Rscript "$s" || { echo "FAILED: $s"; exit 1; }
done
