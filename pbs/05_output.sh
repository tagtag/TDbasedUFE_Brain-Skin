#!/bin/bash
#PBS -N bskin_output
#PBS -j oe
#PBS -o pbs/05_output.log

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env
command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

## Tables, figures, Supplementary Data 1, and the verification.
## 10_verify.R exits non-zero if any published number is not
## reproduced, so a non-zero Exit_status here is the signal to look.
for s in R/08_tables.R R/09_figures.R R/09b_sigma_figure.R R/10_verify.R; do
  echo "===== $s ====="
  Rscript "$s" || { echo "FAILED: $s"; exit 1; }
done
echo "ALL STEPS COMPLETE"
