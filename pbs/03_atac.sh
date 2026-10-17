#!/bin/bash
#PBS -N bskin_atac
#PBS -j oe
#PBS -o pbs/03_atac.log

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env
command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

## Kept apart from 02 because this is the memory peak: the GENCODE pass
## and the foverlaps against the peak matrix. If it dies without an R
## error, raise SELECT_ATAC in site.conf and resubmit -- the completed
## runs are cached.
echo "===== R/04_atac.R ====="
Rscript R/04_atac.R || { echo "FAILED"; exit 1; }
