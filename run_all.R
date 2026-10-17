## =====================================================================
##  run_all.R -- the whole analysis, in order
##
##  On a cluster do NOT run this as one job. The steps need different
##  things, and on most systems a compute node has no outbound network:
##
##    network, no CPU   : 01_download.R, 07_enrichment.R
##    CPU, no network   : 02 03 04 05 06
##    neither           : 08 09 09b 10
##
##  See pbs/ for job scripts, and the README for the order. This file
##  is for a workstation, or for a queue whose nodes can reach the
##  internet.
##
##  Steps 03 and 04 cache each run under results/cache/, so a job cut
##  short by walltime resumes where it stopped. 07 keeps every Enrichr
##  response on disk and never asks twice.
## =====================================================================

STEPS <- c(
  "R/01_download.R",       # network
  "R/02_prepare.R",
  "R/03_product_tensor.R", # Tables 1, 2; the gene lists
  "R/04_atac.R",           # Table 4
  "R/05_overlap.R",        # Table 3
  "R/06_direction.R",      # Table 5
  "R/07_enrichment.R",     # network
  "R/08_tables.R",
  "R/09_figures.R",
  "R/09b_sigma_figure.R",
  "R/10_verify.R")

t0 <- Sys.time()
for (s in STEPS) {
  cat("\n", strrep("=", 70), "\n", s, "\n", strrep("=", 70), "\n", sep = "")
  st <- Sys.time()
  source(s, echo = FALSE)
  cat(sprintf("\n[%s done in %.1f min]\n", s,
              as.numeric(difftime(Sys.time(), st, units = "mins"))))
}
cat(sprintf("\ntotal %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
