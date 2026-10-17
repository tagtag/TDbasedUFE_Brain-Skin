## =====================================================================
##  10_verify.R -- does this pipeline reproduce the published numbers?
##
##  Every value printed in the paper is listed in
##  inst/expected_values.csv. This script recomputes each one from the
##  files the pipeline wrote and compares. It prints one line per
##  check and stops with a non-zero status if any check fails.
##
##  Run it before trusting anything else in this repository.
## =====================================================================

source("R/00_setup.R")

## A non-zero tol on a COUNT is BH-boundary sensitivity, not slack: sigma
## shifts by parts per million between platforms, and genes whose BH q lies
## within about 1e-5 of 0.01 cross the threshold with it. See R/00_setup.R.
EXP <- read.csv("inst/expected_values.csv", stringsAsFactors = FALSE)
got <- list()

rd <- function(f) if (file.exists(file.path(RES, f)))
  read.csv(file.path(RES, f), stringsAsFactors = FALSE) else NULL

GC  <- rd("gene_counts.csv")
TAB <- rd("table1_table2.csv")
CR  <- rd("table2_replication.csv")
PW  <- rd("table3_overlap_pairs.csv")
T4  <- rd("table4_atac.csv")
DIR <- rd("table5_direction.csv")
WID <- rd("enr_wide.csv")
CLS <- rd("enr_dir_class.csv")

if (!is.null(GC)) {
  got$n_common_genes_raw <- GC$n_common_genes_raw
  got$n_genes            <- GC$n_genes
}

if (!is.null(TAB)) for (i in seq_len(nrow(TAB))) {
  k <- paste(TAB$cohort[i], TAB$tp[i], sep = "_")
  got[[paste0(k, "_l1")]] <- TAB$l[i]
  got[[paste0(k, "_n")]]  <- TAB$n[i]
  got[[paste0(k, "_C")]]  <- TAB$C[i]
}

f <- file.path(RES, "genes", "CRS3_core_allTP.txt")
if (file.exists(f)) got$core_allTP <- length(readLines(f))

if (!is.null(PW)) for (i in seq_len(nrow(PW)))
  got[[paste0("overlap_", PW$a[i], "_", PW$b[i])]] <- PW$common[i]

if (!is.null(CR)) for (i in seq_len(nrow(CR))) {
  got[[paste0("repl_", CR$tp[i], "_common")]] <- CR$common[i]
  got[[paste0("repl_", CR$tp[i], "_ratio")]]  <- CR$ratio[i]
}

if (!is.null(DIR)) for (i in seq_len(nrow(DIR)))
  got[[paste0("dir_", DIR$tp[i], "_same")]] <- DIR$same[i]

if (!is.null(CLS)) {
  tb <- table(CLS$cls)
  for (k in c("SAME_only", "OPPO_only", "BOTH"))
    got[[paste0("cls_", k)]] <- if (k %in% names(tb)) as.integer(tb[[k]]) else 0L
}

if (!is.null(WID)) got$enr_sig_all_six <- sum(WID$n_sig == 6)

if (!is.null(T4)) {
  gb <- T4[T4$mode == "genebody"  & T4$phase == "inphase", ]
  pr <- T4[T4$mode == "promoter"  & T4$phase == "inphase", ]
  if (nrow(gb)) {
    got$atac_genebody_ngenes   <- gb$G[1]
    got$atac_genebody_0min_n   <- gb$n[gb$tp == "0min"]
    got$atac_genebody_45min_n  <- gb$n[gb$tp == "45min"]
  }
  if (nrow(pr)) {
    got$atac_promoter_ngenes   <- pr$G[1]
    got$atac_promoter_0min_n   <- pr$n[pr$tp == "0min"]
    got$atac_promoter_45min_n  <- pr$n[pr$tp == "45min"]
  }
}

## ---------------------------------------------------------------------
pad <- max(nchar(EXP$key))
nok <- nmiss <- nbad <- 0L
say("%-*s %12s %12s", pad, "check", "expected", "got")
for (i in seq_len(nrow(EXP))) {
  k <- EXP$key[i]; e <- EXP$value[i]; tol <- EXP$tol[i]
  if (is.null(got[[k]]) || !length(got[[k]]) || is.na(got[[k]])) {
    say("%-*s %12s %12s  NOT COMPUTED", pad, k, format(e), "-")
    nmiss <- nmiss + 1L; next
  }
  g  <- as.numeric(got[[k]])
  ok <- abs(g - e) <= tol + 1e-12
  say("%-*s %12s %12s  %s", pad, k, format(e), format(round(g, 4)),
      if (ok) "ok" else "*** MISMATCH ***")
  if (ok) nok <- nok + 1L else nbad <- nbad + 1L
}

say("")
say("%d ok, %d mismatched, %d not computed", nok, nbad, nmiss)
if (nbad > 0) {
  say("")
  say("The pipeline does not reproduce the published numbers.")
  say("Do not publish this code until every check passes.")
  quit(status = 1)
}
if (nmiss > 0)
  say("Some checks could not run -- the scripts that produce them have not been run yet.")
if (nbad == 0 && nmiss == 0)
  say("All checks pass: this pipeline reproduces the paper.")
