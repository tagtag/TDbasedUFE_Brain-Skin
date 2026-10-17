## =====================================================================
##  05_overlap.R -- how much the gene sets share
##
##  (a) between the six CRS3 time points          -> Table 3
##  (b) between CRS3 and CRS4 at the same time    -> Table 2, right half
##
##  The baseline throughout is n_a * n_b / N, the expected overlap if
##  gene identity carried no information. Exceeding it says that the
##  same genes are consistently high across samples -- the property
##  that makes cell types identifiable from their highly expressed
##  genes -- and nothing more than that.
## =====================================================================

source("R/00_setup.R")
R <- readRDS(file.path(RES, "runs.rds"))
N <- read.csv(file.path(RES, "gene_counts.csv"))$n_genes

gset <- function(co, tp) R[[paste(co, tp, sep = "_")]]$genes

## ---------------------------------------------------------------------
##  (a) within CRS3
## ---------------------------------------------------------------------
G3 <- lapply(TPS, function(tp) gset("CRS3", tp)); names(G3) <- TPS
n3 <- vapply(G3, length, integer(1))

COM <- RAT <- JAC <- matrix(NA_real_, 6, 6, dimnames = list(TPS, TPS))
pairs <- list()
for (i in 1:6) for (j in 1:6) {
  if (i == j) { COM[i, j] <- n3[i]; next }
  c_ij <- length(intersect(G3[[i]], G3[[j]]))
  COM[i, j] <- c_ij
  RAT[i, j] <- c_ij / chance_overlap(n3[i], n3[j], N)
  JAC[i, j] <- c_ij / length(union(G3[[i]], G3[[j]]))
  if (i < j) pairs[[length(pairs) + 1]] <- data.frame(
    a = TPS[i], b = TPS[j], n_a = n3[i], n_b = n3[j],
    common = c_ij, ratio = RAT[i, j], jaccard = JAC[i, j])
}
PW <- do.call(rbind, pairs)
PW <- PW[order(PW$ratio), ]
say("CRS3 time-point pairs, by ratio to chance:")
print(PW, row.names = FALSE, digits = 3)

## The 45min / 24h pair is not an independent observation: those two
## time points select the same gene component.
l1 <- vapply(TPS, function(tp) R[[paste0("CRS3_", tp)]]$l, numeric(1))
say("\nselected component per time point: %s",
    paste(sprintf("%s=%d", TPS, l1), collapse = "  "))
dup <- PW[l1[PW$a] == l1[PW$b], ]
if (nrow(dup)) say("pairs sharing a component: %s",
                   paste(dup$a, dup$b, sep = "/", collapse = " "))

core <- Reduce(intersect, G3)
say("common to all six: %d genes", length(core))

write.csv(PW, file.path(RES, "table3_overlap_pairs.csv"), row.names = FALSE)
write.csv(COM, file.path(RES, "table3_overlap_counts.csv"))
write.csv(round(RAT, 2), file.path(RES, "table3_overlap_ratio.csv"))

## ---------------------------------------------------------------------
##  (b) CRS3 against CRS4 at the same time point
## ---------------------------------------------------------------------
rows <- list()
for (tp in TPS) {
  a <- gset("CRS3", tp); b <- gset("CRS4", tp)
  cm <- length(intersect(a, b))
  sm <- min(length(a), length(b)); lg <- max(length(a), length(b))
  rows[[tp]] <- data.frame(
    tp = tp, n_CRS3 = length(a), n_CRS4 = length(b), common = cm,
    frac_of_smaller = cm / sm, chance = lg / N,
    ratio = (cm / sm) / (lg / N))
}
CR <- do.call(rbind, rows); rownames(CR) <- NULL
say("\nCRS3 against CRS4:")
print(CR, row.names = FALSE, digits = 3)

write.csv(CR, file.path(RES, "table2_replication.csv"), row.names = FALSE)

## The reading that matters: the band of (b) against the band of (a).
acute <- CR[CR$tp != "0min", ]
say("\nacute five, CRS3 vs CRS4 : %.2f -- %.2f x chance",
    min(acute$ratio), max(acute$ratio))
say("within CRS3, time point pairs: %.2f -- %.2f x chance (dropping the shared-component pair)",
    min(PW$ratio), max(PW$ratio[PW$ratio < 7]))
say("0min: %d genes, %.2f x chance", CR$common[CR$tp == "0min"],
    CR$ratio[CR$tp == "0min"])
