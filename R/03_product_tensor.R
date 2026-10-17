## =====================================================================
##  03_product_tensor.R -- the main analysis
##
##  One function covers all twelve runs: cohort CRS3 (10 days) or CRS4
##  (20 days), six sampling times each, with the option of forcing the
##  gene component rather than taking max |G|.
##
##  Produces Tables 1 and 2, and every gene list the paper reports.
## =====================================================================

source("R/00_setup.R")

map <- read.csv(file.path(DATA, "brain_sample_map.csv"), stringsAsFactors = FALSE)
B   <- read_brain()
X   <- read_skin()

## ---------------------------------------------------------------------
run_tp <- function(cohort, TP, drop_sex = TRUE, RK = GRANK, force_l = NA,
                   verbose = TRUE) {
  if (verbose) say("=== %s  %s  rank %s%s ===", cohort, TP, RK,
                   if (!is.na(force_l)) sprintf("  forced l=%d", force_l) else "")

  ctl <- map$column[map$cohort == cohort & map$hist == "Handling" & map$tp == "0min"]
  trt <- map$column[map$cohort == cohort & map$hist == HIST[[cohort]] & map$tp == TP]
  stopifnot(length(ctl) > 0, length(trt) > 0)

  sx <- call_sex(B, c(ctl, trt))
  pr <- pair_by_sex(ctl, trt, sx, verbose)
  ctl <- pr$ctl; trt <- pr$trt; NR <- length(ctl)
  stopifnot(NR > 0, all(sx[ctl] == sx[trt]))
  if (verbose) say("replicates used: %d", NR)

  g <- intersect(rownames(B), rownames(X))
  if (drop_sex) g <- setdiff(g, intersect(c(YGEN, "Xist"), g))
  G <- length(g)
  if (verbose) say("common genes: %d", G)

  Lb <- lognorm(B[g, c(ctl, trt)])
  Ls <- lognorm(X[g, ])
  Xb <- array(0, c(G, 2, NR)); Xb[, 1, ] <- Lb[, ctl]; Xb[, 2, ] <- Lb[, trt]
  Ys <- array(0, c(G, 2, 3));  Ys[, 1, ] <- Ls[, SKIN_CTL]; Ys[, 2, ] <- Ls[, SKIN_TRT]
  Z  <- array(0, c(G, 2, NR, 2, 3))
  for (si in 1:2) for (di in 1:3) Z[, , , si, di] <- Xb * Ys[, si, di]

  RKmax <- 2 * NR * 2 * 3
  RKu   <- if (identical(RK, "full")) RKmax else min(as.integer(RK), RKmax)
  H <- hosvd(as.tensor(Z), ranks = c(RKu, 2, NR, 2, 3))
  U <- H$U; Cr <- H$Z@data

  j2 <- opp(U[[2]]); j4 <- opp(U[[4]])
  j3 <- same(U[[3]])[1]; j5 <- same(U[[5]])[1]
  stopifnot(length(j2) > 0, length(j4) > 0, !is.na(j3), !is.na(j5))

  Gl <- Cr[, j2, j3, j4, j5]
  L  <- if (is.na(force_l)) which.max(abs(Gl)) else force_l
  at_boundary <- is.na(force_l) && L == length(Gl)
  if (verbose && at_boundary) say("*** at the truncation boundary ***")

  sel <- select_genes(U[[1]][, L], g)
  if (verbose)
    say("l = %d  G = %.4g  sigma = %.6g  sigma*sqrtG = %.4f  C = %.1f%%  n = %d",
        L, Gl[L], sel$sigma, sel$sigma * sqrt(G),
        100 * concentration(sel$sigma, G), length(sel$selected))

  list(cohort = cohort, tp = TP, NR = NR, G = G, RK = RKu, l = L,
       Gval = Gl[L], g_profile = Gl, at_boundary = at_boundary,
       sigma = sel$sigma, C = concentration(sel$sigma, G),
       n = length(sel$selected), genes = sel$selected,
       table = sel$table, fit = sel$fit)
}

## ---------------------------------------------------------------------
##  The 5h30min boundary
##
##  At rank 20 the maximum of |G| sits at l = 20, the truncation
##  boundary. A full-rank decomposition shows the true maxima above it,
##  so that value is an artefact of where the gene mode was cut. The
##  policy is to keep rank 20 (lower components are hard to tell from
##  noise) and to use the largest component below the boundary.
## ---------------------------------------------------------------------
resolve_boundary <- function(r) {
  if (!r$at_boundary) return(r)
  say("  boundary hit; re-running on the largest interior component")
  interior <- seq_len(length(r$g_profile) - 1)
  l <- interior[which.max(abs(r$g_profile[interior]))]
  run_tp(r$cohort, r$tp, force_l = l, verbose = TRUE)
}

## ---------------------------------------------------------------------
## Each run is cached, so a job cut short by walltime resumes where it
## stopped. Delete results/cache/ to force a full recomputation.
CACHE <- file.path(RES, "cache"); dir.create(CACHE, showWarnings = FALSE)

R <- list(); rows <- list()
for (co in c("CRS3", "CRS4")) for (tp in TPS) {
  key <- paste(co, tp, sep = "_")
  cf  <- file.path(CACHE, paste0(key, ".rds"))
  if (file.exists(cf)) {
    r <- readRDS(cf); say("=== %s  %s  (cached)  l = %d  n = %d ===",
                          co, tp, r$l, r$n)
  } else {
    r <- resolve_boundary(run_tp(co, tp))
    saveRDS(r, cf)
  }
  R[[key]] <- r
  write_genes(r$genes, file.path(GEN, paste0(key, "_selected.txt")))
  write.csv(r$table, file.path(GEN, paste0(key, "_genes.csv")), row.names = FALSE)
  rows[[key]] <- data.frame(cohort = co, tp = tp, NR = r$NR, l = r$l,
                            G = r$Gval, sigma = r$sigma, C = r$C, n = r$n)
  cat("\n")
}
TAB <- do.call(rbind, rows); rownames(TAB) <- NULL

g3 <- lapply(TPS, function(tp) R[[paste0("CRS3_", tp)]]$genes); names(g3) <- TPS
TAB$unique <- NA_integer_
for (tp in TPS)
  TAB$unique[TAB$cohort == "CRS3" & TAB$tp == tp] <-
    length(setdiff(g3[[tp]], unlist(g3[setdiff(TPS, tp)])))

core <- Reduce(intersect, g3)
write_genes(core, file.path(GEN, "CRS3_core_allTP.txt"))
say("genes selected at all six CRS3 time points: %d", length(core))

write.csv(TAB, file.path(RES, "table1_table2.csv"), row.names = FALSE)
saveRDS(R, file.path(RES, "runs.rds"))
print(TAB, row.names = FALSE, digits = 4)

## ---------------------------------------------------------------------
##  Controls quoted in the paper
## ---------------------------------------------------------------------

## (1) the 5h30min boundary, recorded rather than hidden
say("\ncontrol: 5h30min with the component forced to the boundary")
rb <- run_tp("CRS3", "5h30min", force_l = GRANK, verbose = FALSE)
say("  l = 20 : n = %d  (truncation artefact; not used)", rb$n)
write_genes(rb$genes, file.path(GEN, "CRS3_5h30min_boundary_l20_selected.txt"))
say("control: 5h30min at full rank")
rf <- run_tp("CRS3", "5h30min", RK = "full", verbose = FALSE)
say("  true maxima at l = %s",
    paste(order(abs(rf$g_profile), decreasing = TRUE)[1:3], collapse = ", "))

## (2) centring destroys non-negativity, so nothing can be selected
say("\ncontrol: the 3h run with the data centred")
ctl <- map$column[map$cohort == "CRS3" & map$hist == "Handling" & map$tp == "0min"]
trt <- map$column[map$cohort == "CRS3" & map$hist == HIST[["CRS3"]] & map$tp == "3h"]
sx  <- call_sex(B, c(ctl, trt)); pr <- pair_by_sex(ctl, trt, sx, FALSE)
g   <- setdiff(intersect(rownames(B), rownames(X)), c(YGEN, "Xist"))
NR  <- length(pr$ctl)
Lb  <- lognorm(B[g, c(pr$ctl, pr$trt)]); Lb <- Lb - rowMeans(Lb)   # the only change
Ls  <- lognorm(X[g, ])
Xb  <- array(0, c(length(g), 2, NR)); Xb[, 1, ] <- Lb[, pr$ctl]; Xb[, 2, ] <- Lb[, pr$trt]
Ys  <- array(0, c(length(g), 2, 3)); Ys[, 1, ] <- Ls[, SKIN_CTL]; Ys[, 2, ] <- Ls[, SKIN_TRT]
Zc  <- array(0, c(length(g), 2, NR, 2, 3))
for (si in 1:2) for (di in 1:3) Zc[, , , si, di] <- Xb * Ys[, si, di]
Hc  <- hosvd(as.tensor(Zc), ranks = c(GRANK, 2, NR, 2, 3))
say("  minimum of the centred tensor: %.3g (non-negative? %s)",
    min(Zc), min(Zc) >= 0)
say("  uniform-sign replicate components: mode 3 %d, mode 5 %d",
    length(same(Hc$U[[3]])), length(same(Hc$U[[5]])))
