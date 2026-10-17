## =====================================================================
##  00_setup.R -- paths, constants and the method itself
##
##  The functions here are the ones that produced the published
##  numbers, lifted unchanged from the analysis scripts. Where a choice
##  looks arbitrary it is not: see the comments and the README.
## =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(rTensor)
  library(jsonlite)
})

DATA <- "data"; RES <- "results"; FIG <- file.path(RES, "figures")
GEN  <- file.path(RES, "genes")
for (d in c(DATA, RES, FIG, GEN)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

TPS   <- c("0min", "45min", "1h30min", "3h", "5h30min", "24h")
TPL   <- c("0", "45 min", "1 h 30", "3 h", "5 h 30", "24 h")
TPS4  <- c("0min", "1h30min", "3h", "5h30min")   # direction-split comparison
HIST  <- c(CRS3 = "10daysChronicRestraint", CRS4 = "20daysChronicRestraint")
YGEN  <- c("Ddx3y", "Eif2s3y", "Uty", "Kdm5d")
GRANK <- 20
ALPHA <- 0.05          # Enrichr significance
BHTH  <- 0.01          # gene selection

## The six skin columns. The accession suffixes are part of the names.
SKIN_CTL <- c("Sham_S_A_1_S53", "Sham_S_A_2_S54", "Sham_S_A_3_S55")
SKIN_TRT <- c("Sham_S_A_Stress_1_S56", "Sham_S_A_Stress_2_S57",
              "Sham_S_A_Stress_3_S58")

say <- function(...) cat(sprintf(...), "\n", sep = "")
write_genes <- function(g, path) writeLines(g, path)

## =====================================================================
##  Sign conditions on the sample modes
##
##  A two-level condition mode must reverse sign between its levels; a
##  replicate mode must be of uniform sign. Because the tensor is
##  non-negative the first singular vector of every mode is of uniform
##  sign (Perron-Frobenius), so the second one of a two-level mode
##  necessarily has mixed signs: the conditions are always satisfiable.
## =====================================================================
opp  <- function(M) which(sign(M[1, ]) != sign(M[2, ]))
same <- function(M) which(apply(M, 2, function(v) all(sign(v) == sign(v[1]))))

## =====================================================================
##  The null width sigma
##
##  Under the null a gene's loading is Gaussian of unknown width sigma,
##  so the P-values of the null genes are uniform and their histogram
##  flat. Genes that are not null pile up near P = 0, so flatness is
##  measured only over P > 0.01, which the signal does not reach.
##
##  The objective is multimodal, so the fit is in two stages: scan a
##  logarithmic grid, take the global minimum, walk back to the local
##  maximum on its left, and run optimize() on that bracket. Taking the
##  grid minimum alone gives a slightly different sigma and therefore
##  different gene counts.
##
##  hist(..., breaks = 100) asks R for about 100 equal-width bins; the
##  exact number is chosen by pretty(). This is the call that produced
##  the published numbers and is kept verbatim.
## =====================================================================
sigma_objective <- function(u) function(s) {
  P <- pchisq((u / s)^2, 1, lower.tail = FALSE)
  h <- hist(P[P > 0.01], breaks = 100, plot = FALSE)
  sd(h$counts)
}

##  EVERY CONSTANT BELOW IS PART OF THE SPECIFICATION, not an
##  approximation to be improved. The counts in a histogram are
##  integers, so J is a step function, and on a fine scale it has a
##  great many shallow local minima. The 200-point grid is what
##  smooths them; the coarse default tolerance of optimize() (absolute,
##  about 1.2e-4, which against a sigma of 3e-3 is a 4% bracket) is
##  what keeps the search from falling into one of them. Both were
##  tested:
##
##    200-point grid, default tol   11 of the 12 published runs exact
##    same grid, tol = 1e-12         5 of 12   (Brent converges into
##                                              a micro-minimum)
##    4001-point grid, global min    0 of 12   (the true global minimum
##                                              is not what this asks for)
##
##  So do not "tighten" anything here. What is left is a last-bit
##  sensitivity: a difference in u far below printing precision changes
##  the golden-section path, which moves sigma by a few parts per
##  million, which moves genes whose BH q lies within about 1e-5 of the
##  threshold across it. At 1 h 30 that is two genes out of 1196. The
##  gene counts in inst/expected_values.csv carry a tolerance for this
##  reason, and only for this reason.
fit_sigma <- function(u, n = 200) {
  obj <- sigma_objective(u)
  lo  <- sd(u) * 0.05; hi <- sd(u) * 5
  gr  <- exp(seq(log(lo), log(hi), length.out = n))
  vl  <- vapply(gr, obj, numeric(1))
  im  <- which.min(vl)
  sL  <- gr[seq_len(im)][which.max(vl[seq_len(im)])]
  list(sigma = optimize(obj, interval = c(sL, hi))$minimum,
       grid = gr, J = vl)
}

## Concentration: the fraction of the squared length of the gene-mode
## vector not accounted for by the fitted background. C = 1 - G sigma^2,
## with G the number of genes. C = 0 for an isotropic random unit
## vector. Equivalent to the ratio sigma*sqrt(G) the scripts print:
##   C = 1 - (sigma*sqrt(G))^2
concentration <- function(sigma, G) 1 - G * sigma^2

## =====================================================================
##  Selection, given a gene-mode vector
## =====================================================================
select_genes <- function(u, genes) {
  f  <- fit_sigma(u)
  P  <- pchisq((u / f$sigma)^2, 1, lower.tail = FALSE)
  Q  <- p.adjust(P, "BH")
  sel <- data.frame(gene = genes, u = u, chisq = (u / f$sigma)^2,
                    P = P, Q = Q, stringsAsFactors = FALSE)
  sel <- sel[order(-abs(sel$u)), ]
  list(sigma = f$sigma, fit = f, table = sel,
       selected = sel$gene[sel$Q < BHTH])
}

## Expected overlap of two gene sets if gene identity carried no
## information.
chance_overlap <- function(na, nb, N) na * nb / N

## =====================================================================
##  Readers
## =====================================================================
read_brain <- function() {
  B <- fread(file.path(DATA, "bulkRNA_GeneCounts.csv"), sep = "\t",
             data.table = FALSE)
  names(B)[1] <- "gene"; B <- B[!duplicated(B$gene), ]; rownames(B) <- B$gene
  B
}

read_skin <- function() {
  f  <- file.path(DATA, paste0("GSE270713_Partek_Marcus_SA_RT_WT_vs_ADX_",
                               "Normalization_Normalized_counts.tab.gz"))
  sk <- fread(cmd = paste("zcat", shQuote(f)), header = TRUE, data.table = FALSE)
  names(sk)[1] <- "gene"
  X <- sk[, c(SKIN_CTL, SKIN_TRT), drop = FALSE]
  X[] <- lapply(X, function(v) suppressWarnings(as.numeric(as.character(v))))
  ok <- stats::complete.cases(X); sk <- sk[ok, ]; X <- X[ok, , drop = FALSE]
  du <- duplicated(sk$gene);      sk <- sk[!du, ]; X <- X[!du, , drop = FALSE]
  rownames(X) <- sk$gene
  X
}

## Sex from the Y-linked genes. The sum is bimodal at roughly 10 against
## 2000; anything landing between 50 and 500 means the call is unsafe
## and the run stops.
call_sex <- function(B, cols) {
  yg <- intersect(YGEN, rownames(B))
  ys <- colSums(as.matrix(B[yg, cols, drop = FALSE]))
  if (any(ys > 50 & ys < 500)) { print(round(ys, 1))
    stop("Y-sum not cleanly bimodal") }
  ifelse(ys > 50, "M", "F")
}

## Replicate pairs are formed WITHIN SEX: the replicate mode pairs
## ctl[k] with trt[k], and a pair straddling the sexes breaks the
## uniform-sign condition on that mode.
pair_by_sex <- function(ctl, trt, sx, verbose = TRUE) {
  pc <- pt <- character(0)
  for (s in c("F", "M")) {
    a <- ctl[sx[ctl] == s]; b <- trt[sx[trt] == s]
    k <- min(length(a), length(b))
    if (verbose) say("  %s : ctl %d  trt %d  -> paired %d", s, length(a), length(b), k)
    if (k > 0) { pc <- c(pc, a[seq_len(k)]); pt <- c(pt, b[seq_len(k)]) }
  }
  list(ctl = pc, trt = pt)
}

## log2(x+1) then unit L2 norm per SAMPLE. Genes are never scaled and
## the data are never centred: centring destroys the non-negativity of
## the product tensor and no component then satisfies the sign
## conditions.
lognorm <- function(M) {
  L <- log2(as.matrix(M) + 1)
  sweep(L, 2, sqrt(colSums(L^2)), "/")
}
