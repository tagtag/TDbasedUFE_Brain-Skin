## =====================================================================
##  08_tables.R -- LaTeX tables and Supplementary Data 1
##
##  Everything here is derived from results/; nothing is typed in.
## =====================================================================

source("R/00_setup.R")

TEX <- file.path(RES, "tex"); dir.create(TEX, showWarnings = FALSE)
rd  <- function(f) read.csv(file.path(RES, f), stringsAsFactors = FALSE)

TAB <- rd("table1_table2.csv")
CR  <- rd("table2_replication.csv")
RAT <- as.matrix(read.csv(file.path(RES, "table3_overlap_ratio.csv"), row.names = 1))
CNT <- as.matrix(read.csv(file.path(RES, "table3_overlap_counts.csv"), row.names = 1))
DIR <- rd("table5_direction.csv")
T4  <- rd("table4_atac.csv")

esc <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  gsub("~", "\\\\textasciitilde{}", x)
}
fmtp <- function(p) {
  ifelse(!is.finite(p) | p >= 1, "$\\ge 1$",
  ifelse(p == 0, "$<10^{-300}$", {
    e <- floor(log10(pmax(p, 1e-300))); m <- p / 10^e
    adj <- m >= 9.95; m[adj] <- m[adj] / 10; e[adj] <- e[adj] + 1
    sprintf("$%.1f\\times10^{%d}$", m, e) }))
}
TPL <- c("$0$~min", "$45$~min", "$1$~h~30", "$3$~h", "$5$~h~30", "$24$~h")
names(TPL) <- TPS

## ---- Table 1 --------------------------------------------------------
t1 <- TAB[TAB$cohort == "CRS3", ]; t1 <- t1[match(TPS, t1$tp), ]
writeLines(c(
  sprintf("%s & %d & %d & $%+.3f\\times10^{-6}$ & $%.6f$ & $%.1f\\%%$ & $%d$ & $%d$ \\\\",
          TPL[t1$tp], t1$NR, t1$l, t1$G * 1e6, t1$sigma, 100 * t1$C, t1$n, t1$unique)),
  file.path(TEX, "table1_rows.tex"))

## ---- Table 2 --------------------------------------------------------
t3 <- TAB[TAB$cohort == "CRS3", ]; t3 <- t3[match(TPS, t3$tp), ]
t4 <- TAB[TAB$cohort == "CRS4", ]; t4 <- t4[match(TPS, t4$tp), ]
cr <- CR[match(TPS, CR$tp), ]
writeLines(sprintf("%s & $%.1f\\%%$ & $%d$ & $%.1f\\%%$ & $%d$ & $%d$ & $%.1f\\%%$ & $%.2f\\times$ \\\\",
          TPL[TPS], 100 * t3$C, t3$n, 100 * t4$C, t4$n,
          cr$common, 100 * cr$frac_of_smaller, cr$ratio),
  file.path(TEX, "table2_rows.tex"))

## ---- Table 3 (upper = counts, lower = ratio) ------------------------
L <- character(0)
for (i in 1:6) {
  cells <- character(6)
  for (j in 1:6)
    cells[j] <- if (i == j) sprintf("\\textit{%d}", CNT[i, i])
                else if (j > i) sprintf("$%d$", CNT[i, j])
                else sprintf("$%.2f$", RAT[i, j])
  L <- c(L, paste(c(TPL[i], cells), collapse = " & "), "\\\\")
}
writeLines(paste(L[c(TRUE, FALSE)], L[c(FALSE, TRUE)]), file.path(TEX, "table3_rows.tex"))

## ---- Table 4 --------------------------------------------------------
rowf <- function(md, lbl) {
  r <- T4[T4$mode == md & T4$phase == "inphase", ]; r <- r[match(c("0min","45min"), r$tp), ]
  sprintf("%s & $%s$ & $\\ell_1=%d$, $%.1f\\%%$, $%d$ & $\\ell_1=%d$, $%.1f\\%%$, $%d$ \\\\",
          lbl, format(r$G[1], big.mark = "\\,"),
          r$l[1], 100 * r$C[1], r$n[1], r$l[2], 100 * r$C[2], r$n[2])
}
rna <- TAB[TAB$cohort == "CRS3" & TAB$tp %in% c("0min", "45min"), ]
rna <- rna[match(c("0min", "45min"), rna$tp), ]
writeLines(c(
  rowf("promoter", "Promoter, TSS $\\pm 2$~kb"),
  rowf("genebody", "Gene body $+\\,2$~kb upstream"),
  sprintf("RNA only & $%s$ & $\\ell_1=%d$, $%.1f\\%%$, $%d$ & $\\ell_1=%d$, $%.1f\\%%$, $%d$ \\\\",
          format(rd("gene_counts.csv")$n_genes, big.mark = "\\,"),
          rna$l[1], 100 * rna$C[1], rna$n[1], rna$l[2], 100 * rna$C[2], rna$n[2])),
  file.path(TEX, "table4_rows.tex"))

## ---- Table 5 --------------------------------------------------------
d <- DIR[match(TPS, DIR$tp), ]
writeLines(sprintf("%s%s & $%d$ & $%d$ & $%d$ & $%d$ \\\\",
          ifelse(d$used_in_comparison, "", "\\textit{"), TPL[TPS],
          d$n, d$same, d$oppo, round(100 * d$frac_same)),
  file.path(TEX, "table5_rows.tex"))

## ---- Table S1: top ten of every library ----------------------------
W <- rd("enr_wide.csv")
libs <- readLines("inst/enrichr_libraries.txt")
libs <- trimws(libs); libs <- libs[nzchar(libs) & !startsWith(libs, "#")]
libs <- c(intersect(libs, W$lib), setdiff(sort(unique(W$lib)), libs))
con <- file(file.path(TEX, "top10_rows.tex"), "w"); first <- TRUE
for (L in libs) {
  D <- W[W$lib == L, ]; if (!nrow(D)) next
  D <- head(D[order(D$padj_worst, D$padj_best), ], 10)
  if (!first) cat("\\addlinespace\n", file = con); first <- FALSE
  cat(sprintf("\\bfseries %s & & & \\\\*\n", esc(L)), file = con)
  kmin <- do.call(pmin, c(D[, paste0("k_", TPS)], na.rm = TRUE))
  kmax <- do.call(pmax, c(D[, paste0("k_", TPS)], na.rm = TRUE))
  kmin[is.na(kmin)] <- 0; kmax[is.na(kmax)] <- 0
  cat(sprintf("\\quad %s & %s & %s & %s \\\\\n", esc(D$Term),
      fmtp(D$padj_worst), fmtp(D$padj_best),
      ifelse(kmin == kmax, sprintf("$%d$", kmin),
             sprintf("$%d$--$%d$", kmin, kmax))), file = con, sep = "")
}
close(con)
say("wrote the LaTeX fragments to %s", TEX)

## =====================================================================
##  Supplementary Data 1
## =====================================================================
SD <- file.path(RES, "SuppData1")
unlink(SD, recursive = TRUE); dir.create(file.path(SD, "S5_gene_lists"), recursive = TRUE)

file.copy(file.path(RES, "enr_wide.csv"),      file.path(SD, "S1_enrichment_six_timepoints.csv"))
file.copy(file.path(RES, "enr_dir_long.csv"),  file.path(SD, "S2_enrichment_direction_split.csv"))
file.copy(file.path(RES, "enr_dir_class.csv"), file.path(SD, "S3_direction_classification.csv"))
file.copy(file.path(RES, "enr_libstats.csv"),  file.path(SD, "S4_library_statistics.csv"))

keep <- c(sprintf("CRS3_%s_selected.txt", TPS),
          sprintf("CRS4_%s_selected.txt", TPS),
          "CRS3_core_allTP.txt",
          sprintf("ATAC_genebody_%s_%s_selected.txt",
                  rep(c("0min", "45min"), each = 2), c("inphase", "antiphase")),
          sprintf("ATAC_promoter_%s_%s_selected.txt",
                  rep(c("0min", "45min"), each = 2), c("inphase", "antiphase")),
          "CRS3_5h30min_boundary_l20_selected.txt")
status <- c(rep("primary", 13 + 4), rep("reported", 4), "superseded")
man <- data.frame(file = keep, status = status, n = NA_integer_,
                  stringsAsFactors = FALSE)
for (i in seq_along(keep)) {
  src <- file.path(RES, "genes", keep[i])
  if (!file.exists(src)) next
  man$n[i] <- length(readLines(src))
  file.copy(src, file.path(SD, "S5_gene_lists", keep[i]), overwrite = TRUE)
}
write.csv(man, file.path(SD, "S5_gene_list_manifest.csv"), row.names = FALSE)

gz <- gzfile(file.path(SD, "S6_enrichment_with_member_genes.csv.gz"), "w")
write.csv(rd("enr_long.csv"), gz, row.names = FALSE); close(gz)

writeLines(c(
"Supplementary Data 1",
"====================",
"Complete enrichment output, and every gene list the paper reports.",
"Nothing in the enrichment files has been filtered by hand.",
"",
"S1  every term of all 25 libraries at the six time points, with the",
"    worst and best adjusted P across them. Table S1 of the paper is",
"    the first ten rows of each library after sorting this file.",
"S2  the same for the direction split, by time point and arm, over all",
"    six time points. used_in_comparison marks the four that entered",
"    the SAME_only / OPPO_only / BOTH comparison. The other two, 45min",
"    and 24h, were excluded in advance because the two arms are far",
"    from equal in size there: only 21% and 19% of the selected genes",
"    are same-direction, against 49-61% at the other four, and the",
"    opposite-direction arm returns 7.0 and 11.4 times as many",
"    significant terms as the same-direction arm, where at the four",
"    retained time points the ratio stays within 1.2. Requiring",
"    significance at every time point of one arm would empty SAME_only",
"    through set size rather than biology. Their enrichment was run in",
"    full and their rows are present here in full.",
"S3  the per-term classification behind those counts, over the four",
"    compared time points. cls is 'other' for a term that is neither",
"    exclusive to one arm at all four nor significant in both at all",
"    four; those rows are kept.",
"S4  per library and time point: terms, significant terms, and genes",
"    the library could match -- the three numbers that make adjusted P",
"    and k incomparable between libraries.",
"S5  the gene lists behind every number in the paper, and no others,",
"    each marked primary, reported but not adopted, or superseded.",
"S6  the long-form enrichment output with the member genes."),
file.path(SD, "README.txt"))

## =====================================================================
##  Checks on what was just written
##
##  S2 must carry ALL SIX time points -- the two excluded ones are the
##  whole point of publishing it -- while S3 classifies over four. The
##  two files come from different sources and have been seen to fall
##  out of step, so the condition is asserted rather than assumed.
## =====================================================================
S2 <- read.csv(file.path(SD, "S2_enrichment_direction_split.csv"),
               stringsAsFactors = FALSE)
S3 <- read.csv(file.path(SD, "S3_direction_classification.csv"),
               stringsAsFactors = FALSE)
say("\nS2 rows %d   S3 rows %d", nrow(S2), nrow(S3))
print(table(S2$tp, S2$dir))

bad <- character(0)
if (!setequal(unique(S2$tp), TPS))
  bad <- c(bad, sprintf("S2 is missing time point(s): %s",
                        paste(setdiff(TPS, unique(S2$tp)), collapse = ", ")))
if (!setequal(unique(S2$tp[!S2$used_in_comparison]), setdiff(TPS, TPS4)))
  bad <- c(bad, "S2: used_in_comparison does not mark exactly 45min and 24h")
if (max(S3$n_same, S3$n_oppo) > length(TPS4))
  bad <- c(bad, "S3 was classified over more than the four compared time points")
if (length(bad)) { say(""); for (b in bad) say("*** %s", b)
  stop("Supplementary Data 1 is not consistent; see above.") }

say("wrote %s", SD)
