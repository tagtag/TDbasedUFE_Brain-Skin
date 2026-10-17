## =====================================================================
##  09_figures.R -- Figures 1 to 5
##
##  Every number plotted is read from results/. Nothing is typed in,
##  so a figure cannot drift away from the tables.
##
##  Base graphics only, and ASCII only: the default pdf() fonts have no
##  U+2212, U+2026 or U+00D7, which print as replacement glyphs.
##  Scientific Reports: 180 mm = 7.09 in double column.
## =====================================================================

source("R/00_setup.R")

W2  <- 7.09
INK <- "#1A1A1A"; MUT <- "#9A9A9A"; GRD <- "#DCDCDC"
BRN <- "#2E6FD9"; SKN <- "#C2492B"; ACC <- BRN; ACC2 <- SKN

op  <- function(f, w, h) pdf(file.path(FIG, f), width = w, height = h,
                             pointsize = 8, useDingbats = FALSE)
lab <- function(s) mtext(s, side = 3, line = 0.2, adj = 0, font = 2, cex = 1.0)
lab2 <- function(s) {                      # panel letter, wide left margin
  u <- par("usr"); pl <- par("plt")
  text(u[1] - pl[1] / (pl[2] - pl[1]) * (u[2] - u[1]), u[4], s,
       font = 2, cex = 1.0, adj = c(0, 0.2), xpd = NA)
}
TPL <- c("0", "45 min", "1 h 30", "3 h", "5 h 30", "24 h")

clean <- function(s) {
  s <- gsub("^GTEX-[A-Z0-9]+-[0-9]+-?[A-Z0-9]*-SM-[A-Z0-9]+ *", "", s)
  s <- gsub(" *(GSE[0-9]+ )?sample[s]? [0-9]+$", "", s)
  s <- gsub(" DOID-[0-9]+| C[0-9]{7}", "", s)
  s <- gsub(" *\\((GO|HP):[0-9]+\\)", "", s)
  s <- gsub(" (CL|MP):[0-9]+", "", s)
  s <- gsub(" WP[0-9]+$", "", s)
  gsub(" +", " ", trimws(s))
}
trim <- function(s, n) ifelse(nchar(s) > n, paste0(substr(s, 1, n - 3), "..."), s)
abbrev <- function(l) {                    # _up / _down mean opposite things
  a <- sub("_.*", "", l)
  a <- ifelse(grepl("_up$",   l, ignore.case = TRUE), paste(a, "up"), a)
  ifelse(grepl("_down$", l, ignore.case = TRUE), paste(a, "dn"), a)
}
rd <- function(f) read.csv(file.path(RES, f), stringsAsFactors = FALSE)

## ---- the pipeline's own numbers -------------------------------------
TAB <- rd("table1_table2.csv")
t3  <- TAB[TAB$cohort == "CRS3", ][match(TPS, TAB$tp[TAB$cohort == "CRS3"]), ]
t4  <- TAB[TAB$cohort == "CRS4", ][match(TPS, TAB$tp[TAB$cohort == "CRS4"]), ]
CR  <- rd("table2_replication.csv"); CR <- CR[match(TPS, CR$tp), ]
RAT <- as.matrix(read.csv(file.path(RES, "table3_overlap_ratio.csv"), row.names = 1))
PW  <- rd("table3_overlap_pairs.csv")
DIR <- rd("table5_direction.csv"); DIR <- DIR[match(TPS, DIR$tp), ]
BAND <- range(PW$ratio[PW$ratio < 7])      # the shared-component pair aside

## =====================================================================
fig1 <- function() {
  op("fig1_product_tensor.pdf", W2, 3.9)
  layout(matrix(1:2, 1), widths = c(2.45, 1))
  par(mar = c(0.2, 0.2, 1.5, 0.2), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(0, 100), ylim = c(0, 100), axes = FALSE, xlab = "", ylab = "")
  lab("a")
  box2 <- function(x, y, w, h, col, title, sub) {
    for (c in 0:1) rect(x + c * w / 2, y, x + (c + 1) * w / 2, y + h,
      col = adjustcolor(col, 0.15 + 0.12 * c), border = col, lwd = 0.7)
    text(x + w / 2, y + h + 5.5, title, font = 2, col = col)
    text(x + w / 2, y - 5.0, sub, cex = 0.88, col = INK)
  }
  box2(10, 60, 18, 24, BRN, "Brain", expression(x[ijk] * ":" ~ N %*% 2 %*% K))
  box2(10, 17, 18, 24, SKN, "Skin",  expression(y[isd] * ":" ~ N %*% 2 %*% D))
  arrows(5.5, 17, 5.5, 84, code = 3, length = 0.04, col = INK)
  text(3.0, 50.5, "genes  i = 1 ... N", srt = 90, cex = 0.88, col = INK)
  text(33.5, 50.5, expression(symbol("\304")), cex = 1.8, col = INK)
  for (k in 0:3) rect(39 + k * 1.9, 36 + k * 1.9, 60 + k * 1.9, 60 + k * 1.9,
    col = adjustcolor("#6E7B8B", 0.11), border = "#6E7B8B", lwd = 0.7)
  text(52, 79, "product tensor", font = 2, col = INK)
  text(52, 71, expression(z[ijksd] == x[ijk] * y[isd]), col = INK)
  text(52, 27, expression(N %*% 2 %*% K %*% 2 %*% D), cex = 0.88, col = INK)
  arrows(68, 50.5, 74, 50.5, length = 0.05, col = INK)
  text(71, 55.5, "HOSVD", cex = 0.9, col = INK)
  text(88, 90, expression(G(l[1] * l[2] * l[3] * l[4] * l[5])), col = INK)
  text(88, 81, expression(u[l[2] * j] * "," ~ u[l[4] * s] ~ "reverse sign"), cex = 0.85)
  text(88, 74, expression(u[l[3] * k] * "," ~ u[l[5] * d] ~ "uniform sign"), cex = 0.85)
  text(88, 67, expression("max |" * G * "| along" ~ l[1]), cex = 0.85)
  set.seed(4)
  xx <- seq(74, 102, length.out = 70)
  yy <- rnorm(70, 0, 1.1); yy[c(9, 23, 41, 58, 64)] <- c(5.4, -4.8, 6.1, -5.2, 4.4)
  big <- abs(yy) > 3
  segments(min(xx), 35, max(xx), 35, col = GRD)
  segments(xx, 35, xx, 35 + yy * 2, col = ifelse(big, ACC, MUT),
           lwd = ifelse(big, 1.4, 0.6))
  text(88, 56, expression(u[l[1] * i]), col = INK)
  text(88, 14, expression(chi^2 ~ "fit with" ~ sigma ~ "from the null"), cex = 0.85)
  text(88, 7.5, sprintf("BH < %.2f", BHTH), cex = 0.85)
  text(88, 2.5, "selected genes", font = 2, cex = 0.95, col = ACC)

  par(mar = c(3.0, 3.0, 1.5, 0.5))
  plot(NA, xlim = c(0.4, 3.6), ylim = c(-1.45, 1.75), axes = FALSE, xlab = "", ylab = "")
  lab("b")
  b <- c(1, 1, -1); s <- c(1, 0.05, 1)
  nm <- c("both", "brain\nonly", "opposite"); vb <- c("selected", "cancels", "selected")
  vc <- c(ACC, MUT, ACC2); abline(h = 0, col = GRD)
  for (i in 1:3) {
    rect(i - 0.30, 0, i - 0.05, b[i] * 0.80, col = adjustcolor(BRN, .75), border = NA)
    rect(i + 0.00, 0, i + 0.25, s[i] * 0.80, col = adjustcolor(SKN, .75), border = NA)
    text(i, -1.12, nm[i], cex = 0.9); text(i, 1.62, vb[i], cex = 0.9, font = 2, col = vc[i])
    text(i, 1.28, sprintf("%+.2f", b[i] * s[i]), cex = 0.85)
  }
  mtext(expression(x %.% y), side = 2, line = 0.2, at = 1.28, las = 1, cex = 0.8, col = MUT)
  axis(2, c(-0.80, 0, 0.80), c("down", "0", "up"), las = 1, cex.axis = 0.88,
       col = MUT, col.axis = INK, tck = -0.02)
  mtext("group difference", side = 2, line = 1.9, cex = 0.9)
  legend("bottom", c("brain", "skin"), fill = c(BRN, SKN), border = NA,
         bty = "n", cex = 0.9, horiz = TRUE, inset = -0.02)
  dev.off()
}

## =====================================================================
fig3 <- function() {
  op("fig3_structure_replication.pdf", W2, 2.7)
  par(mfrow = c(1, 3), mar = c(4, 3.6, 1.8, .8), mgp = c(2.3, .6, 0),
      cex.axis = .9, cex.lab = .95, tck = -.02)
  bp <- barplot(rbind(100 * t3$C, 100 * t4$C), beside = TRUE, names.arg = TPL,
                ylim = c(0, 100), col = c(adjustcolor(ACC, .85), adjustcolor(ACC2, .6)),
                border = NA, las = 2, ylab = "concentration  C  (%)")
  lab("a"); box(bty = "l", col = MUT)
  w <- which.min(t4$C)
  text(bp[2, w], 100 * t4$C[w] + 6, sprintf("%.0f%%", 100 * t4$C[w]),
       cex = .9, col = ACC2, font = 2)
  legend("bottomright", c("CRS3 (10 d)", "CRS4 (20 d)"), bg = "white", box.col = NA,
         fill = c(ACC, adjustcolor(ACC2, .6)), border = NA, cex = .88)

  par(mar = c(4, 3.6, 1.8, 1.4))
  z <- RAT; diag(z) <- NA
  image(1:6, 1:6, t(z)[, 6:1], col = colorRampPalette(c("#FFFFFF", ACC))(32),
        zlim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
  lab("b")
  axis(1, 1:6, TPL, las = 2, col = MUT, cex.axis = .88)
  axis(2, 1:6, rev(TPL), las = 1, col = MUT, cex.axis = .88)
  for (i in 1:6) for (j in 1:6) if (i != j)
    text(j, 7 - i, sprintf("%.1f", RAT[i, j]), cex = .8,
         col = if (RAT[i, j] > 7) "white" else INK,
         font = if (RAT[i, j] > 7) 2 else 1)
  mtext("overlap / chance", side = 3, line = .2, adj = 1, cex = .78)

  par(mar = c(4, 3.6, 1.8, .8))
  plot(1:6, CR$ratio, type = "n", xaxt = "n", ylim = c(0, max(CR$ratio) + 1),
       xlim = c(.6, 6.4), xlab = "", ylab = "CRS3 vs CRS4 overlap / chance")
  lab("c")
  rect(.6, BAND[1], 6.4, BAND[2], col = adjustcolor(ACC, .13), border = NA)
  text(6.3, mean(BAND), "within CRS3", pos = 2, cex = .82, col = ACC)
  abline(h = 1, lty = 2, col = MUT); text(.75, 1.4, "chance", cex = .82, col = MUT, adj = 0)
  points(1:6, CR$ratio, pch = 21, cex = 1.6, lwd = 1.1,
         bg = ifelse(CR$ratio < 2, ACC2, ACC), col = "white")
  axis(1, 1:6, TPL, las = 2, col = MUT, cex.axis = .88)
  w <- which.min(CR$ratio)
  text(w + .1, CR$ratio[w] + .8, sprintf("%d genes", CR$common[w]), cex = .82,
       col = ACC2, adj = 0)
  box(bty = "l", col = MUT); dev.off()
}

## =====================================================================
lolli <- function(D, colmap, xlab, lmar, trimn, ymax = NULL) {
  D$Term <- trim(clean(D$Term), trimn)
  rows <- list(); y <- 0
  for (L in unique(D$lib)) {
    y <- y + 1
    rows[[length(rows) + 1]] <- data.frame(y = y, head = TRUE, lib = L, Term = L, v = NA)
    d <- D[D$lib == L, ]
    for (r in seq_len(nrow(d))) { y <- y + 1
      rows[[length(rows) + 1]] <- data.frame(y = y, head = FALSE, lib = L,
                                             Term = d$Term[r], v = d$v[r]) }
    y <- y + 0.4
  }
  R <- do.call(rbind, rows); R$y <- max(R$y) - R$y + 1
  if (!is.null(ymax)) R$y <- R$y + (ymax - max(R$y))
  par(mar = c(3.2, lmar, .9, .6), mgp = c(1.9, .5, 0), cex.axis = .85, tck = -.012)
  plot(NA, xlim = c(0, max(R$v, na.rm = TRUE) * 1.06),
       ylim = c(.3, (if (is.null(ymax)) max(R$y) else ymax) + .7),
       yaxt = "n", xlab = xlab, ylab = "", bty = "n")
  abline(v = -log10(0.05), lty = 2, col = MUT)
  b <- R[!R$head, ]
  segments(0, b$y, b$v, b$y, col = adjustcolor(colmap[b$lib], .5), lwd = 1.7)
  points(b$v, b$y, pch = 19, cex = .85, col = colmap[b$lib])
  axis(2, b$y, paste0("  ", b$Term), las = 1, lwd = 0, line = -.4, hadj = 1)
  h <- R[R$head, ]
  axis(2, h$y, h$Term, las = 1, lwd = 0, line = -.4, hadj = 1, font = 2, cex.axis = .82)
  axis(1, col = MUT)
}

fig4 <- function() {
  S <- rd("enr_wide.csv")
  GA <- c("ARCHS4_Tissues", "Mouse_Gene_Atlas", "GTEx_Tissue_Expression_Down",
          "Allen_Brain_Atlas_up")
  GB <- c("MSigDB_Hallmark_2020", "Reactome_Pathways_2024",
          "TRRUST_Transcription_Factors_2019",
          "MGI_Mammalian_Phenotype_Level_4_2024", "Jensen_DISEASES_Curated_2025")
  top <- function(libs) do.call(rbind, lapply(intersect(libs, unique(S$lib)), function(L) {
    d <- head(S[S$lib == L, ][order(S$padj_worst[S$lib == L],
                                    S$padj_best[S$lib == L]), ], 5)
    data.frame(lib = L, Term = d$Term, v = -log10(pmax(d$padj_worst, 1e-100)),
               stringsAsFactors = FALSE) }))
  A <- top(GA); B <- top(GB)
  ym <- max(nrow(A) + length(unique(A$lib)), nrow(B) + length(unique(B$lib)))
  xl <- expression(-log[10] ~ "(worst adjusted " * P * ")")
  op("fig4_enrichment.pdf", W2, 0.165 * ym + 1.1)
  par(mfrow = c(1, 2))
  lolli(A, setNames(colorRampPalette(c(ACC, "#6E7B8B"))(length(unique(A$lib))),
                    unique(A$lib)), xl, 11.5, 34, ym); lab2("a")
  mtext("tissue attribution", side = 3, line = -.2, adj = 1, cex = .8)
  lolli(B, setNames(colorRampPalette(c("#6E7B8B", ACC2))(length(unique(B$lib))),
                    unique(B$lib)), xl, 11.5, 34, ym); lab2("b")
  mtext("function and disease", side = 3, line = -.2, adj = 1, cex = .8)
  dev.off()
}

## =====================================================================
fig5 <- function() {
  op("fig5_direction_split.pdf", W2, 3.4)
  layout(matrix(c(1, 2, 2), 1, 3))
  par(mar = c(4.2, 3.8, 1.8, .8), mgp = c(2.4, .6, 0), cex.axis = .9,
      cex.lab = .95, tck = -.02)
  bp <- barplot(rbind(DIR$same, DIR$oppo), names.arg = TPL,
                col = c(adjustcolor(ACC, .85), adjustcolor(ACC2, .6)), border = NA,
                las = 2, ylab = "selected genes", ylim = c(0, max(DIR$n) * 1.15))
  lab("a"); box(bty = "l", col = MUT)
  for (i in which(!DIR$used_in_comparison)) {
    text(bp[i], DIR$n[i] + max(DIR$n) * .045, "x", cex = 1.2, font = 2)
    rect(bp[i] - .5, 0, bp[i] + .5, DIR$n[i], border = INK, lty = 3, lwd = .8)
  }
  mtext("x = excluded from the comparison", side = 1, line = 2.9, adj = 1,
        cex = .72, col = INK)
  legend("topleft", c("same direction", "opposite"), bg = "white", box.col = NA,
         fill = c(ACC, adjustcolor(ACC2, .6)), border = NA, cex = .88)

  D2 <- rd("enr_dir_long.csv"); D3 <- rd("enr_dir_class.csv")
  D2 <- D2[D2$used_in_comparison %in% c(TRUE, "TRUE"), ]
  worst <- tapply(D2$Padj, paste(D2$lib, D2$Term, D2$dir), max)
  pick <- function(cl, arm, n = 8) {
    d <- D3[D3$cls == cl, ]; if (!nrow(d)) return(NULL)
    d$w <- worst[paste(d$lib, d$Term, arm)]; d <- d[is.finite(d$w), ]
    d <- head(d[order(d$w), ], n)
    data.frame(lib = sprintf("%s only  (n = %d)", toupper(sub("_only", "", cl)),
                             sum(D3$cls == cl)),
               Term = paste0(clean(d$Term), "  [", abbrev(d$lib), "]"),
               v = -log10(pmax(d$w, 1e-100)), stringsAsFactors = FALSE)
  }
  P <- rbind(pick("SAME_only", "same"), pick("OPPO_only", "oppo"))
  if (is.null(P) || !nrow(P)) { plot.new(); lab2("b"); dev.off(); return(invisible()) }
  lolli(P, setNames(c(ACC, ACC2), unique(P$lib)),
        expression(-log[10] ~ "(worst adjusted " * P * " across the four time points)"),
        13.5, 44)
  lab2("b"); dev.off()
}

for (f in list(fig1, fig3, fig4, fig5))
  tryCatch(f(), error = function(e) { message("FAILED: ", conditionMessage(e))
                                      while (dev.cur() > 1) dev.off() })
say("\nwrote: %s", paste(list.files(FIG, pattern = "^fig"), collapse = ", "))
say("Figure 2 (the sigma fit) is drawn by R/09b_sigma_figure.R")
