## =====================================================================
##  09b_sigma_figure.R -- Figure 2, the fit of the null width sigma
##
##  One PDF per time point. The paper shows 3h; the other five go to
##  the supplement.
##
##  (a) the objective J(sigma) of Eq. 6, on a logarithmic axis
##  (b-d) the histogram of 1 - P at 0.6 sigma, sigma and 1.6 sigma
##
##  The peak at 1 - P = 0 is NOT removed. Differential-expression
##  pipelines usually drop it; keeping it and still obtaining a flat
##  null is a property of the method worth showing.
## =====================================================================

source("R/00_setup.R")
R <- readRDS(file.path(RES, "runs.rds"))

INK <- "#1A1A1A"; ACC <- "#2E6FD9"; MUT <- "#9A9A9A"; BAR <- "#8FA3BF"

one <- function(tp) {
  r <- R[[paste0("CRS3_", tp)]]
  u <- r$table$u; f <- r$fit; s <- r$sigma

  pdf(file.path(FIG, sprintf("sigma_opt_%s.pdf", tp)),
      width = 7.2, height = 6.0, pointsize = 9, useDingbats = FALSE)
  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1), mgp = c(2.4, .6, 0), tck = -.02)

  ## (a) the objective. Show the stretch around the minimum: from the
  ## local maximum on its left up to the right end of the grid.
  keep <- is.finite(f$J)
  g <- f$grid[keep]; J <- f$J[keep]
  imin <- which.min(J)
  left <- if (imin > 2) max(1, which.max(J[seq_len(imin - 1)])) else 1
  plot(g[left:length(g)], J[left:length(J)], type = "l", log = "x", col = INK,
       xlab = expression(sigma), ylab = expression(J(sigma)))
  abline(v = s, col = ACC, lwd = 1.4)
  mtext("(a)", 3, .3, adj = 0, font = 2)
  ## Top LEFT: J rises steeply to the right, so the right-hand corner is
  ## where the curve is. A white box keeps the text legible wherever the
  ## curve happens to pass.
  legend("topleft", inset = c(0.04, 0.08),
         legend = c(sprintf("sigma = %.5f", s),
                    sprintf("C = %.1f%%", 100 * r$C)),
         bty = "o", bg = "white", box.col = NA,
         cex = .9, text.col = ACC, y.intersp = 1.1)

  ## (b-d) the P-value histogram at three widths
  mult <- c(0.6, 1.0, 1.6); pl <- c("b", "c", "d")
  for (i in seq_along(mult)) {
    P <- pchisq((u / (s * mult[i]))^2, 1, lower.tail = FALSE)
    h <- hist(1 - P, breaks = seq(0, 1, length.out = 101), plot = FALSE)
    plot(h, col = BAR, border = NA, main = "",
         xlab = expression(1 - P), ylab = "genes")
    abline(h = mean(h$counts[h$mids < 0.85]), lty = 2, col = MUT)
    mtext(sprintf("(%s)  %.1f x sigma", pl[i], mult[i]), 3, .3, adj = 0, font = 2)
  }
  dev.off()
}

for (tp in TPS) tryCatch(one(tp), error = function(e) {
  message("FAILED ", tp, ": ", conditionMessage(e))
  while (dev.cur() > 1) dev.off() })
say("wrote %s", paste(list.files(FIG, pattern = "^sigma_opt"), collapse = ", "))
