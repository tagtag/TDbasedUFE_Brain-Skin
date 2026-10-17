## =====================================================================
##  06_direction.R -- concordant and discordant arms
##
##  The tensor is non-negative, so the sign of the core element G
##  together with the sign of u fixes the RELATIVE direction of the two
##  contrasts:  sign(G * u_i) > 0  means gene i moves the same way in
##  brain and skin.
##
##  sign(G) differs between time points, so sign(u) alone names nothing.
##  It is read from the run rather than typed in.
## =====================================================================

source("R/00_setup.R")
R <- readRDS(file.path(RES, "runs.rds"))

rows <- list()
for (tp in TPS) {
  r <- R[[paste0("CRS3_", tp)]]
  d <- r$table[r$table$Q < BHTH, ]
  gs <- sign(r$Gval)
  same <- d$gene[sign(d$u) == gs]        # sign(G * u) > 0
  oppo <- d$gene[sign(d$u) != gs]
  write_genes(same, file.path(GEN, sprintf("CRS3_%s_same.txt", tp)))
  write_genes(oppo, file.path(GEN, sprintf("CRS3_%s_oppo.txt", tp)))
  rows[[tp]] <- data.frame(tp = tp, G_sign = gs, n = nrow(d),
                           same = length(same), oppo = length(oppo),
                           frac_same = length(same) / nrow(d),
                           used_in_comparison = tp %in% TPS4)
}
D <- do.call(rbind, rows); rownames(D) <- NULL
print(D, row.names = FALSE, digits = 3)
write.csv(D, file.path(RES, "table5_direction.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
##  Why only four time points enter the comparison
##
##  At 45min and 24h the two arms are far from equal: 21% and 19% of
##  the selected genes are same-direction, against 49-61% at the other
##  four. In the enrichment the opposite-direction arm then returns 7.0
##  and 11.4 times as many significant terms as the same-direction arm,
##  where at the four retained time points that ratio stays within 1.2.
##  Requiring a term to be significant at EVERY time point of one arm
##  would make the SAME_only class empty by construction -- an artefact
##  of set size, not a fact about biology. The two are dropped from the
##  COMPARISON here, before it is carried out; their enrichment is run
##  in full and every row is kept.
##
##  Those two time points also select the same gene component as each
##  other, so they are not two independent observations in any case.
## ---------------------------------------------------------------------
say("")
for (tp in TPS)
  say("%-8s same=%4d oppo=%4d  %s", tp, D$same[D$tp == tp], D$oppo[D$tp == tp],
      if (tp %in% TPS4) "in the comparison" else "excluded (arms too unequal in size)")
say("\ncomparison uses: %s", paste(TPS4, collapse = ", "))
