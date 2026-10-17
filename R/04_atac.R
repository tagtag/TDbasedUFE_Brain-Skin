## =====================================================================
##  04_atac.R -- the chromatin-accessibility leg
##
##  Part 1 aggregates ATAC peaks to genes, two window definitions.
##  Part 2 adds the result to the brain side as a fourth mode m
##  (RNA, ATAC) and decomposes the six-mode tensor.
##
##  Because the condition contrast is taken before m is read, the
##  difference in baseline scale between expression and accessibility
##  cancels. The ATAC animals are the same animals as the RNA ones --
##  the script stops if they are not.
##
##  Produces Table 4.
## =====================================================================

source("R/00_setup.R")
FLANK <- 2000L

## =====================================================================
##  Part 1: peaks -> genes
## =====================================================================
atac_to_genes <- function(MODE) {
  stopifnot(MODE %in% c("promoter", "genebody"))
  outf <- file.path(DATA, sprintf("atac_gene_%s2kb.tsv.gz", MODE))
  if (file.exists(outf)) { say("have %s", basename(outf)); return(outf) }
  say("=== peak to gene: %s, flank %d ===", MODE, FLANK)

  gtf <- file.path(DATA, "gencode.vM17.annotation.gtf.gz")
  tmp <- tempfile(fileext = ".tsv")
  awkp <- paste0("$3==\"transcript\" && $9 ~ /transcript_type \"protein_coding\"/ ",
                 "{print $1\"\\t\"$4\"\\t\"$5\"\\t\"$7\"\\t\"$9}")
  system(paste("zcat", shQuote(gtf), "| awk -F'\\t'", shQuote(awkp), ">", shQuote(tmp)))
  TX <- fread(tmp, sep = "\t", header = FALSE, quote = "",
              col.names = c("chr", "start", "end", "strand", "attr"))
  unlink(tmp)
  if (!nrow(TX)) stop("no transcripts extracted from the GTF")
  say("protein-coding transcripts: %d", nrow(TX))
  TX[, gene := sub('^.*gene_name "([^"]+)".*$', "\\1", attr)][, attr := NULL]
  TX[, chr := sub("^chr", "", chr)]          # the peaks are Ensembl-style

  if (MODE == "promoter") {
    ## one window per transcript start, not one merged window per gene
    TX[, tss := fifelse(strand == "+", start, end)]
    PR <- unique(TX[, .(gene, chr, start = pmax(1L, tss - FLANK), end = tss + FLANK)])
  } else {
    ## gene body, extended upstream only
    GB <- TX[, .(gstart = min(start), gend = max(end), strand = strand[1]),
             by = .(gene, chr)]
    GB[, start := fifelse(strand == "+", pmax(1L, gstart - FLANK), gstart)]
    GB[, end   := fifelse(strand == "+", gend, gend + FLANK)]
    PR <- GB[, .(gene, chr, start, end)]
  }
  say("windows: %d  genes: %d  median width: %d bp",
      nrow(PR), uniqueN(PR$gene), as.integer(median(PR$end - PR$start)))

  pf <- file.path(DATA, "GSE292231_bulkATAC_peakCounts.csv.gz")
  PK <- fread(cmd = paste("zcat", shQuote(pf)), sep = "\t", header = TRUE)
  setnames(PK, 1, "region")
  samples <- setdiff(names(PK), "region")
  say("peaks: %d  samples: %d", nrow(PK), length(samples))
  PK[, chr   := sub("^chr", "", sub(":.*$", "", region))]
  PK[, start := as.integer(sub("^.*:([0-9]+)-[0-9]+$", "\\1", region))]
  PK[, end   := as.integer(sub("^.*-([0-9]+)$",        "\\1", region))]
  if (!length(intersect(unique(PK$chr), unique(PR$chr))))
    stop("chromosome names do not match between the peaks and the GTF")

  setkey(PR, chr, start, end)
  ## a peak overlapping several windows counts towards every gene
  ov <- foverlaps(PK[, .(chr, start, end, idx = .I)], PR,
                  by.x = c("chr", "start", "end"), type = "any", nomatch = NULL)
  say("peak-gene pairs: %d   peaks assigned: %d (%.1f%%)",
      nrow(ov), uniqueN(ov$idx), 100 * uniqueN(ov$idx) / nrow(PK))

  MM <- PK[ov$idx, ..samples]; MM[, gene := ov$gene]
  agg <- MM[, lapply(.SD, sum), by = gene, .SDcols = samples]
  setorder(agg, gene)
  say("genes with at least one peak: %d", nrow(agg))
  fwrite(agg, outf, sep = "\t", compress = "gzip")
  outf
}

## =====================================================================
##  Part 2: the six-mode tensor
## =====================================================================
map <- read.csv(file.path(DATA, "brain_sample_map.csv"), stringsAsFactors = FALSE)
B   <- read_brain()
X   <- read_skin()

run_omics <- function(TP, AF) {
  stopifnot(TP %in% c("0min", "45min"))
  ATP <- c("0min" = "Control", "45min" = "45min")[[TP]]   # the ATAC group's name
  say("=== omics tensor  %s  (ATAC group: %s)  %s ===", TP, ATP, basename(AF))

  ctl <- map$column[map$cohort == "CRS3" & map$hist == "Handling" & map$tp == "0min"]
  trt <- map$column[map$cohort == "CRS3" & map$hist == HIST[["CRS3"]] & map$tp == TP]
  sx  <- call_sex(B, c(ctl, trt))

  A <- fread(AF, sep = "\t", data.table = FALSE)
  names(A)[1] <- "gene"; A <- A[!duplicated(A$gene), ]; rownames(A) <- A$gene
  anim  <- function(v) sub("^.*_(CRS3_v[0-9]+)$", "\\1", v)
  acols <- setdiff(colnames(A), "gene")
  a_ctl <- acols[grepl("^Handling_Control_", acols)]
  a_trt <- acols[grepl(paste0("^Restraint_", ATP, "_"), acols)]
  if (!setequal(anim(a_ctl), ctl) || !setequal(anim(a_trt), trt))
    stop("the ATAC animals do not match the RNA animals for ", TP)
  say("same animals in RNA and ATAC: ok")

  ## order both sides identically, females first
  ordv  <- function(v) c(v[sx[v] == "F"], v[sx[v] == "M"])
  ctl   <- ordv(ctl); trt <- ordv(trt); NR <- length(ctl)
  stopifnot(NR == length(trt), all(sx[ctl] == sx[trt]))
  a_ctl <- a_ctl[match(ctl, anim(a_ctl))]
  a_trt <- a_trt[match(trt, anim(a_trt))]

  g <- Reduce(intersect, list(rownames(B), rownames(A), rownames(X)))
  g <- setdiff(g, c(YGEN, "Xist")); G <- length(g)
  say("common genes (RNA & ATAC & skin): %d", G)

  Lr <- lognorm(B[g, c(ctl, trt)])
  La <- lognorm(A[g, c(a_ctl, a_trt)])
  Ls <- lognorm(X[g, ])

  Xb <- array(0, c(G, 2, NR, 2))
  Xb[, 1, , 1] <- Lr[, ctl];   Xb[, 2, , 1] <- Lr[, trt]     # m = 1 : RNA
  Xb[, 1, , 2] <- La[, a_ctl]; Xb[, 2, , 2] <- La[, a_trt]   # m = 2 : ATAC
  Ys <- array(0, c(G, 2, 3)); Ys[, 1, ] <- Ls[, SKIN_CTL]; Ys[, 2, ] <- Ls[, SKIN_TRT]
  Z  <- array(0, c(G, 2, NR, 2, 2, 3))
  for (m in 1:2) for (s in 1:2) for (d in 1:3) Z[, , , m, s, d] <- Xb[, , , m] * Ys[, s, d]

  invisible(capture.output(
    H <- hosvd(as.tensor(Z), ranks = c(GRANK, 2, NR, 2, 2, 3))))
  U <- H$U; Cr <- H$Z@data

  j2 <- opp(U[[2]]); j3 <- same(U[[3]])[1]
  m_in <- same(U[[4]])[1]; m_anti <- opp(U[[4]])       # omics mode
  j5 <- opp(U[[5]]); j6 <- same(U[[6]])[1]
  stopifnot(length(j2) > 0, length(m_anti) > 0, length(j5) > 0, !is.na(j3), !is.na(j6))

  ## Both phases are carried forward in parallel. Letting max |G| choose
  ## between them would hand the result to whichever is noisier.
  one <- function(Gl, phase) {
    cand <- seq_len(GRANK - 1)                    # the boundary is excluded here
    L <- cand[which.max(abs(Gl[cand]))]
    sel <- select_genes(U[[1]][, L], g)
    say("  %-9s l = %2d  G = %.4g  sigma*sqrtG = %.4f  C = %.1f%%  n = %d",
        phase, L, Gl[L], sel$sigma * sqrt(G),
        100 * concentration(sel$sigma, G), length(sel$selected))
    list(phase = phase, G = G, l = L, sigma = sel$sigma,
         C = concentration(sel$sigma, G), n = length(sel$selected),
         genes = sel$selected)
  }
  list(inphase   = one(Cr[, j2, j3, m_in,   j5, j6], "inphase"),
       antiphase = one(Cr[, j2, j3, m_anti, j5, j6], "antiphase"))
}

## ---------------------------------------------------------------------
CACHE <- file.path(RES, "cache"); dir.create(CACHE, showWarnings = FALSE)
rows <- list()
for (MODE in c("promoter", "genebody")) {
  AF <- atac_to_genes(MODE)
  for (TP in c("0min", "45min")) {
    cf <- file.path(CACHE, sprintf("ATAC_%s_%s.rds", MODE, TP))
    if (file.exists(cf)) {
      say("=== omics %s %s (cached) ===", MODE, TP)
      rr <- readRDS(cf)
    } else {
      rr <- run_omics(TP, AF)
      saveRDS(rr, cf)
    }
    for (ph in names(rr)) {
      r <- rr[[ph]]
      tag <- sprintf("ATAC_%s_%s_%s", MODE, TP, ph)
      write_genes(r$genes, file.path(GEN, paste0(tag, "_selected.txt")))
      rows[[tag]] <- data.frame(mode = MODE, tp = TP, phase = ph, G = r$G,
                                l = r$l, sigma = r$sigma, C = r$C, n = r$n)
    }
    cat("\n")
  }
}
TAB4 <- do.call(rbind, rows); rownames(TAB4) <- NULL
write.csv(TAB4, file.path(RES, "table4_atac.csv"), row.names = FALSE)
print(TAB4, row.names = FALSE, digits = 4)

## ---- did adding ATAC change which genes are selected? ---------------
## Compared on the gene set the ATAC aggregation can reach, so that the
## RNA-only list is not credited with genes the ATAC run never saw.
runs <- readRDS(file.path(RES, "runs.rds"))
say("\nwith ATAC against without, gene-body windows:")
for (TP in c("0min", "45min")) {
  w  <- readLines(file.path(GEN, sprintf("ATAC_genebody_%s_inphase_selected.txt", TP)))
  G  <- TAB4$G[TAB4$mode == "genebody" & TAB4$tp == TP & TAB4$phase == "inphase"][1]
  A  <- fread(file.path(DATA, "atac_gene_genebody2kb.tsv.gz"), sep = "\t",
              select = 1, data.table = FALSE)[[1]]
  rna <- intersect(runs[[paste0("CRS3_", TP)]]$genes, A)
  cm  <- length(intersect(w, rna))
  sm  <- min(length(w), length(rna)); lg <- max(length(w), length(rna))
  say("  %-6s with %4d  without %4d  common %4d  %.1f%% of the smaller (chance %.1f%%)",
      TP, length(w), length(rna), cm, 100 * cm / sm, 100 * lg / G)
}
