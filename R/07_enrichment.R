## =====================================================================
##  07_enrichment.R -- Enrichr over a library list fixed in advance
##
##  The 25 libraries in inst/enrichr_libraries.txt were chosen before
##  any result was inspected. Libraries assembled automatically from
##  submitted gene lists (Rummagene, RummaGEO, HDSigDB,
##  Enrichr_Submissions, Enrichr_Users_Contributed, PerturbAtlas) are
##  excluded: they rank highly for any input. Up/down pairs are always
##  included together, so neither direction can be reported alone.
##
##  Adjusted P and overlap size are compared only WITHIN a library.
##  Between libraries they are not comparable, because the number of
##  terms, the set sizes and the number of mappable mouse-to-human
##  symbols all differ -- enr_libstats.csv records those three numbers.
##
##  The script resumes: a (list, library) pair already on disk is not
##  requested again.
## =====================================================================

source("R/00_setup.R")

LIBS <- trimws(readLines("inst/enrichr_libraries.txt"))
LIBS <- LIBS[nzchar(LIBS) & !grepl("^#", LIBS)]
BASE <- "https://maayanlab.cloud/Enrichr"
ENR  <- file.path(RES, "enrichr"); dir.create(ENR, showWarnings = FALSE)
say("%d libraries", length(LIBS))

sh  <- function(a) system2("curl", shQuote(a), stdout = TRUE, stderr = FALSE)
tsv <- function(tag, lb) file.path(ENR, tag,
         paste0(gsub("[^A-Za-z0-9_.-]", "_", lb), ".tsv"))

fetch <- function(gene_file, tag) {
  d <- file.path(ENR, tag); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  todo <- LIBS[!file.exists(vapply(LIBS, function(l) tsv(tag, l), ""))]
  if (!length(todo)) { say("%-18s cached", tag); return(invisible()) }
  ng <- length(readLines(gene_file))
  say("%-18s genes %4d   libraries to fetch %d", tag, ng, length(todo))

  r <- sh(c("-s", "--max-time", "120", "-X", "POST",
            "-F", paste0("list=<", gene_file),
            "-F", paste0("description=", tag), paste0(BASE, "/addList")))
  uid <- tryCatch(fromJSON(paste(r, collapse = ""))$userListId,
                  error = function(e) NA)
  if (is.na(uid)) { print(r); stop("addList failed for ", tag) }

  for (lb in todo) {
    txt <- paste(sh(c("-s", "--max-time", "180", "-G",
                      "--data-urlencode", paste0("userListId=", uid),
                      "--data-urlencode", paste0("backgroundType=", lb),
                      paste0(BASE, "/enrich"))), collapse = "")
    j <- tryCatch(fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(j) || !length(j) || !length(j[[1]])) {
      say("   %-42s no result", lb)
      write.table(data.frame(Term = character(0), P = numeric(0), Padj = numeric(0),
                             Overlap_n = integer(0), Genes = character(0)),
                  tsv(tag, lb), sep = "\t", row.names = FALSE, quote = FALSE)
      next
    }
    ## each row is [rank, term, P, z, combined, genes, adjP, oldP, oldAdjP]
    df <- do.call(rbind, lapply(j[[1]], function(z) data.frame(
      Term = z[[2]], P = z[[3]], Padj = z[[7]], Overlap_n = length(z[[6]]),
      Genes = paste(unlist(z[[6]]), collapse = ";"), stringsAsFactors = FALSE)))
    write.table(df, tsv(tag, lb), sep = "\t", row.names = FALSE, quote = FALSE)
    say("   %-42s terms %5d   padj<%.2f %4d", lb, nrow(df), ALPHA, sum(df$Padj < ALPHA))
    Sys.sleep(1)
  }
}

## ---- the lists -------------------------------------------------------
for (tp in TPS) fetch(file.path(GEN, sprintf("CRS3_%s_selected.txt", tp)), paste0("tp", tp))
for (tp in TPS) fetch(file.path(GEN, sprintf("CRS3_%s_same.txt", tp)),     paste0("dir", tp, "same"))
for (tp in TPS) fetch(file.path(GEN, sprintf("CRS3_%s_oppo.txt", tp)),     paste0("dir", tp, "oppo"))

## =====================================================================
##  Assemble. Note that the long and wide tables hold only the terms
##  that reach padj < ALPHA; a blank padj_<tp> in the wide table means
##  "not significant at that time point", which is why n_sig counts the
##  non-missing entries.
## =====================================================================
read1 <- function(tag, lb) {
  p <- tsv(tag, lb)
  if (!file.exists(p)) { say("MISSING: %s", p); return(NULL) }
  tryCatch(read.delim(p, quote = "", comment.char = "", stringsAsFactors = FALSE),
           error = function(e) NULL)
}

long <- stat <- list()
for (tp in TPS) for (lb in LIBS) {
  d <- read1(paste0("tp", tp), lb)
  if (is.null(d) || !nrow(d)) {
    stat[[length(stat) + 1]] <- data.frame(lib = lb, tp = tp, n_terms = 0,
                                           n_sig = 0, n_matched = 0); next }
  mg <- length(unique(unlist(strsplit(paste(d$Genes, collapse = ";"), ";"))))
  stat[[length(stat) + 1]] <- data.frame(lib = lb, tp = tp, n_terms = nrow(d),
                                         n_sig = sum(d$Padj < ALPHA), n_matched = mg)
  d <- d[d$Padj < ALPHA, , drop = FALSE]
  if (nrow(d)) long[[length(long) + 1]] <-
    data.frame(lib = lb, tp = tp, Term = d$Term, P = d$P, Padj = d$Padj,
               k = d$Overlap_n, Genes = d$Genes, stringsAsFactors = FALSE)
}
S <- do.call(rbind, stat); L <- do.call(rbind, long)
write.csv(S, file.path(RES, "enr_libstats.csv"), row.names = FALSE)
write.csv(L, file.path(RES, "enr_long.csv"),     row.names = FALSE)

key <- paste(L$lib, L$Term, sep = "\u0001")
W <- data.frame(lib = L$lib[!duplicated(key)], Term = L$Term[!duplicated(key)],
                stringsAsFactors = FALSE)
rownames(W) <- paste(W$lib, W$Term, sep = "\u0001")
for (tp in TPS) {
  s <- L[L$tp == tp, ]; k2 <- paste(s$lib, s$Term, sep = "\u0001")
  W[[paste0("padj_", tp)]] <- s$Padj[match(rownames(W), k2)]
  W[[paste0("k_", tp)]]    <- s$k   [match(rownames(W), k2)]
}
pcol <- paste0("padj_", TPS)
W$n_sig      <- rowSums(!is.na(W[, pcol]))
W$padj_worst <- apply(W[, pcol], 1, function(v) { v[is.na(v)] <- 1; max(v) })
W$padj_best  <- apply(W[, pcol], 1, function(v) min(v, na.rm = TRUE))
W <- W[order(-W$n_sig, W$lib, W$padj_worst), ]
write.csv(W, file.path(RES, "enr_wide.csv"), row.names = FALSE)
write.csv(W[W$n_sig >= 3, ], file.path(RES, "enr_core.csv"), row.names = FALSE)
say("\nterms significant in >=1 tp: %d   >=3: %d   all 6: %d",
    nrow(W), sum(W$n_sig >= 3), sum(W$n_sig == length(TPS)))

## =====================================================================
##  The direction split.
##
##  Only the four retained time points enter the classification, but
##  ALL SIX are collected into enr_dir_long.csv, so that the excluded
##  data are on record rather than merely described.
## =====================================================================
dlong <- list()
for (tp in TPS) for (dr in c("same", "oppo")) for (lb in LIBS) {
  d <- read1(paste0("dir", tp, dr), lb)
  if (is.null(d) || !nrow(d)) next
  d <- d[d$Padj < ALPHA, , drop = FALSE]
  if (!nrow(d)) next
  dlong[[length(dlong) + 1]] <-
    data.frame(lib = lb, tp = tp, dir = dr, Term = d$Term, Padj = d$Padj,
               k = d$Overlap_n, used_in_comparison = tp %in% TPS4,
               stringsAsFactors = FALSE)
}
DL <- do.call(rbind, dlong)
write.csv(DL, file.path(RES, "enr_dir_long.csv"), row.names = FALSE)
say("direction rows: %d (of which %d from the four compared time points)",
    nrow(DL), sum(DL$used_in_comparison))

C4 <- DL[DL$used_in_comparison, ]
k4 <- paste(C4$lib, C4$Term, sep = "\u0001")
U  <- unique(data.frame(lib = C4$lib, Term = C4$Term, key = k4,
                        stringsAsFactors = FALSE))
cnt <- function(dr) vapply(U$key, function(k)
         length(unique(C4$tp[k4 == k & C4$dir == dr])), integer(1))
U$n_same <- cnt("same"); U$n_oppo <- cnt("oppo")
NT <- length(TPS4)
U$cls <- ifelse(U$n_same == NT & U$n_oppo == 0,  "SAME_only",
         ifelse(U$n_oppo == NT & U$n_same == 0,  "OPPO_only",
         ifelse(U$n_same == NT & U$n_oppo == NT, "BOTH", "other")))
write.csv(U[, c("lib", "Term", "n_same", "n_oppo", "cls")],
          file.path(RES, "enr_dir_class.csv"), row.names = FALSE)
say("\ndirection classes (over %d time points):", NT); print(table(U$cls))
