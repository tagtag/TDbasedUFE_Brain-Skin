## =====================================================================
##  01_download.R -- fetch every input from its public source
##
##  Nothing else in this repository downloads anything. If a URL has
##  moved, fix it here; the rest of the pipeline only reads data/.
##
##  Every file is VERIFIED after it arrives: a .gz must pass `gzip -t`
##  and a .zip must pass `unzip -t`. A truncated transfer therefore
##  fails here rather than three scripts later. Transfers resume
##  (`curl -C -`) and are retried; a file already in data/ is re-checked
##  and re-fetched if it is damaged.
## =====================================================================

source("R/00_setup.R")

options(timeout = 3600)          # the GENCODE GTF is slow; 60 s is not enough

GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/series"

FILES <- list(
  ## brain, bulk RNA-seq -- Waag et al., Nat Commun 2025;16:11569
  ## GEO supplies this as a ZIP (18.7 Mb). The file inside carries a
  ## .csv extension but is TAB separated; 02_prepare.R reads it with
  ## sep = "\t".
  brain_rna = list(
    url  = file.path(GEO, "GSE292nnn/GSE292224/suppl",
                     "GSE292224_bulkRNA_GeneCounts.csv.zip"),
    dest = file.path(DATA, "GSE292224_bulkRNA_GeneCounts.csv.zip")),

  ## brain, bulk ATAC-seq -- same study, same animals
  brain_atac = list(
    url  = file.path(GEO, "GSE292nnn/GSE292231/suppl",
                     "GSE292231_bulkATAC_peakCounts.csv.gz"),
    dest = file.path(DATA, "GSE292231_bulkATAC_peakCounts.csv.gz")),

  ## skin -- Chan et al., Sci Immunol 2025;10:eads0519
  skin_rna = list(
    url  = file.path(GEO, "GSE270nnn/GSE270713/suppl",
            "GSE270713_Partek_Marcus_SA_RT_WT_vs_ADX_Normalization_Normalized_counts.tab.gz"),
    dest = file.path(DATA,
            "GSE270713_Partek_Marcus_SA_RT_WT_vs_ADX_Normalization_Normalized_counts.tab.gz")),

  ## the annotation used for the RNA quantification
  gencode = list(
    url  = paste0("https://ftp.ebi.ac.uk/pub/databases/gencode/",
                  "Gencode_mouse/release_M17/gencode.vM17.annotation.gtf.gz"),
    dest = file.path(DATA, "gencode.vM17.annotation.gtf.gz")),

  ## the series metadata: the sample titles carry the design
  soft = list(
    url  = file.path(GEO, "GSE292nnn/GSE292224/soft",
                     "GSE292224_family.soft.gz"),
    dest = file.path(DATA, "GSE292224_family.soft.gz"))
)

## =====================================================================
##  Verification
##
##  file.size > 0 is not enough: the ATAC transfer has been seen to stop
##  at 17 MB of 26 MB and leave a plausible-looking file behind. A
##  gzip/zip member table cannot be read from a truncated archive, so
##  the archive's own integrity check is the test.
## =====================================================================
intact <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(FALSE)
  rc <- if (grepl("\\.gz$", path))
          system2("gzip",  c("-t", shQuote(path)), stdout = NULL, stderr = NULL)
        else if (grepl("\\.zip$", path))
          system2("unzip", c("-t", "-qq", shQuote(path)), stdout = NULL, stderr = NULL)
        else 0L
  identical(as.integer(rc), 0L)
}

TRIES <- 4

get1 <- function(f) {
  if (intact(f$dest)) {
    say("have   %-55s %6.1f MB  ok", basename(f$dest), file.size(f$dest) / 1e6)
    return(invisible(TRUE))
  }
  if (file.exists(f$dest))
    say("DAMAGED %s (%.1f MB) -- fetching again",
        basename(f$dest), file.size(f$dest) / 1e6)

  for (k in seq_len(TRIES)) {
    say("get    %-55s attempt %d/%d", basename(f$dest), k, TRIES)
    ## -C - resumes a partial file; from the second attempt on, start
    ## over, because a file damaged in its middle cannot be repaired by
    ## appending to it.
    if (k > 1) unlink(f$dest)
    rc <- system2("curl",
      c("-fL", "-sS", "--retry", "5", "--retry-delay", "5",
        "--connect-timeout", "60", "--max-time", "3600",
        if (k == 1) "-C" else NULL, if (k == 1) "-" else NULL,
        "-o", shQuote(f$dest), shQuote(f$url)))
    if (identical(as.integer(rc), 0L) && intact(f$dest)) {
      say("       %-55s %6.1f MB  ok", basename(f$dest), file.size(f$dest) / 1e6)
      return(invisible(TRUE))
    }
    say("       curl exit %s, integrity %s", rc, intact(f$dest))
    Sys.sleep(5)
  }
  unlink(f$dest)
  say("  >> could not get this file. Download it by hand and put it at")
  say("  >> %s", f$dest)
  say("  >> %s", f$url)
  invisible(FALSE)
}

res <- vapply(FILES, get1, logical(1))

## =====================================================================
##  Unpack the brain matrix
##
##  The ZIP holds one CSV. Its name inside the archive is not relied on:
##  whatever CSV comes out is moved to data/bulkRNA_GeneCounts.csv,
##  which is the name every later script uses.
## =====================================================================
CSV <- file.path(DATA, "bulkRNA_GeneCounts.csv")
if (res[["brain_rna"]] && !file.exists(CSV)) {
  zp <- FILES$brain_rna$dest
  say("unzip  %s", basename(zp))
  before <- list.files(DATA, pattern = "\\.csv$", full.names = TRUE)
  system2("unzip", c("-o", "-j", shQuote(zp), "-d", shQuote(DATA)),
          stdout = NULL, stderr = NULL)
  after <- list.files(DATA, pattern = "\\.csv$", full.names = TRUE)
  if (!file.exists(CSV)) {
    cand <- setdiff(after, before)
    cand <- cand[grepl("GeneCounts", basename(cand), ignore.case = TRUE)]
    if (length(cand) == 1) {
      file.rename(cand, CSV)
      say("       %s -> %s", basename(cand), basename(CSV))
    } else {
      say("  >> the archive did not yield one GeneCounts CSV:")
      print(setdiff(after, before))
      res[["brain_rna"]] <- FALSE
    }
  }
}
if (file.exists(CSV)) {
  ## a header plus 50k-ish rows; a short file means the unzip was partial
  nl <- as.integer(sub("^\\s*([0-9]+).*", "\\1",
                       system2("wc", c("-l", shQuote(CSV)), stdout = TRUE)))
  say("       bulkRNA_GeneCounts.csv: %d lines", nl)
  if (is.na(nl) || nl < 1000) { say("  >> too few lines"); res[["brain_rna"]] <- FALSE }
}

## =====================================================================
##  The sample titles
##
##  Not in the supplementary matrix: they come from the series metadata
##  and carry the design (Handling_0min_CRS3_v8).
## =====================================================================
tt <- file.path(DATA, "titles.txt")
if (res[["soft"]] && (!file.exists(tt) || length(readLines(tt)) < 100)) {
  say("read   titles.txt (from the GSE292224 SOFT file)")
  ti <- system(paste("zcat", shQuote(FILES$soft$dest), "| grep '^!Sample_title'"),
               intern = TRUE)
  ti <- trimws(sub("^!Sample_title\\s*=\\s*", "", ti))
  writeLines(ti, tt)
  say("       %d sample titles", length(ti))
}
if (!file.exists(tt) || length(readLines(tt)) < 100) res[["soft"]] <- FALSE

say("")
if (all(res)) {
  say("all inputs present and intact in %s/", DATA)
} else {
  stop("missing or damaged input(s): ", paste(names(res)[!res], collapse = ", "),
       "\nGEO supplementary file names change occasionally. Open",
       "\n  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292224",
       "\nand correct the URL in R/01_download.R.")
}
