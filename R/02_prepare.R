## =====================================================================
##  02_prepare.R -- the brain sample map
##
##  The columns of the count matrix are animal keys only, e.g. CRS3_v8.
##  The experimental design lives in the GEO sample titles, e.g.
##  Handling_0min_CRS3_v8. This script joins the two and writes
##  data/brain_sample_map.csv, which every later script reads.
## =====================================================================

source("R/00_setup.R")

ti <- readLines(file.path(DATA, "titles.txt"))
ti <- trimws(ti); ti <- ti[nzchar(ti)]
say("titles: %d", length(ti))

key  <- sub("^.*_(CRS[0-9]+_v[0-9]+)$", "\\1", ti)
hist <- sub("^([^_]+)_.*$",             "\\1", ti)
tp   <- sub("^[^_]+_([^_]+)_CRS.*$",    "\\1", ti)
coh  <- sub("^.*_(CRS[0-9]+)_v[0-9]+$", "\\1", ti)
map  <- data.frame(key = key, title = ti, hist = hist, tp = tp,
                   cohort = coh, stringsAsFactors = FALSE)

if (length(unique(map$key)) != nrow(map))
  stop("animal keys are not unique; check titles.txt")

say("\nhistory levels:");   print(table(map$hist))
say("timepoint levels:");   print(table(map$tp))
say("cohort levels:");      print(table(map$cohort))

hd   <- scan(file.path(DATA, "bulkRNA_GeneCounts.csv"), what = "",
             nlines = 1, sep = "\t", quiet = TRUE)
cols <- hd[-1]
say("\ncount columns: %d   matched to titles: %d", length(cols),
    sum(cols %in% map$key))
if (sum(cols %in% map$key) < length(cols))
  stop("some count columns have no title; the map would be incomplete")

m <- map[match(cols, map$key), ]
say("\n=== history x timepoint x cohort ===")
print(ftable(table(m$hist, m$tp, m$cohort)))

write.csv(data.frame(column = cols, m[, c("title", "hist", "tp", "cohort")]),
          file.path(DATA, "brain_sample_map.csv"), row.names = FALSE)
say("\nwrote %s", file.path(DATA, "brain_sample_map.csv"))

## ---- a look at the gene sets, for the record ------------------------
B <- read_brain(); X <- read_skin()
g  <- intersect(rownames(B), rownames(X))
yg <- intersect(YGEN, rownames(B))
say("\nbrain %d x %d   skin %d x 6", nrow(B), ncol(B) - 1, nrow(X))
say("common genes: %d", length(g))
say("after removing %s and Xist: %d",
    paste(yg, collapse = "/"), length(setdiff(g, c(yg, "Xist"))))

## Why the sex genes go: every skin animal is male, so these genes have
## no cutaneous contrast and cannot carry a brain-skin coupling.
if ("Ddx3y" %in% rownames(X))
  say("Ddx3y across the six skin samples: %.0f .. %.0f (all male)",
      min(X["Ddx3y", ]), max(X["Ddx3y", ]))

write.csv(data.frame(
  n_brain_genes = nrow(B), n_skin_genes = nrow(X),
  n_common_genes_raw = length(g),
  n_genes = length(setdiff(g, c(yg, "Xist")))),
  file.path(RES, "gene_counts.csv"), row.names = FALSE)
