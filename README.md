# A shared brain–skin transcriptional program under restraint stress

Code for the paper *A shared brain–skin transcriptional program under
restraint stress is enriched for psoriasis and atopic dermatitis genes*
(Y-h. Taguchi and T. Turki).

**Preprint:**
[doi:10.64898/2026.11.21.768350](https://doi.org/10.64898/2026.11.21.768350)
(bioRxiv, 28 November 2026). The preprint carries the earlier title,
*A novel product-tensor decomposition of two independent datasets can
reveal a shared brain–skin transcriptional program under restraint
stress*; the analysis is the same.

The analysis integrates two mouse studies that were done in different
laboratories and share **only the stressor and the gene list** — no
animals, no batch, no sequencing run:

| | accession | what |
|---|---|---|
| brain | [GSE292224](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292224) | ventral hippocampus, bulk RNA-seq, six times after restraint ([Waag et al. 2025](https://doi.org/10.1038/s41467-025-67825-y)) |
| brain | [GSE292231](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292231) | the same animals, bulk ATAC-seq, two of those times |
| skin | [GSE270713](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270713) | dorsal skin under restraint and MRSA infection ([Chan et al. 2025](https://doi.org/10.1126/sciimmunol.ads0519)) |

No new data were generated. Everything below runs from the public files.

## The idea in one equation

With `x` the brain array and `y` the skin array over the same `N` genes,

```
z[i,j,k,s,d] = x[i,j,k] * y[i,s,d]
```

pairs *every* brain sample `(j,k)` with *every* skin sample `(s,d)`, so no
sample correspondence has to be invented. A gene gets a large loading only
if it carries a contrast on **both** sides: the product is multiplicative,
so a strong response in one tissue and none in the other cancels. The
tensor is then decomposed by HOSVD, a component is chosen by sign
conditions on the sample modes, and genes are selected from its gene-mode
singular vector against a Gaussian null whose width is fitted from the
data.

The method is tensor-decomposition-based unsupervised feature extraction
(TD-UFE); see the Bioconductor packages
[TDbasedUFE](https://bioconductor.org/packages/TDbasedUFE) and
[TDbasedUFEadv](https://bioconductor.org/packages/TDbasedUFEadv).

## Running it

R ≥ 4.1 with `rTensor`, `data.table` and `jsonlite`; `curl`, `zcat`,
`gunzip` and `awk` on the path.

```r
install.packages(c("rTensor", "data.table", "jsonlite"))
```

On a workstation:

```sh
git clone https://github.com/tagtag/TDbasedUFE_Brain-Skin
cd TDbasedUFE_Brain-Skin
Rscript run_all.R
```

**On a cluster, do not submit this as one job.** The steps need
different resources, and on most systems a compute node cannot reach
the internet:

| step | needs |
|---|---|
| `01_download.R` | outbound HTTPS; little CPU |
| `02`, `03`, `05`, `06` | CPU and memory; no network |
| `04` (ATAC) | the memory peak; no network |
| `07_enrichment.R` | outbound HTTPS, *after* the gene lists exist |
| `08`, `09`, `09b`, `10` | neither |

The two network steps **bracket** the compute steps — Enrichr reads
the gene lists that `03` writes, so it cannot run first:

```sh
bash pbs/01_download.sh        # login node
bash pbs/submit_compute.sh     # qsub: 02_analysis, then 03_atac
bash pbs/04_enrichr.sh         # login node, once 02_analysis is done
bash pbs/submit_output.sh      # qsub: 05_output
```

**[`pbs/README.md`](pbs/README.md) has the full procedure** — what to
set, how to submit, how to watch, how to tell whether it worked, and
what the usual failures look like.

`pbs/site.conf` holds everything site-specific: queue name, `select=`
lines, walltimes, and how to put `Rscript` on the path. It is the only
file to edit.

Everything is **resumable**: steps 03 and 04 cache each run under
`results/cache/`, step 07 keeps every Enrichr response on disk and
never asks twice, and step 01 skips files already in `data/` — after
checking them, so a transfer that stopped halfway is detected and
fetched again rather than used. A job killed by walltime is restarted
by resubmitting that one job.

Budget roughly: a few minutes for the twelve product-tensor runs, ten
minutes or so for the ATAC aggregation (the GENCODE pass and
`foverlaps` are the memory peak), and **30–60 minutes for Enrichr** —
450 requests, deliberately rate-limited at one per second. That last
figure is why the network steps should not share a job with anything
that has a tight walltime.

## What each script does

| | |
|---|---|
| `R/00_setup.R` | paths, constants, and the method itself — normalisation, the product tensor, the sign conditions, the σ fit, the selection. Read this one first. |
| `R/01_download.R` | fetches GEO and GENCODE into `data/`. The only script that touches the network for input. |
| `R/02_prepare.R` | joins the count-matrix columns (animal keys such as `CRS3_v8`) to the GEO sample titles, which carry the design |
| `R/03_product_tensor.R` | the main analysis, twelve runs (2 cohorts × 6 times) → **Tables 1, 2** |
| `R/04_atac.R` | peak→gene aggregation and the six-mode tensor → **Table 4** |
| `R/05_overlap.R` | overlap within CRS3 and between cohorts → **Table 3** |
| `R/06_direction.R` | the concordant and discordant arms → **Table 5** |
| `R/07_enrichment.R` | Enrichr over 25 libraries fixed in advance |
| `R/08_tables.R` | LaTeX fragments and Supplementary Data 1 |
| `R/09_figures.R`, `R/09b_sigma_figure.R` | **Figures 1–5** |
| `R/10_verify.R` | **checks every published number** |
| `pbs/` | PBS Pro job scripts; `pbs/site.conf` is the only site-specific file |

Output goes to `results/`; `data/` and `results/` are not tracked.

## Verification

`R/10_verify.R` recomputes every value printed in the paper — gene
counts, concentrations, the fifteen pairwise overlaps, the replication
ratios, the direction-split classes — from the files the pipeline wrote,
compares them with `inst/expected_values.csv`, prints one line per check
and exits non-zero on any mismatch.

```
n_genes                  14685        14685  ok
CRS3_3h_n                 1167         1167  ok
repl_0min_ratio           1.01         1.01  ok
cls_SAME_only               74           74  ok
...
All checks pass: this pipeline reproduces the paper.
```

If a check fails, the code is wrong or the input has changed. Do not
trust the output until it passes.

A non-zero `tol` on a **count** in `inst/expected_values.csv` is not
slack. σ is fixed by a numerical search over a step function, so a
difference in the gene-mode vector far below printing precision — a
different BLAS, say — moves it by a few parts per million, and genes
whose BH-adjusted *P* lies within about 1e-5 of the 0.01 threshold
cross it. On the machine this was last run on, eleven of the twelve
runs match the paper exactly and 1 h 30 returns 1196 genes rather than
1194, the two extra genes having adjusted *P* of 0.009995 and 0.009999.
Those two propagate into four overlaps and three enrichment counts.
`inst/sessionInfo.txt` records the R and BLAS versions the published
numbers came from. Everything that is not a count — σ, the
concentrations, the component indices, the replication ratios — is
checked at full precision.

## Choices that are easy to get wrong

These are decisions the results depend on, recorded here so that they
are not rediscovered by accident.

**No centring.** Counts are `log2(x+1)` and each *sample* is scaled to
unit norm. Genes are never scaled and the data are never centred.
Centring destroys the non-negativity of the product tensor, after which
a product of two negative deviations cannot be distinguished from a
product of two positive ones, no component satisfies the sign conditions
and nothing is selected. `03_product_tensor.R` runs this as a control.

**Y-linked genes and `Xist` are removed.** Every skin animal is male, so
`Ddx3y`, `Eif2s3y`, `Uty` and `Kdm5d` carry no cutaneous contrast and
cannot support a brain–skin coupling — yet before removal they occupy
four of the top seven positions at 45 min. `Xist` is removed with them
for the same reason; it is absent from the common set, so 14,689 common
genes become 14,685.

**Replicate pairs are formed within sex.** The replicate mode pairs
control `k` with treated `k`; a pair that straddles the sexes breaks the
uniform-sign condition on that mode.

**The σ fit is in two stages, and every constant in it is part of the
specification.** The objective — the spread of the P-value histogram
over `P > 0.01` — is built from integer bin counts, so it is a step
function, and on a fine scale it carries a great many shallow local
minima. The fit scans a logarithmic grid of 200 widths, takes the
global minimum, walks back to the local maximum on its left, and runs
`optimize()` on that bracket with its default tolerance. The grid
spacing and that coarse tolerance are what smooth over the micro-structure.
All three variants were run against the twelve published results:

| | runs reproduced exactly |
|---|---|
| 200-point grid, default `optimize()` tolerance | **11 of 12** |
| same grid, `tol = 1e-12` | 5 of 12 |
| 4001-point grid, global minimum | 0 of 12 |

So nothing here should be "tightened". Refining the search does not
find a better answer; it finds a different one.

**The rank boundary is excluded.** At 5 h 30 the maximum of `|G|` sits
at the truncation boundary ℓ₁ = 20. A full-rank decomposition shows the
true maxima at ℓ₁ = 23 and 21, so the boundary value is an artefact of
where the gene mode was cut; the largest interior component is used
instead. Both runs are kept in Supplementary Data 1. In the six-mode ATAC run the
boundary is excluded from the outset instead.

**Two time points are excluded from the direction comparison, in
advance.** At 45 min and 24 h the two arms are far from equal in size:
21% and 19% of the selected genes are same-direction, against 49–61% at
the other four. The opposite-direction arm then returns 7.0 and 11.4
times as many significant terms as the same-direction arm, where at the
four retained time points that ratio stays within 1.2. Requiring a term
to be significant at every time point of one arm would empty the
`SAME_only` class through set size rather than biology. The rule is
fixed in `06_direction.R`, before the comparison is made; the
enrichment for those two time points is run in full and every row is
published in Supplementary Data 1 (S2), flagged as not entering the
comparison. `08_tables.R` refuses to write the supplement if S2 is
missing a time point.

**Enrichment libraries are fixed before looking.** The 25 in
`inst/enrichr_libraries.txt` were chosen in advance. Libraries built
automatically from submitted gene lists (Rummagene, RummaGEO, HDSigDB,
Enrichr_Submissions, Enrichr_Users_Contributed, PerturbAtlas) are
excluded because they rank highly for any input. Up/down pairs are
always included together. Adjusted *P* and overlap size are compared
only *within* a library — `enr_libstats.csv` records the three numbers
that make them incomparable between libraries.

**A permutation test cannot work here.** The columns of the mode-1
unfolding are the elementwise products of brain and skin samples;
reassigning samples between conditions permutes those columns without
changing the column set, so the gene-mode basis is invariant. What the
grouping selects is *which* basis vector is used, not what the basis is.
Validation has to come from independent data, which is what the CRS4
cohort and the ATAC layer are for.

## Citing

Until the peer-reviewed version appears, please cite the preprint:

> Taguchi Y-h, Turki T. A novel product-tensor decomposition of two
> independent datasets can reveal a shared brain–skin transcriptional
> program under restraint stress. bioRxiv (2026).
> doi:[10.64898/2026.11.21.768350](https://doi.org/10.64898/2026.11.21.768350)

Please also cite the two source studies whose data this analysis
reuses ([Waag et al. 2025](https://doi.org/10.1038/s41467-025-67825-y);
[Chan et al. 2025](https://doi.org/10.1126/sciimmunol.ads0519)).

## Licence

MIT — see `LICENSE`. The data belong to their depositors and are subject
to the terms of the GEO series above.
