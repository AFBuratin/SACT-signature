# SACTscore: find SACT cells in your own single-cell data

Scores the 36-gene SACT signature in every cell, calls SACT-high cells, and tests which clusters are
enriched for them. Every result is checked against expression-matched random gene sets and, with
samples, against other cells of the same samples, so whole-sample shifts are not mistaken for a SACT state.

## Install

```r
install.packages("BiocManager"); BiocManager::install("AUCell")
remotes::install_github("AFBuratin/SACT-signature", subdir = "SACTscore")
```

## Use it in R

```r
library(SACTscore)
res <- sact_score(seurat_obj,
                  reference = "cell_type", reference_values = "CD8+ Cytotoxic",   # defines the cut-off
                  cluster = "seurat_clusters",
                  sample = paste(seurat_obj$donor, seurat_obj$timepoint))
res                              # cut-off, per-sample and per-cluster tables
res$clusters                     # the full cluster table
sact_plot(res, "clusters")       # % SACT-high per cluster, with the random-gene-set range
sact_plot(res, "map")            # SACT-high cells on the UMAP
seurat_obj <- sact_to_seurat(seurat_obj, res)   # adds SACT_score, SACT_high, SACT_score_corrected
```

Input: a Seurat object, a SingleCellExperiment, a genes x cells matrix, or `read_h5ad("file.h5ad")`.
Gene symbols as gene names. Counts or log-normalised values give the same score (genes are ranked
within each cell).

## Or point and click

```r
SACTscore::run_app()             # opens in your browser; your data stay on your computer
```

Upload an .rds (Seurat / SingleCellExperiment) or .h5ad, pick the reference cells, clusters and
samples, press Score. Tabs show the cluster and sample tables, the map, the score per cluster, and
downloads (per-cell CSV, tables, all plots as PDF).

## Python / scanpy

`python/sactscore.py` in this repository is the same method for AnnData:

```python
import sactscore
res = sactscore.score(adata, reference=("cell_type", ["CD8+ Cytotoxic"]),
                      cluster="leiden", sample=["donor", "timepoint"])
res["clusters"]
```

## The method

| Step | What happens |
|---|---|
| Score | AUCell: genes ranked within each cell, area under the recovery curve of the 36 genes in the top 5% (as in the manuscript) |
| SACT-high | score above the 75th percentile of the **reference cells** (the manuscript used post-infusion CD8+ cytotoxic T cells) |
| Enrichment | one-sided Fisher test, cluster vs all other cells, Benjamini-Hochberg across clusters (`q_enriched`) |
| Specificity | the same analysis with 100 random gene sets matched to the signature on mean expression; `p_specific` = share of random sets with at least the SACT value |
| Within samples | one-sided Cochran-Mantel-Haenszel test, cluster vs other cells **of the same samples** (`p_within_sample`) |

`call` combines them:

- **SACT-enriched**: enriched (q < 0.05), specific (p_specific < 0.05) and, with samples, enriched within samples (p_within_sample < 0.05).
- **Enriched, but random genes too**: random gene sets of the same expression level are as high. Usually depth or library complexity.
- **Enriched, but driven by sample**: the cluster is high only because its samples are high overall (batch, chemistry, a global state).
- **Not enriched**.

## Things to keep in mind

- SACT-high is defined **within a dataset**. Compare SACT-high fractions within your data, not absolute scores between datasets or technologies.
- Several SACT genes are ribosomal, translation-related or very abundant (EEF1A1, FAU, MALAT1, TXNIP, HLA-C), so the score is sensitive to depth and chemistry. Read `random_pct_high` and `p_within_sample` before calling a cluster SACT.
- AUCell breaks tied ranks at random: about 5% of borderline cells change with the seed. Group-level results are stable (R and Python agree within about 1 percentage point).
- Memory: cells are scored in blocks of 2,000. Speed is about 1.5 min (R) or 40 s (Python) per 40,000 cells with 100 random gene sets.

## Hosting the app

The app folder is `inst/app`. To put it on shinyapps.io: `rsconnect::deployApp(system.file("app", package = "SACTscore"))`
after installing the package from GitHub. Uploaded files are then processed on that server: say so
to users, and prefer `run_app()` locally for patient data.
