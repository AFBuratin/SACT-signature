# Build a ShinyCell viewer for one cohort, with the SACT score and SACT-high call on every cell.
# Run 01 and 02 first. The app folder holds expression data: keep it off GitHub and host it
# behind a login (e.g. an institutional Shiny server).
# Usage: Rscript scripts/04_shinycell.R <cohort> [out_dir]
# Install once: remotes::install_github("SGDDNB/ShinyCell")
# Optional in cohorts.yml: display_rds (a larger object to show, e.g. all T cells; cells not scored
# show as "not scored") and embedding_file (saved 2D coordinates, cells x 2, to use as the UMAP).
source("R/sact.R")
suppressPackageStartupMessages({ library(Seurat); library(ShinyCell) })
cfg <- load_config()
args <- commandArgs(TRUE); nm <- args[1]; out <- if (length(args) > 1) args[2] else file.path("shiny", nm)
co <- cfg$cohorts[[nm]]; if (is.null(co$rds)) stop("ShinyCell needs a Seurat object (rds) cohort")

s <- load_display(co)
for (r in setdiff(Reductions(s), "umap")) s[[r]] <- NULL   # ShinyCell offers every 2D reduction; show the UMAP only
cells <- fread(sprintf("results/cells_%s.csv.gz", nm))
cut <- fread("results/cutoffs.csv")[cohort == nm, cutoff]
s$SACT_score <- NA_real_; s$SACT_score[cells$cell] <- cells$score   # NA = not scored (other cell types, pre-infusion)
s$SACT_high  <- factor(ifelse(is.na(s$SACT_score), "not scored", ifelse(s$SACT_score > cut, "SACT-high", "SACT-low")),
                      c("SACT-high", "SACT-low", "not scored"))

dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
meta <- c(co$viewer_celltype, co$celltype, co$timepoint, co$donor, "SACT_score", "SACT_high", co$extra_meta)
conf <- createConfig(s, meta.to.include = intersect(meta, colnames(s@meta.data)))
conf <- modColours(conf, "SACT_high", c("#D7301F", "#8C8C8C", "#E6E6E6"))   # high, low, not scored
conf <- modDefault(conf, "SACT_high", co$celltype)
makeShinyApp(s, conf, gene.mapping = TRUE, gex.assay = "RNA", gex.slot = "data",
             shiny.title = sprintf("SACT signature v%s - %s", cfg$signature_version, nm), shiny.dir = out)
# Second app beside it: colour by one variable, names of another on the map
dir.create(file.path(out, "explore"), showWarnings = FALSE)
file.copy("viewer/app.R", file.path(out, "explore", "app.R"), overwrite = TRUE)
cat("Explorer written to ", file.path(out, "explore"), "\n", sep = "")
cat("App written to ", out, " - preview with shiny::runApp('", out, "')\n", sep = "")
