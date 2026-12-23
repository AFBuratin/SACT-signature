# Export one cohort as a CELLxGENE-style .h5ad: raw counts, Ensembl gene IDs, UMAP,
# pseudonymised donors, SACT columns and the ontology terms set in cohorts.yml (cellxgene: block).
# Then validate with `cellxgene-schema validate <file>` before contacting the curators.
# Usage: Rscript scripts/05_export_h5ad.R <cohort> [python]
#   python = interpreter with anndata + scanpy (default: python3)
source("R/sact.R")
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
cfg <- load_config()
args <- commandArgs(TRUE); nm <- args[1]; py <- if (length(args) > 1) args[2] else "python3"
co <- cfg$cohorts[[nm]]; cx <- co$cellxgene
if (is.null(cx)) stop("Add a cellxgene: block to cohort '", nm, "' in config/cohorts.yml (see example)")

emb <- if (is.null(co$embedding)) "umap" else co$embedding
s <- readRDS(co$rds)
if (!emb %in% Reductions(s)) stop("No '", emb, "' embedding in this object; set embedding: in cohorts.yml or run RunUMAP first")
cells <- fread(sprintf("results/cells_%s.csv.gz", nm))
cut <- fread("results/cutoffs.csv")[cohort == nm, cutoff]
m <- s@meta.data

# Genes: symbol -> Ensembl ID. Unmapped symbols (incl. CAR transgenes) are dropped.
counts <- LayerData(s, assay = "RNA", layer = "counts")
ids <- if (!is.null(co$features_tsv)) {
  f <- fread(co$features_tsv, header = FALSE); setNames(f$V1, make.unique(f$V2))[rownames(counts)]
} else ensembl_ids(rownames(counts))
ok <- !is.na(ids)
cat(sprintf("Genes kept: %d of %d, %.1f%% of counts\n", sum(ok), length(ok), 100 * sum(counts[ok, ]) / sum(counts)))
cat("SACT genes not exported:", setdiff(load_signature(cfg), names(ids)[ok]), "(absent from the object or unmapped)\n")
counts <- counts[ok, ]

# Donors: replace study IDs with D01, D02, ... The key stays local, never in the export or the repo.
donors <- sort(unique(as.character(m[[co$donor]])))
key <- setNames(sprintf("D%02d", seq_along(donors)), donors)
fwrite(data.table(study_id = names(key), export_id = key), sprintf("results/donor_key_%s.csv", nm))  # git-ignored

obs <- data.table(
  cell = colnames(s),
  donor_id = key[as.character(m[[co$donor]])],
  timepoint = as.character(m[[co$timepoint]]),
  author_cell_type = as.character(m[[co$celltype]]),
  SACT_score = cells$score[match(colnames(s), cells$cell)])
obs[, SACT_high := fifelse(is.na(SACT_score), NA_character_, fifelse(SACT_score > cut, "SACT-high", "SACT-low"))]
for (v in co$extra_meta) obs[[v]] <- as.character(m[[v]])
for (f in setdiff(names(cx), "cell_type_map")) obs[[f]] <- cx[[f]]          # constant ontology terms
if (!is.null(cx$cell_type_map)) obs$cell_type_ontology_term_id <- unlist(cx$cell_type_map)[obs$author_cell_type]

dir <- file.path(tempdir(), nm); dir.create(dir, FALSE)
invisible(writeMM(counts, file.path(dir, "counts.mtx")))
fwrite(obs, file.path(dir, "obs.csv"))
fwrite(data.table(gene_id = unname(ids[rownames(counts)]), gene_symbol = rownames(counts)), file.path(dir, "var.csv"))
fwrite(as.data.table(Embeddings(s, emb)), file.path(dir, "umap.csv"))

out <- sprintf("results/%s_SACT.h5ad", nm)
st <- system2(py, c("python/assemble_h5ad.py", dir, out,
                    shQuote(sprintf("SACT signature v%s - %s", cfg$signature_version, nm))))
if (st != 0) stop("assemble_h5ad.py failed")
unlink(dir, recursive = TRUE)
