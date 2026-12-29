# Export one cohort as a CELLxGENE .h5ad (schema 7.1): raw counts in raw.X, log-normalised X,
# Ensembl IDs valid in CELLxGENE's gene reference, UMAP, pseudonymised donors, SACT columns
# (score, high/low, and SACT_celltype = cell type + SACT status) and
# the ontology terms set in cohorts.yml (cellxgene: block). The file is validated at the end.
# Usage: Rscript scripts/05_export_h5ad.R <cohort> <python>
#   python = interpreter with cellxgene-schema, anndata and scanpy, e.g.
#   conda create -n cellxgene python=3.11 && pip install cellxgene-schema scanpy
source("R/sact.R")
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
cfg <- load_config()
args <- commandArgs(TRUE); nm <- args[1]; py <- if (length(args) > 1) args[2] else "python3"
co <- cfg$cohorts[[nm]]; cx <- co$cellxgene
if (is.null(cx)) stop("Add a cellxgene: block to cohort '", nm, "' in config/cohorts.yml (see example)")
ref <- system2(py, c("-c", shQuote("import cellxgene_schema, os; print(os.path.join(os.path.dirname(cellxgene_schema.__file__), 'gencode_files', 'genes_homo_sapiens.csv.gz'))")), stdout = TRUE)
if (!file.exists(ref)) stop("cellxgene-schema not found for ", py)

emb <- co[["embedding"]] %||% "umap"
s <- load_display(co)   # display_rds + embedding_file if set, as in the viewer
cells <- fread(sprintf("results/cells_%s.csv.gz", nm))
cut <- fread("results/cutoffs.csv")[cohort == nm, cutoff]
m <- s@meta.data

# Genes: symbol -> Ensembl ID. Unmapped symbols (incl. CAR transgenes) are dropped.
counts <- LayerData(s, assay = "RNA", layer = "counts")
ids <- if (!is.null(co$features_tsv)) {
  f <- fread(co$features_tsv, header = FALSE); setNames(sub("\\..*", "", f$V1), make.unique(f$V2))[rownames(counts)]
} else gencode_ids(rownames(counts), ref)
ok <- !is.na(ids) & ids %in% fread(ref, header = FALSE, select = 1)$V1
cat(sprintf("Genes kept: %d of %d, %.1f%% of counts\n", sum(ok), length(ok), 100 * sum(counts[ok, ]) / sum(counts)))
cat("SACT genes not exported:", setdiff(load_signature(cfg), names(ids)[ok]), "(absent from the object or unmapped)\n")
counts <- counts[ok, ]

# Donors: replace study IDs with D01, D02, ... The key stays local, never in the export or the repo.
# keep_donor_ids: true keeps the study IDs, e.g. to match a dataset already public under those IDs.
donors <- sort(unique(as.character(m[[co$donor]])))
if (isTRUE(co[["keep_donor_ids"]])) {
  key <- setNames(donors, donors)
} else {
  key <- setNames(sprintf("D%02d", seq_along(donors)), donors)
  fwrite(data.table(study_id = names(key), export_id = key), sprintf("results/donor_key_%s.csv", nm))  # git-ignored
}

obs <- data.table(
  cell = colnames(s),
  donor_id = key[as.character(m[[co$donor]])],
  timepoint = as.character(m[[co$timepoint]]),
  author_cell_type = as.character(m[[co$celltype]]),
  SACT_score = cells$score[match(colnames(s), cells$cell)])
obs[, SACT_high := fifelse(is.na(SACT_score), "not scored", fifelse(SACT_score > cut, "SACT-high", "SACT-low"))]
# One column holding both, so a single colouring shows cell type and SACT status (scored cells only)
obs[, SACT_celltype := fifelse(SACT_high == "not scored", author_cell_type,
                               paste(author_cell_type, SACT_high, sep = " \u00b7 "))]
for (v in co$extra_meta) obs[[v]] <- as.character(m[[v]])
# Each term is a constant, or {by: <metadata column>, map: {value: term}} to vary it (e.g. by timepoint)
for (f in setdiff(names(cx), c("cell_type_map", "organism_ontology_term_id"))) {
  v <- cx[[f]]
  obs[[f]] <- if (is.list(v)) unlist(v$map)[as.character(m[[v$by]])] else v
  if (anyNA(obs[[f]])) stop(f, ": no term for some values of ", v$by)
}
ct <- unlist(cx$cell_type_map)[obs$author_cell_type]
obs$cell_type_ontology_term_id <- ifelse(is.na(ct), "unknown", ct)    # labels without a CL term -> "unknown"
cat("Cells with cell type 'unknown':", sum(is.na(ct)), "\n")

dir <- file.path(tempdir(), nm); dir.create(dir, FALSE)
invisible(writeMM(counts, file.path(dir, "counts.mtx")))
fwrite(obs, file.path(dir, "obs.csv"))
fwrite(data.table(gene_id = unname(ids[rownames(counts)]), gene_symbol = rownames(counts)), file.path(dir, "var.csv"))
fwrite(as.data.table(Embeddings(s, emb)), file.path(dir, "umap.csv"))
writeLines(jsonlite::toJSON(list(title = sprintf("SACT signature v%s - %s", cfg$signature_version, nm),
                                 organism_ontology_term_id = cx$organism_ontology_term_id %||% "NCBITaxon:9606"),
                            auto_unbox = TRUE), file.path(dir, "uns.json"))

out <- sprintf("results/%s_SACT.h5ad", nm)
if (system2(py, c("python/assemble_h5ad.py", dir, out)) != 0) stop("assemble_h5ad.py failed")
unlink(dir, recursive = TRUE)

cat("Validating with cellxgene-schema ...\n")
cxs <- file.path(dirname(py), "cellxgene-schema")
st <- system2(if (file.exists(cxs)) cxs else "cellxgene-schema", c("validate", out))
cat(if (st == 0) "VALID: ready to send to the CELLxGENE curators\n" else "NOT VALID: fix the errors above\n")
