# Shared functions. Source from the repo root: source("R/sact.R")
suppressPackageStartupMessages({ library(yaml); library(data.table) })

load_config <- function() {
  cfg <- read_yaml("config/config.yml")
  if (!file.exists("config/cohorts.yml")) stop("Copy config/cohorts.example.yml to config/cohorts.yml and fill in paths.")
  cfg$cohorts <- read_yaml("config/cohorts.yml")$cohorts
  cfg
}

load_signature <- function(cfg) read.csv(cfg$signature)$gene

# Per-cell SACT score on a log-normalised genes x cells matrix.
# Both methods rank genes within each cell, so a cell's score does not depend on the other cells.
score_sact <- function(mat, genes, method = c("aucell", "ucell")) {
  method <- match.arg(method)
  genes <- intersect(genes, rownames(mat))
  if (method == "aucell") {
    rk <- AUCell::AUCell_buildRankings(mat, plotStats = FALSE, verbose = FALSE)
    AUCell::getAUC(AUCell::AUCell_calcAUC(list(SACT = genes), rk, verbose = FALSE))["SACT", ]
  } else {
    UCell::ScoreSignatures_UCell(mat, features = list(SACT = genes))[, "SACT_UCell"]
  }
}

# Cell table for one cohort: cell, donor, timepoint, score. Only kept cell types and post-infusion timepoints.
score_cohort <- function(co, genes, method) {
  if (!is.null(co$csv)) {
    a <- fread(co$csv)
    a <- a[get(co$celltype) %in% co$keep_celltypes & get(co$timepoint) %in% co$post_infusion]
    return(data.table(cell = if ("cell" %in% names(a)) a$cell else seq_len(nrow(a)),
                      donor = a[[co$donor]], timepoint = a[[co$timepoint]], score = a[[co$score]]))
  }
  s <- readRDS(co$rds)
  m <- s@meta.data
  keep <- rownames(m)[m[[co$celltype]] %in% co$keep_celltypes & m[[co$timepoint]] %in% co$post_infusion]
  mat <- SeuratObject::LayerData(s, assay = "RNA", layer = "data")[, keep]
  rm(s); invisible(gc())
  sc <- score_sact(mat, genes, method)
  data.table(cell = keep, donor = as.character(m[keep, co$donor]),
             timepoint = as.character(m[keep, co$timepoint]), score = unname(sc[keep]))
}

# Object shown in the viewer and exported: display_rds if set (e.g. all T cells), else rds.
# embedding_file (saved cells x 2 coordinates) is attached as the "umap" reduction.
load_display <- function(co) {
  s <- readRDS(co$display_rds %||% co$rds)
  if (!is.null(co$embedding_file)) {
    em <- readRDS(co$embedding_file)[colnames(s), 1:2]; colnames(em) <- c("UMAP_1", "UMAP_2")
    s[["umap"]] <- SeuratObject::CreateDimReducObject(em, key = "UMAP_", assay = "RNA")
  }
  emb <- co[["embedding"]] %||% "umap"
  if (!emb %in% SeuratObject::Reductions(s)) stop("No '", emb, "' embedding: set embedding_file in cohorts.yml or run RunUMAP first")
  s
}

# Patient-level summary: per donor x timepoint, mean score and % of cells above the cohort cut-off.
patient_level <- function(cells, cutoff, min_cells) {
  cells[, .(n = .N, mean_score = mean(score), pct_high = 100 * mean(score > cutoff)),
        by = .(donor, timepoint)][n >= min_cells]
}

auc_of <- function(x, y) { r <- rank(x); (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)) }

# Gene symbol -> Ensembl ID on primary chromosomes (alt-haplotype copies of HLA, B2M etc. would
# otherwise make them look ambiguous). Ensembl's own unique names first, org.Hs.eg.db as fallback;
# when two symbols land on one ID, the symbol matching Ensembl's name wins. Unmapped = NA.
# Fallback used by gencode_ids(); not current enough for CELLxGENE on its own (Ensembl 86).
ensembl_ids <- function(symbols) {
  gt <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, columns = c("gene_id", "gene_name"),
                         filter = AnnotationFilter::SeqNameFilter(c(1:22, "X", "Y", "MT")), return.type = "data.frame")
  n <- table(gt$gene_name); u <- gt[gt$gene_name %in% names(n)[n == 1], ]
  id <- setNames(u$gene_id, u$gene_name)[symbols]
  o <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, symbols, "ENSEMBL", "SYMBOL", multiVals = "first"))
  o[!o %in% gt$gene_id] <- NA
  id[is.na(id)] <- o[is.na(id)]
  dup <- !is.na(id) & (duplicated(id) | duplicated(id, fromLast = TRUE))
  own <- setNames(gt$gene_name, gt$gene_id)[id] == symbols
  id[dup & !own %in% TRUE] <- NA
  id[duplicated(id) & !is.na(id)] <- NA
  setNames(unname(id), symbols)
}

# Symbol -> Ensembl ID valid in CELLxGENE's reference (genes_homo_sapiens.csv.gz shipped with
# cellxgene-schema; GENCODE v48 for schema 7.1). Unique names in that list first; otherwise the
# Ensembl 86 ID if it still exists there (catches renamed genes). Unmapped = NA.
gencode_ids <- function(symbols, ref_file) {
  ref <- fread(ref_file, header = FALSE, select = 1:2, col.names = c("id", "name"))
  n <- ref[, .N, by = name][N == 1, name]
  id <- ref[name %in% n][match(symbols, name), id]
  fb <- ensembl_ids(symbols); fb[!fb %in% ref$id] <- NA
  id[is.na(id)] <- fb[is.na(id)]
  own <- ref$name[match(id, ref$id)] == symbols
  dup <- !is.na(id) & (duplicated(id) | duplicated(id, fromLast = TRUE))
  id[dup & !own %in% TRUE] <- NA
  id[duplicated(id) & !is.na(id)] <- NA
  setNames(id, symbols)
}
