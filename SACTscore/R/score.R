#' The 36 SACT genes (signature version 1.0)
#' @export
sact_genes <- function() {
  read.csv(system.file("extdata", "SACT_genes.csv", package = "SACTscore"))$gene
}

# ---- input ------------------------------------------------------------------

# Accepts a Seurat object, a SingleCellExperiment, or a genes x cells matrix (dense or sparse).
# Counts or log-normalised values both work: the score ranks genes within each cell, and
# log-normalisation does not change that order.
.extract <- function(x, assay = NULL, layer = NULL) {
  if (inherits(x, "sact_input")) return(unclass(x))      # from read_h5ad()
  if (inherits(x, "Seurat")) {
    assay <- assay %||% SeuratObject::DefaultAssay(x)
    layer <- layer %||% (if ("data" %in% SeuratObject::Layers(x[[assay]])) "data" else "counts")
    mat <- SeuratObject::LayerData(x, assay = assay, layer = layer)
    emb <- NULL
    red <- SeuratObject::Reductions(x)
    pick <- intersect(c("umap", "UMAP", "tsne"), red)
    if (length(pick)) emb <- SeuratObject::Embeddings(x, pick[1])[, 1:2]
    return(list(mat = mat, meta = x@meta.data, emb = emb))
  }
  if (inherits(x, "SingleCellExperiment")) {
    an <- SummarizedExperiment::assayNames(x)
    layer <- layer %||% (if ("logcounts" %in% an) "logcounts" else "counts")
    rd <- SingleCellExperiment::reducedDimNames(x)
    pick <- intersect(c("UMAP", "umap", "X_umap", "TSNE"), rd)
    emb <- if (length(pick)) SingleCellExperiment::reducedDim(x, pick[1])[, 1:2] else NULL
    return(list(mat = SummarizedExperiment::assay(x, layer),
                meta = as.data.frame(SummarizedExperiment::colData(x)), emb = emb))
  }
  if (is.matrix(x) || inherits(x, "Matrix")) {
    if (is.null(colnames(x))) colnames(x) <- paste0("cell", seq_len(ncol(x)))
    return(list(mat = x, meta = data.frame(row.names = colnames(x)), emb = NULL))
  }
  stop("x must be a Seurat object, a SingleCellExperiment or a genes x cells matrix")
}

# A metadata column name, or a vector with one value per cell.
.per_cell <- function(v, meta, n, what) {
  if (is.null(v)) return(NULL)
  if (is.character(v) && length(v) == 1 && n != 1) {
    if (!v %in% names(meta)) stop(what, ": no metadata column '", v, "'")
    v <- meta[[v]]
  }
  if (length(v) != n) stop(what, " must be a column name or have one value per cell")
  v
}

# ---- scoring ----------------------------------------------------------------

# Random gene sets matched to the signature on mean expression (25 bins), one random gene per
# signature gene, drawn from the same bin and never a signature gene.
.random_sets <- function(mat, genes, n, nbins = 25) {
  avg <- Matrix::rowMeans(mat)
  avg <- avg[avg > 0]
  bins <- cut(rank(avg, ties.method = "first"), nbins, labels = FALSE)
  names(bins) <- names(avg)
  pool <- split(setdiff(names(avg), genes), bins[setdiff(names(avg), genes)])
  gb <- bins[intersect(genes, names(bins))]
  sets <- lapply(seq_len(n), function(i) unname(vapply(gb, function(b) {
    p <- pool[[as.character(b)]]; p[sample.int(length(p), 1)]
  }, "")))
  names(sets) <- sprintf("random%03d", seq_len(n))
  sets
}

# AUCell, in blocks of cells. A cell's AUC depends only on its own ranking, so blocks give the same
# result as one pass while keeping the dense ranking matrix small.
.aucell <- function(mat, sets, block = 2000, verbose = TRUE) {
  idx <- split(seq_len(ncol(mat)), ceiling(seq_len(ncol(mat)) / block))
  out <- lapply(seq_along(idx), function(k) {
    if (verbose && length(idx) > 1) message(sprintf("  scoring cells: block %d of %d", k, length(idx)))
    m <- mat[, idx[[k]], drop = FALSE]
    if (inherits(m, "sparseMatrix")) m <- as.matrix(m)
    rk <- AUCell::AUCell_buildRankings(m, plotStats = FALSE, verbose = FALSE)
    AUCell::getAUC(AUCell::AUCell_calcAUC(sets, rk, verbose = FALSE))
  })
  do.call(cbind, out)
}

#' Score the SACT signature and find SACT-enriched clusters
#'
#' @param x Seurat object, SingleCellExperiment, or genes x cells matrix (counts or log-normalised).
#' @param reference Cells that define the SACT-high cut-off: a logical vector, or a metadata column
#'   name together with `reference_values`. The manuscript used post-infusion CD8+ cytotoxic T cells.
#'   Default: all cells.
#' @param reference_values Values of the `reference` column that mark reference cells.
#' @param cluster Metadata column name (or per-cell vector) with the clusters to test.
#' @param sample Optional metadata column (or vector) with the sample of each cell. Enables the
#'   per-sample table and a within-sample cluster test.
#' @param quantile SACT-high = score above this quantile of the reference cells (manuscript: 0.75).
#' @param n_random Number of expression-matched random gene sets for the specificity check.
#' @param assay,layer Seurat assay / layer (or SCE assay) to read. Defaults: "data", else "counts".
#' @param seed Random seed (AUCell breaks tied ranks at random; random gene sets are sampled).
#' @param verbose Print progress and notes.
#' @return An object of class `sact_result`: `cells`, `clusters`, `samples`, `cutoff`, `genes_used`,
#'   `genes_missing`, `settings`.
#' @export
sact_score <- function(x, reference = NULL, reference_values = NULL, cluster = NULL, sample = NULL,
                       quantile = 0.75, n_random = 100, assay = NULL, layer = NULL, seed = 42,
                       verbose = TRUE) {
  set.seed(seed)
  d <- .extract(x, assay, layer)
  mat <- d$mat; n <- ncol(mat)
  if (is.null(rownames(mat))) stop("The expression matrix needs gene symbols as row names")

  genes <- sact_genes()
  used <- intersect(genes, rownames(mat))
  if (length(used) < 25) stop("Only ", length(used), " of 36 SACT genes found: are row names gene symbols?")
  if (verbose && length(used) < length(genes))
    message(length(used), " of ", length(genes), " SACT genes found; missing: ", paste(setdiff(genes, used), collapse = ", "))

  ref <- .per_cell(reference, d$meta, n, "reference")
  if (is.null(ref)) {
    ref <- rep(TRUE, n)
    if (verbose) message("No reference given: the SACT-high cut-off uses all cells. ",
                         "The manuscript used CD8+ cytotoxic T cells (set reference + reference_values).")
  } else if (!is.logical(ref)) {
    if (is.null(reference_values)) stop("reference is a column: also give reference_values")
    ref <- as.character(ref) %in% reference_values
  }
  if (sum(ref) < 50) stop("Only ", sum(ref), " reference cells: need at least 50")
  clu <- .per_cell(cluster, d$meta, n, "cluster")
  smp <- .per_cell(sample, d$meta, n, "sample")

  sets <- c(list(SACT = used), .random_sets(mat, used, n_random))
  if (verbose) message("Scoring ", n, " cells with AUCell (SACT + ", n_random, " random gene sets)")
  auc <- .aucell(mat, sets, verbose = verbose)
  sc <- auc["SACT", ]; rnd <- auc[-1, , drop = FALSE]

  cut_s <- unname(stats::quantile(sc[ref], quantile))
  cut_r <- apply(rnd[, ref, drop = FALSE], 1, stats::quantile, quantile)
  high <- sc > cut_s
  high_r <- rnd > cut_r                                     # random sets x cells
  bg <- colMeans(rnd)

  cells <- data.frame(cell = colnames(mat), score = unname(sc), SACT_high = unname(high),
                      background = unname(bg), score_corrected = unname(sc - bg),
                      reference = ref, stringsAsFactors = FALSE)
  if (!is.null(clu)) cells$cluster <- as.character(clu)
  if (!is.null(smp)) cells$sample <- as.character(smp)
  if (!is.null(d$emb)) { cells$dim1 <- d$emb[cells$cell, 1]; cells$dim2 <- d$emb[cells$cell, 2] }

  res <- list(cells = cells, cutoff = cut_s, genes_used = used, genes_missing = setdiff(genes, used),
              settings = list(quantile = quantile, n_random = n_random, seed = seed,
                              n_reference = sum(ref), signature_version = "1.0"))
  res$clusters <- if (!is.null(clu)) .group_table(as.character(clu), high, high_r, sc, bg, smp) else NULL
  res$samples  <- if (!is.null(smp)) .group_table(as.character(smp), high, high_r, sc, bg, NULL) else NULL
  class(res) <- "sact_result"
  res
}

# Per group: % SACT-high, enrichment against all other cells, and the specificity check:
# the same % for each random gene set; p_specific = share of random sets reaching the SACT value.
# With samples, p_within_sample tests the group against other cells of the same samples
# (Cochran-Mantel-Haenszel, one-sided), so a sample-wide shift cannot make a cluster look enriched.
.group_table <- function(g, high, high_r, sc, bg, smp) {
  overall <- mean(high)
  rows <- lapply(sort(unique(g)), function(k) {
    i <- g == k
    pct <- mean(high[i]); pct_r <- rowMeans(high_r[, i, drop = FALSE])
    pw <- if (!is.null(smp)) .cmh_greater(i, high, smp) else NA
    data.frame(group = k, n_cells = sum(i), pct_high = 100 * pct, enrichment = pct / overall,
               median_score = stats::median(sc[i]), median_corrected = stats::median(sc[i] - bg[i]),
               random_pct_high = 100 * mean(pct_r), random_pct_high_95 = 100 * unname(stats::quantile(pct_r, 0.95)),
               p_enriched = if (all(i)) NA else .one_sided(i, high),
               p_specific = (1 + sum(pct_r >= pct)) / (1 + length(pct_r)),
               p_within_sample = pw, stringsAsFactors = FALSE)
  })
  t <- do.call(rbind, rows)
  t$q_enriched <- stats::p.adjust(t$p_enriched, "BH")
  t$call <- .call(t)
  t[order(-t$pct_high), ]
}

# One-sided CMH test: is the group more often SACT-high than the other cells of the same samples?
# Strata = samples; samples where the group or the rest is absent carry no information and drop out.
.cmh_greater <- function(i, high, smp) {
  a <- e <- v <- 0
  for (k in unique(smp)) {
    j <- smp == k; N <- as.numeric(sum(j)); n1 <- as.numeric(sum(i[j])); m1 <- as.numeric(sum(high[j]))
    if (N < 2 || n1 == 0 || n1 == N) next
    a <- a + sum(i[j] & high[j]); e <- e + n1 * m1 / N
    v <- v + n1 * (N - n1) * m1 * (N - m1) / (N^2 * (N - 1))
  }
  if (v <= 0) return(NA)
  stats::pnorm((a - e) / sqrt(v), lower.tail = FALSE)
}

.one_sided <- function(i, high)
  stats::fisher.test(table(factor(i, c(TRUE, FALSE)), factor(high, c(TRUE, FALSE))), alternative = "greater")$p.value

.call <- function(t) {
  enr <- !is.na(t$q_enriched) & t$q_enriched < 0.05 & t$enrichment > 1
  spec <- t$p_specific < 0.05
  ws <- is.na(t$p_within_sample) | t$p_within_sample < 0.05
  ifelse(!enr, "not enriched",
         ifelse(!spec, "enriched, but random genes too (not SACT-specific)",
                ifelse(!ws, "enriched, but driven by sample (not within samples)", "SACT-enriched")))
}

#' Print a SACT result
#' @param x Output of [sact_score()].
#' @param ... Ignored.
#' @export
print.sact_result <- function(x, ...) {
  cat(sprintf("SACT signature v%s: %d cells, %d of 36 genes, cut-off %.4f (top %d%% of %d reference cells)\n",
              x$settings$signature_version, nrow(x$cells), length(x$genes_used), x$cutoff,
              round(100 * (1 - x$settings$quantile)), x$settings$n_reference))
  cat(sprintf("SACT-high: %.1f%% of all cells\n", 100 * mean(x$cells$SACT_high)))
  show <- c("group", "n_cells", "pct_high", "random_pct_high", "enrichment", "q_enriched", "p_specific", "p_within_sample", "call")
  if (!is.null(x$samples)) { cat("\nSamples:\n"); print(.fmt(x$samples[, intersect(show, names(x$samples))]), row.names = FALSE) }
  if (!is.null(x$clusters)) { cat("\nClusters:\n"); print(.fmt(x$clusters[, intersect(show, names(x$clusters))]), row.names = FALSE) }
  invisible(x)
}
.fmt <- function(t) { for (k in names(t)) if (is.numeric(t[[k]])) t[[k]] <- signif(t[[k]], 3); t }

#' Add SACT columns to a Seurat object's metadata
#' @param obj The Seurat object that was scored.
#' @param res Output of [sact_score()].
#' @return `obj` with SACT_score, SACT_high and SACT_score_corrected in its metadata.
#' @export
sact_to_seurat <- function(obj, res) {
  m <- res$cells[match(colnames(obj), res$cells$cell), ]
  obj$SACT_score <- m$score
  obj$SACT_high <- ifelse(m$SACT_high, "SACT-high", "SACT-low")
  obj$SACT_score_corrected <- m$score_corrected
  obj
}

`%||%` <- function(a, b) if (is.null(a)) b else a
