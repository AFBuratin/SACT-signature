#' Read an AnnData .h5ad file (scanpy) without Python
#'
#' Returns a list with `mat` (genes x cells sparse matrix), `meta` (cell metadata) and `emb`
#' (X_umap, if present), which [sact_score()] accepts via `read_h5ad(file)` directly.
#' Uses `raw/X` when `X` holds scaled values and raw counts are stored. Gene symbols are taken from
#' var's index, or from a `gene_symbols`/`feature_name` column when the index holds Ensembl IDs.
#' @param file Path to the .h5ad file.
#' @export
read_h5ad <- function(file) {
  if (!requireNamespace("hdf5r", quietly = TRUE)) stop("install.packages('hdf5r') to read .h5ad files")
  h <- hdf5r::H5File$new(file, mode = "r"); on.exit(h$close_all())
  rd <- function(p) h[[p]]$read()
  index_of <- function(grp) {
    g <- h[[grp]]
    ix <- if ("_index" %in% hdf5r::h5attr_names(g)) hdf5r::h5attr(g, "_index") else "_index"
    as.character(rd(paste0(grp, "/", ix)))
  }
  col_of <- function(grp, k) {
    o <- h[[paste0(grp, "/", k)]]
    if (inherits(o, "H5Group")) {                       # categorical (anndata >= 0.8)
      cats <- as.character(o[["categories"]]$read()); codes <- o[["codes"]]$read()
      v <- cats[codes + 1]; v[codes < 0] <- NA; v
    } else {
      v <- o$read()
      if (h[[grp]]$exists("__categories") && h[[paste0(grp, "/__categories")]]$exists(k))   # anndata < 0.8
        v <- as.character(rd(paste0(grp, "/__categories/", k)))[v + 1]
      v
    }
  }
  read_X <- function(p, nr, nc) {
    o <- h[[p]]
    if (inherits(o, "H5Group")) {
      shape <- hdf5r::h5attr(o, "shape")
      enc <- if ("encoding-type" %in% hdf5r::h5attr_names(o)) hdf5r::h5attr(o, "encoding-type") else
        hdf5r::h5attr(o, "h5sparse_format")
      x <- o[["data"]]$read(); i <- o[["indices"]]$read(); p <- o[["indptr"]]$read()
      if (grepl("csr", enc))       # cells x genes, CSR = genes x cells, CSC
        Matrix::sparseMatrix(i = i + 1, p = p, x = as.numeric(x), dims = c(shape[2], shape[1]))
      else Matrix::t(Matrix::sparseMatrix(i = i + 1, p = p, x = as.numeric(x), dims = c(shape[1], shape[2])))
    } else {
      m <- o$read()                # hdf5r returns genes x cells for a cells x genes dataset
      if (nrow(m) != nr) m <- t(m)
      Matrix::Matrix(m, sparse = TRUE)
    }
  }
  cells <- index_of("obs")
  var_grp <- "var"; genes <- index_of("var")
  X <- read_X("X", length(genes), length(cells))
  if (h$exists("raw/X") && any(X@x < 0)) {             # scaled X: use raw
    var_grp <- "raw/var"; genes <- index_of("raw/var"); X <- read_X("raw/X", length(genes), length(cells))
  }
  if (mean(grepl("^ENS", genes)) > 0.5) {
    vk <- names(h[[var_grp]])
    k <- intersect(c("gene_symbols", "gene_symbol", "feature_name", "gene_name", "symbol"), vk)
    if (!length(k)) stop("var index holds Ensembl IDs and no gene symbol column was found")
    genes <- as.character(col_of(var_grp, k[1]))
  }
  keep <- !duplicated(genes) & !is.na(genes)
  X <- X[keep, , drop = FALSE]; rownames(X) <- genes[keep]; colnames(X) <- cells
  ok <- setdiff(names(h[["obs"]]), c("_index", "__categories", if ("_index" %in% hdf5r::h5attr_names(h[["obs"]])) hdf5r::h5attr(h[["obs"]], "_index")))
  meta <- data.frame(row.names = cells)
  for (k in ok) { v <- try(col_of("obs", k), silent = TRUE); if (!inherits(v, "try-error") && length(v) == length(cells)) meta[[k]] <- v }
  emb <- NULL
  if (h$exists("obsm/X_umap")) { e <- rd("obsm/X_umap"); if (ncol(e) != 2 && nrow(e) == 2) e <- t(e); emb <- e[, 1:2]; rownames(emb) <- cells }
  structure(list(mat = X, meta = meta, emb = emb), class = "sact_input")
}
