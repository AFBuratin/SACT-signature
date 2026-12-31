#' Launch the SACT scoring app
#'
#' Upload a Seurat / SingleCellExperiment .rds or an AnnData .h5ad, choose the reference cells and
#' the clusters, and get SACT scores, SACT-enriched clusters and the specificity check.
#' Run locally, the data never leave your computer.
#' @param max_upload_gb Largest upload accepted.
#' @param ... Passed to [shiny::runApp()], e.g. `port`.
#' @export
run_app <- function(max_upload_gb = 4, ...) {
  for (p in c("shiny", "DT")) if (!requireNamespace(p, quietly = TRUE)) stop("install.packages('", p, "')")
  options(shiny.maxRequestSize = max_upload_gb * 1024^3)
  shiny::runApp(system.file("app", package = "SACTscore"), ...)
}
