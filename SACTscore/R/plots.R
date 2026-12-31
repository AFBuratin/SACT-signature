#' Plot a SACT result
#'
#' @param res Output of [sact_score()].
#' @param type "map" (cells on the embedding), "clusters" or "samples" (% SACT-high per group,
#'   with the range reached by random gene sets), or "violin" (score per cluster).
#' @param colour_by For "map": "score", "high" (SACT-high vs low), "corrected" or "cluster".
#' @param point_size Point size on the map.
#' @export
sact_plot <- function(res, type = c("map", "clusters", "samples", "violin"),
                      colour_by = c("high", "score", "corrected", "cluster"), point_size = 0.4) {
  type <- match.arg(type); colour_by <- match.arg(colour_by)
  d <- res$cells
  th <- ggplot2::theme_classic(base_size = 12)
  if (type == "map") {
    if (is.null(d$dim1)) stop("No embedding found (UMAP/tSNE) in the input object")
    if (colour_by == "high") {
      d$v <- factor(ifelse(d$SACT_high, "SACT-high", "SACT-low"), c("SACT-low", "SACT-high"))
      d <- d[order(d$v), ]
      sc <- ggplot2::scale_colour_manual(values = c("SACT-low" = "grey80", "SACT-high" = "#C8A400"), name = NULL)
    } else if (colour_by == "cluster") {
      if (is.null(d$cluster)) stop("No cluster given")
      d$v <- d$cluster; sc <- ggplot2::scale_colour_discrete(name = "cluster")
    } else {
      d$v <- if (colour_by == "score") d$score else d$score_corrected
      d <- d[order(d$v), ]
      sc <- ggplot2::scale_colour_viridis_c(name = if (colour_by == "score") "SACT score" else "corrected")
    }
    g <- ggplot2::ggplot(d, ggplot2::aes(dim1, dim2, colour = v)) + ggplot2::geom_point(size = point_size) + sc +
      th + ggplot2::labs(x = "dim 1", y = "dim 2") +
      ggplot2::guides(colour = if (is.numeric(d$v)) "colourbar" else ggplot2::guide_legend(override.aes = list(size = 3)))
    if (colour_by == "cluster") {
      ctr <- stats::aggregate(cbind(dim1, dim2) ~ cluster, d, stats::median)
      g <- g + ggplot2::geom_text(data = ctr, ggplot2::aes(dim1, dim2, label = cluster), colour = "black", size = 3.5) +
        ggplot2::theme(legend.position = "none")
    }
    return(g)
  }
  if (type == "violin") {
    if (is.null(d$cluster)) stop("No cluster given")
    lv <- res$clusters$group
    d$cluster <- factor(d$cluster, rev(lv))
    return(ggplot2::ggplot(d, ggplot2::aes(score, cluster)) + ggplot2::geom_violin(fill = "grey85", scale = "width") +
             ggplot2::geom_vline(xintercept = res$cutoff, linetype = 2, colour = "#C8A400") +
             th + ggplot2::labs(x = "SACT score (dashed: SACT-high cut-off)", y = NULL))
  }
  t <- if (type == "clusters") res$clusters else res$samples
  if (is.null(t)) stop("No ", sub("s$", "", type), " given to sact_score()")
  t$group <- factor(t$group, rev(t$group))
  t$call <- factor(t$call, c("SACT-enriched", "enriched, but driven by sample (not within samples)",
                             "enriched, but random genes too (not SACT-specific)", "not enriched"))
  ggplot2::ggplot(t, ggplot2::aes(pct_high, group)) +
    ggplot2::geom_col(ggplot2::aes(fill = call), width = 0.7) +
    ggplot2::geom_segment(ggplot2::aes(x = random_pct_high, xend = random_pct_high_95, yend = group), colour = "grey20") +
    ggplot2::geom_point(ggplot2::aes(x = random_pct_high_95), shape = 124, size = 4, colour = "grey20") +
    ggplot2::geom_point(ggplot2::aes(x = random_pct_high), shape = 18, colour = "grey20", size = 2.5) +
    ggplot2::geom_vline(xintercept = 100 * mean(res$cells$SACT_high), linetype = 2) +
    ggplot2::scale_fill_manual(values = c("SACT-enriched" = "#C8A400",
                                          "enriched, but driven by sample (not within samples)" = "#E6C98A",
                                          "enriched, but random genes too (not SACT-specific)" = "#B0B0B0",
                                          "not enriched" = "grey88"), drop = TRUE, name = NULL) +
    th + ggplot2::theme(legend.position = "bottom", legend.direction = "vertical") +
    ggplot2::labs(x = "% SACT-high cells\n(diamond to tick: random gene sets, mean to 95th percentile; dashed line: all cells)", y = NULL)
}

utils::globalVariables(c("dim1", "dim2", "v", "cluster", "score", "pct_high", "group", "call",
                         "random_pct_high", "random_pct_high_95"))
