h_dotplot_cluster_idents <- function(data,
                                     dist.method = "euclidean",
                                     hclust.method = "complete") {
  if (!"pct.exp" %in% colnames(data)) {
    stop("`pct.exp` column not found in DotPlot data.")
  }

  ident_levels <- unique(as.character(data$id))
  pct_matrix <- xtabs(pct.exp ~ id + features.plot, data = data)
  pct_matrix <- pct_matrix[ident_levels, , drop = FALSE]

  if (nrow(pct_matrix) < 2L) {
    return(ident_levels)
  }

  clustered <- stats::hclust(
    d = stats::dist(pct_matrix, method = dist.method),
    method = hclust.method
  )

  rownames(pct_matrix)[clustered$order]
}

h_dotplot <- function(object,
                      features,
                      cluster.idents = TRUE,
                      dist.method = "euclidean",
                      hclust.method = "complete",
                      ...) {
  p <- Seurat::DotPlot(
    object = object,
    features = features,
    cluster.idents = FALSE,
    ...
  )

  if (!cluster.idents) {
    return(p)
  }

  ident_order <- h_dotplot_cluster_idents(
    data = p$data,
    dist.method = dist.method,
    hclust.method = hclust.method
  )

  p$data$id <- factor(as.character(p$data$id), levels = ident_order)
  p
}
