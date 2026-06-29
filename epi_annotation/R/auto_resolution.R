#' Choose Louvain resolution by bootstrap ARI stability
#'
#' @description
#' Evaluates candidate Louvain resolutions on an existing Seurat neighbor graph,
#' scores each resolution by mean adjusted Rand index (ARI) between full-graph
#' clustering and clustering on cell subsamples, optionally subtracts a
#' permutation-based null expectation, and picks the resolution that maximizes
#' the resulting metric among candidates with at least `min_clusters` clusters.
#' The chosen labels are written to `object` metadata and a full score table is
#' stored in `object@misc$auto_resolution`.
#'
#' @param object A \link[SeuratObject]{Seurat} object. Must have at least 50
#'   cells and an existing graph at `graph.name` (typically from
#'   [Seurat::FindNeighbors()]).
#' @param resolutions Numeric vector of positive Louvain resolution values to
#'   try. If `NULL`, uses `seq(0.2, 1.2, by = 0.1)` after normalization
#'   (unique, sorted, rounded).
#' @param graph.name Single string naming a graph in `object@graphs`, usually
#'   the shared nearest-neighbor graph (e.g. `"RNA_snn"`).
#' @param cluster.name Metadata column name for the selected cluster
#'   assignments (factor). Default `"auto_resolution_clusters"`.
#' @param n_subsamples Number of independent cell subsamples for stability on
#'   the real graph. Each subsample size is `max(round(ncol(object) *
#'   subsample_frac), 30)`.
#' @param subsample_frac Fraction of cells in `(0, 1)` used for each subsample.
#' @param use_null_correction If `TRUE`, builds a null graph by permuting each
#'   gene's expression across cells, recomputes neighbors on the permuted data,
#'   and subtracts null stability from real stability so selection uses
#'   `excess_stability`. If `FALSE`, selection uses `stability_real` only.
#' @param n_null_subsamples Number of subsamples for the null pass when
#'   `use_null_correction` is `TRUE`.
#' @param null_seed Integer seed passed to permutation and null subsampling
#'   (separate from `random.seed` used for Louvain on real and null graphs).
#' @param min_clusters Minimum number of clusters (on the full graph at each
#'   candidate resolution) required to remain in the candidate set. The
#'   winning resolution maximizes the selection metric among eligible rows.
#' @param random.seed Integer passed to [Seurat::FindClusters()] as
#'   `random.seed` for reproducible Louvain runs.
#' @param verbose If `TRUE`, prints one message per resolution for real and
#'   (if used) null passes.
#' @param return_details If `FALSE` (default), returns the updated `object`.
#'   If `TRUE`, returns a list with components `object`, `best_resolution`,
#'   `scores`, and `params`.
#'
#' @return
#' If `return_details` is `FALSE`, the updated `Seurat` object. Metadata column
#' `cluster.name` holds the factor of chosen cluster IDs; `object@misc`
#' gains `auto_resolution`, a list with:
#' \describe{
#'   \item{best_resolution}{Numeric resolution chosen.}
#'   \item{scores}{`data.frame` with columns `resolution`, `n_clusters`,
#'     `stability_real`, `std_real`, and if null correction is used,
#'     `stability_null`, `excess_stability`.}
#'   \item{params}{List of arguments used (resolutions vector, graph and cluster
#'     names, subsampling and null settings, seeds, `min_clusters`).}
#'   \item{graph.name, selection_metric}{Graph used and whether selection was by
#'     `"stability_real"` or `"excess_stability"`.}
#' }
#'
#' If `return_details` is `TRUE`, a list with `object`, `best_resolution`,
#' `scores`, and `params` (same structures as above).
#'
#' @details
#' When `use_null_correction` is `TRUE`, the default assay must provide a
#' `counts` or `data` layer so a permuted matrix can be built. This function
#' does not call [Seurat::FindNeighbors()] on `object`; build the graph
#' beforehand.
#'
#' @seealso [Seurat::FindClusters()], [Seurat::FindNeighbors()]
#'
#' @examples
#' \dontrun{
#' # Requires a Seurat object with neighbors, e.g. after NormalizeData,
#' # FindVariableFeatures, ScaleData, RunPCA, FindNeighbors:
#' object <- auto_resolution(object, graph.name = "RNA_snn")
#' object@misc$auto_resolution$scores
#' }
#'
#' @export
auto_resolution <- function(
  object,
  resolutions = NULL,
  graph.name,
  cluster.name = "auto_resolution_clusters",
  n_subsamples = 5,
  subsample_frac = 0.8,
  use_null_correction = TRUE,
  n_null_subsamples = 3,
  null_seed = 42,
  min_clusters = 3,
  random.seed = 0,
  verbose = TRUE,
  return_details = FALSE
) {
  resolutions <- .normalize_resolutions(resolutions)
  .validate_auto_resolution_inputs(
    object = object,
    graph.name = graph.name,
    subsample_frac = subsample_frac,
    n_subsamples = n_subsamples,
    use_null_correction = use_null_correction,
    n_null_subsamples = n_null_subsamples,
    min_clusters = min_clusters
  )

  graph <- object@graphs[[graph.name]]
  subsamples <- .subsample_cells(
    n_cells = ncol(object),
    n_subsamples = n_subsamples,
    subsample_frac = subsample_frac,
    random.seed = random.seed
  )

  real_pass <- .bootstrap_stability_pass(
    graph = graph,
    resolutions = resolutions,
    subsamples = subsamples,
    random.seed = random.seed,
    verbose = verbose,
    label = "real"
  )

  scores <- real_pass$scores
  scores$stability_null <- 0
  scores$excess_stability <- scores$stability_real - scores$std_real
  selection_metric <- "excess_stability"

  if (isTRUE(use_null_correction)) {
    null_graph <- .build_null_graph(
      object = object,
      graph.name = graph.name,
      null_seed = null_seed
    )
    null_subsamples <- .subsample_cells(
      n_cells = ncol(object),
      n_subsamples = n_null_subsamples,
      subsample_frac = subsample_frac,
      random.seed = null_seed
    )
    null_pass <- .bootstrap_stability_pass(
      graph = null_graph,
      resolutions = resolutions,
      subsamples = null_subsamples,
      random.seed = random.seed,
      verbose = verbose,
      label = "null"
    )

    scores$stability_null <- null_pass$scores$stability_real
    scores$excess_stability <- scores$stability_real - scores$stability_null
    selection_metric <- "excess_stability"
  }

  eligible <- scores[scores$n_clusters >= min_clusters, , drop = FALSE]
  if (nrow(eligible) < 1L) {
    stop("No candidate resolution produced enough clusters.", call. = FALSE)
  }

  best_idx <- which.max(eligible[[selection_metric]])
  best_resolution <- eligible$resolution[[best_idx]]
  best_labels <- real_pass$refs[[as.character(best_resolution)]]
  object[[cluster.name]] <- factor(best_labels[colnames(object)])

  params <- list(
    resolutions = resolutions,
    graph.name = graph.name,
    cluster.name = cluster.name,
    n_subsamples = n_subsamples,
    subsample_frac = subsample_frac,
    use_null_correction = use_null_correction,
    n_null_subsamples = n_null_subsamples,
    null_seed = null_seed,
    min_clusters = min_clusters,
    random.seed = random.seed
  )

  object@misc$auto_resolution <- list(
    best_resolution = best_resolution,
    scores = scores,
    params = params,
    graph.name = graph.name,
    selection_metric = selection_metric
  )

  if (isTRUE(return_details)) {
    return(list(
      object = object,
      best_resolution = best_resolution,
      scores = scores,
      params = params
    ))
  }

  object
}

.validate_auto_resolution_inputs <- function(
  object,
  graph.name,
  subsample_frac,
  n_subsamples,
  use_null_correction,
  n_null_subsamples,
  min_clusters
) {
  if (!inherits(object, "Seurat")) {
    stop("`object` must be a Seurat object.", call. = FALSE)
  }
  if (!is.character(graph.name) || length(graph.name) != 1L || !nzchar(graph.name)) {
    stop("`graph.name` must be a single non-empty string.", call. = FALSE)
  }
  if (!graph.name %in% names(object@graphs)) {
    stop("Graph not found in Seurat object. Run FindNeighbors() first.", call. = FALSE)
  }
  if (!is.numeric(subsample_frac) || length(subsample_frac) != 1L || subsample_frac <= 0 || subsample_frac >= 1) {
    stop("`subsample_frac` must be in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(n_subsamples) || length(n_subsamples) != 1L || n_subsamples < 1) {
    stop("`n_subsamples` must be >= 1.", call. = FALSE)
  }
  if (!is.logical(use_null_correction) || length(use_null_correction) != 1L || is.na(use_null_correction)) {
    stop("`use_null_correction` must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(use_null_correction) &&
    (!is.numeric(n_null_subsamples) || length(n_null_subsamples) != 1L || n_null_subsamples < 1)) {
    stop("`n_null_subsamples` must be >= 1 when null correction is enabled.", call. = FALSE)
  }
  if (!is.numeric(min_clusters) || length(min_clusters) != 1L || min_clusters < 1) {
    stop("`min_clusters` must be >= 1.", call. = FALSE)
  }
  if (ncol(object) < 50) {
    stop("auto_resolution requires at least 50 cells.", call. = FALSE)
  }
}

.normalize_resolutions <- function(resolutions) {
  if (is.null(resolutions)) {
    resolutions <- seq(0.2, 1.2, by = 0.1)
  }

  values <- sort(unique(round(as.numeric(resolutions), 3)))
  values <- values[is.finite(values) & values > 0]
  if (length(values) < 1L) {
    stop("`resolutions` must contain at least one positive numeric value.", call. = FALSE)
  }

  values
}

.subsample_cells <- function(n_cells, n_subsamples, subsample_frac, random.seed) {
  set.seed(random.seed)
  sub_n <- max(as.integer(round(n_cells * subsample_frac)), 30L)
  lapply(seq_len(n_subsamples), function(i) {
    sort(sample.int(n_cells, size = sub_n, replace = FALSE))
  })
}

.cluster_on_graph <- function(graph, resolution, random.seed) {
  graph <- .coerce_graph(graph)
  labels <- Seurat::FindClusters(
    object = graph,
    resolution = resolution,
    algorithm = 1,
    random.seed = random.seed,
    verbose = FALSE
  )
  stats::setNames(as.character(labels[[1]]), rownames(labels))
}

.compute_ari <- function(labels_a, labels_b) {
  mclust::adjustedRandIndex(as.vector(labels_a), as.vector(labels_b))
}

.bootstrap_stability_pass <- function(graph, resolutions, subsamples, random.seed, verbose = TRUE, label = "real") {
  graph <- .coerce_graph(graph)
  graph_cells <- colnames(graph)
  scores <- vector("list", length(resolutions))
  refs <- vector("list", length(resolutions))
  names(scores) <- as.character(resolutions)
  names(refs) <- as.character(resolutions)

  for (resolution in resolutions) {
    ref_labels <- .cluster_on_graph(graph, resolution = resolution, random.seed = random.seed)
    refs[[as.character(resolution)]] <- ref_labels

    aris <- vapply(subsamples, function(idx) {
      sub_cells <- graph_cells[idx]
      sub_graph <- .coerce_graph(graph[sub_cells, sub_cells, drop = FALSE])
      sub_labels <- .cluster_on_graph(sub_graph, resolution = resolution, random.seed = random.seed)
      .compute_ari(ref_labels[sub_cells], sub_labels[sub_cells])
    }, numeric(1))

    scores[[as.character(resolution)]] <- data.frame(
      resolution = resolution,
      n_clusters = length(unique(ref_labels)),
      stability_real = mean(aris),
      std_real = stats::sd(aris),
      stringsAsFactors = FALSE
    )

    if (isTRUE(verbose)) {
      message(
        sprintf(
          "[%s] resolution=%.3f clusters=%d stability=%.4f sd=%.4f",
          label,
          resolution,
          length(unique(ref_labels)),
          mean(aris),
          stats::sd(aris)
        )
      )
    }
  }

  list(
    scores = do.call(rbind, scores),
    refs = refs
  )
}

.extract_expression_matrix <- function(object) {
  assay_name <- SeuratObject::DefaultAssay(object)
  assay <- object@assays[[assay_name]]

  if ("counts" %in% names(assay@layers)) {
    return(assay@layers[["counts"]])
  }
  if ("data" %in% names(assay@layers)) {
    return(assay@layers[["data"]])
  }

  stop("Null correction requires a counts or data matrix in the default assay.", call. = FALSE)
}

.permute_genes_by_cell <- function(matrix, null_seed) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    {
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(null_seed)

  dense <- as.matrix(matrix)
  for (j in seq_len(nrow(dense))) {
    dense[j, ] <- sample(dense[j, ], size = ncol(dense), replace = FALSE)
  }
  dense
}

.build_null_graph <- function(object, graph.name, null_seed) {
  expr <- .extract_expression_matrix(object)
  permuted <- .permute_genes_by_cell(expr, null_seed = null_seed)
  permuted <- Matrix::Matrix(permuted, sparse = TRUE)
  rownames(permuted) <- rownames(expr)
  colnames(permuted) <- colnames(expr)

  assay_name <- SeuratObject::DefaultAssay(object)
  pca_dims <- .infer_pca_dims(object)
  k_param <- .infer_k_param(object, graph.name)
  graph_base <- sub("_(snn|nn)$", "", graph.name)
  nn_name <- paste0(graph_base, "_nn")
  snn_name <- paste0(graph_base, "_snn")

  null_object <- SeuratObject::CreateSeuratObject(counts = permuted, assay = assay_name)
  null_object <- Seurat::NormalizeData(null_object, verbose = FALSE)
  null_object <- Seurat::FindVariableFeatures(
    null_object,
    selection.method = "vst",
    nfeatures = min(2000L, nrow(null_object)),
    verbose = FALSE
  )
  null_object <- Seurat::ScaleData(null_object, verbose = FALSE)
  null_object <- Seurat::RunPCA(null_object, npcs = pca_dims, verbose = FALSE)
  null_object <- Seurat::FindNeighbors(
    null_object,
    reduction = "pca",
    dims = seq_len(pca_dims),
    k.param = k_param,
    graph.name = c(nn_name, snn_name),
    verbose = FALSE
  )

  if (!snn_name %in% names(null_object@graphs)) {
    stop("Failed to build null graph for auto_resolution.", call. = FALSE)
  }

  null_object@graphs[[snn_name]]
}

.infer_pca_dims <- function(object) {
  if ("pca" %in% names(object@reductions)) {
    embeddings <- Seurat::Embeddings(object[["pca"]])
    return(max(2L, min(50L, ncol(embeddings))))
  }
  30L
}

.infer_k_param <- function(object, graph.name) {
  graph_base <- sub("_(snn|nn)$", "", graph.name)
  nn_name <- paste0(graph_base, "_nn")

  if (nn_name %in% names(object@graphs)) {
    nn_graph <- as(object@graphs[[nn_name]], "dgCMatrix")
    return(max(5L, as.integer(round(mean(diff(nn_graph@p))))))
  }

  20L
}

.coerce_graph <- function(graph) {
  if (inherits(graph, "Graph")) {
    return(graph)
  }
  SeuratObject::as.Graph(as(graph, "dgCMatrix"))
}
