suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
module_dir <- normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)
project_dir <- normalizePath(file.path(module_dir, ".."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))

input_dir <- normalizePath(
  np_arg_value(
    "--input-dir",
    file.path(project_dir, "results/epi_annotation/course_hybrid_82409/per_sample")
  ),
  mustWork = FALSE
)
sample_sheet <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_ids <- sample_sheet$sample_id
candidate_arg <- np_arg_value("--candidate", "")
candidate <- NULL
if (nzchar(candidate_arg)) {
  candidate_file <- normalizePath(candidate_arg, mustWork = TRUE)
  candidate <- qs::qread(candidate_file)
  if (anyDuplicated(colnames(candidate))) {
    stop("Candidate object contains duplicated cell names.")
  }
}
selected <- np_arg_value("--samples", "")
if (nzchar(selected)) {
  requested <- trimws(strsplit(selected, ",", fixed = TRUE)[[1]])
  unknown <- setdiff(requested, sample_ids)
  if (length(unknown)) stop("Unknown sample(s): ", paste(unknown, collapse = ", "))
  sample_ids <- requested
}

summary_rows <- list()
processed_cells <- character()
for (sample_id in sample_ids) {
  sample_dir <- file.path(input_dir, sample_id)
  object_file <- file.path(sample_dir, "seurat_object.qs")
  annotation_file <- file.path(sample_dir, "annotation.txt")
  if (!file.exists(object_file)) stop("Missing object for ", sample_id, ": ", object_file)
  if (!file.exists(annotation_file)) {
    stop("Missing manual annotation for ", sample_id, ": ", annotation_file)
  }

  seu <- qs::qread(object_file)
  processed_cells <- c(processed_cells, colnames(seu))
  if (!is.null(candidate)) {
    missing_from_candidate <- setdiff(colnames(seu), colnames(candidate))
    if (length(missing_from_candidate)) {
      stop("Cells missing from candidate object for ", sample_id)
    }
    level1_columns <- intersect(
      c(
        "celltype_level1_course", "celltype_level1_course_confidence",
        "celltype_level1_harmony_support", "celltype_level1_final",
        "level1_annotation", "epithelial_candidate",
        "epithelial_candidate_source", "epithelial_marker_n",
        "non_epithelial_marker_n", "harmony_clusters",
        "epithelial_candidate_version"
      ),
      colnames(candidate@meta.data)
    )
    for (column in level1_columns) {
      seu@meta.data[[column]] <- candidate@meta.data[colnames(seu), column]
    }
  }
  cluster_column <- "epithelial_course_clusters"
  if (!cluster_column %in% colnames(seu@meta.data)) {
    stop(cluster_column, " is missing for ", sample_id)
  }
  annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("cluster", "epithelial_subtype_course")
  if (!all(required %in% colnames(annotation))) {
    stop("annotation.txt is missing required columns for ", sample_id)
  }
  annotation$cluster <- as.character(annotation$cluster)
  if (anyDuplicated(annotation$cluster)) {
    stop("Duplicated cluster rows in annotation.txt for ", sample_id)
  }

  object_clusters <- sort(unique(as.character(seu@meta.data[[cluster_column]])))
  annotation_clusters <- sort(annotation$cluster)
  missing_clusters <- setdiff(object_clusters, annotation_clusters)
  extra_clusters <- setdiff(annotation_clusters, object_clusters)
  if (length(missing_clusters) || length(extra_clusters)) {
    stop(
      "Cluster mismatch for ", sample_id,
      "; missing annotation: ", paste(missing_clusters, collapse = ","),
      "; extra annotation: ", paste(extra_clusters, collapse = ",")
    )
  }

  if (!"epithelial_subtype_course_before_manual" %in% colnames(seu@meta.data)) {
    seu$epithelial_subtype_course_before_manual <- as.character(
      seu$epithelial_subtype_course
    )
    seu$epithelial_parent_course_before_manual <- as.character(
      seu$epithelial_parent_course
    )
  }
  subtype_map <- setNames(
    as.character(annotation$epithelial_subtype_course),
    annotation$cluster
  )
  cell_clusters <- as.character(seu@meta.data[[cluster_column]])
  seu$epithelial_subtype_course <- unname(subtype_map[cell_clusters])
  seu$epithelial_parent_course <- np_epithelial_parent(
    seu$epithelial_subtype_course
  )
  if ("score" %in% colnames(annotation)) {
    score_map <- setNames(suppressWarnings(as.numeric(annotation$score)), annotation$cluster)
    seu$epithelial_subtype_course_score <- unname(score_map[cell_clusters])
  }
  seu$epithelial_subtype_course_source <- "manual_annotation_txt"

  resolution_override <- suppressWarnings(as.numeric(
    Sys.getenv(paste0("NP_EPI_RESOLUTION_", sample_id), "")
  ))
  if (is.finite(resolution_override)) {
    selected_resolution <- resolution_override
  } else {
    selected_resolution <- seu@misc$course_selected_resolution
    if (is.null(selected_resolution) || !length(selected_resolution)) {
      selected_resolution <- seu@misc$auto_resolution$best_resolution
    }
  }
  seu@misc$course_selected_resolution <- selected_resolution

  np_write_tsv(seu@meta.data, file.path(sample_dir, "metadata.tsv"), row.names = TRUE)
  if ("umap" %in% names(seu@reductions)) {
    p_label <- DimPlot(
      seu,
      reduction = "umap",
      group.by = "epithelial_subtype_course",
      label = TRUE
    )
    ggsave(
      file.path(sample_dir, "umap_epithelial_subtype_course.png"),
      p_label,
      width = 8,
      height = 6,
      dpi = 300,
      bg = "white"
    )
  }
  qs::qsave(seu, object_file)

  summary_rows[[sample_id]] <- data.frame(
    sample_id = sample_id,
    n_cells = ncol(seu),
    best_resolution = selected_resolution,
    n_clusters = length(object_clusters),
    n_unknown = sum(as.character(seu$epithelial_subtype_course) == "Unknown"),
    n_unresolved = sum(
      as.character(seu$epithelial_subtype_course) == "Epithelial_unresolved"
    ),
    n_exclude = sum(as.character(seu$epithelial_subtype_course) == "Exclude"),
    annotation_source = "manual_annotation_txt",
    stringsAsFactors = FALSE
  )
  message("Applied manual epithelial annotation: ", sample_id)
}

if (length(summary_rows)) {
  summary_table <- do.call(rbind, summary_rows)
  np_write_tsv(summary_table, file.path(input_dir, "run_summary.tsv"))
  np_write_tsv(
    summary_table,
    file.path(input_dir, "manual_annotation_apply_summary.tsv")
  )
}
if (!is.null(candidate) && !nzchar(selected)) {
  if (anyDuplicated(processed_cells) || !setequal(processed_cells, colnames(candidate))) {
    stop("Per-sample objects do not exactly reconstruct the candidate cell set.")
  }
}
message("Manual epithelial annotations applied: ", input_dir)
