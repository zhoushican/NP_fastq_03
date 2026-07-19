suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
module_dir <- normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)
project_dir <- normalizePath(file.path(module_dir, ".."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))
source(file.path(module_dir, "R/auto_resolution.R"))
source(file.path(module_dir, "R/snapseed_annotate.R"))

input_file <- normalizePath(
  np_arg_value(
    "--input",
    file.path(
      project_dir,
      "results/annotation/course_level1_82409/epithelial_candidates/seurat_object_counts.qs"
    )
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/epi_annotation/course_hybrid_82409/per_sample")
  ),
  mustWork = FALSE
)
marker_file <- file.path(module_dir, "data/NP_epithelial_markers.tsv")
sample_sheet <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_ids <- sample_sheet$sample_id
selected <- np_arg_value("--samples", "")
if (nzchar(selected)) {
  requested <- trimws(strsplit(selected, ",", fixed = TRUE)[[1]])
  unknown <- setdiff(requested, sample_ids)
  if (length(unknown)) stop("Unknown sample(s): ", paste(unknown, collapse = ", "))
  sample_ids <- requested
}
n_subsamples <- as.integer(Sys.getenv("NP_COURSE_RESOLUTION_SUBSAMPLES", "50"))
force <- np_flag_present("--force")
dry_run <- np_flag_present("--dry-run")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

epi_all <- np_load_seurat(input_file)
if (!"sample_id" %in% colnames(epi_all@meta.data)) {
  stop("sample_id is missing from epithelial candidate metadata.")
}
if (anyDuplicated(colnames(epi_all))) stop("Epithelial candidate cell names are not unique.")

input_manifest <- as.data.frame(table(sample_id = as.character(epi_all$sample_id)))
names(input_manifest)[2] <- "n_cells"
input_manifest$input_file <- input_file
input_manifest$filtering_after_level1 <- "none"
np_write_tsv(input_manifest, file.path(output_dir, "input_cell_manifest.tsv"))
if (dry_run) {
  print(input_manifest)
  message("Dry run passed. No epithelial per-sample objects were written.")
  quit(save = "no", status = 0)
}

markers <- read.delim(marker_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("epithelial_subtype", "gene") %in% colnames(markers))) {
  stop("Epithelial marker file must contain epithelial_subtype and gene.")
}
markers$cell_type <- markers$epithelial_subtype

build_metric_matrix <- function(roc_df, genes, clusters, value_col, fill) {
  out <- matrix(
    fill,
    nrow = length(genes),
    ncol = length(clusters),
    dimnames = list(genes, clusters)
  )
  if (!nrow(roc_df)) return(out)
  for (i in seq_len(nrow(roc_df))) {
    gene <- as.character(roc_df$gene[[i]])
    cluster <- as.character(roc_df$cluster[[i]])
    value <- suppressWarnings(as.numeric(roc_df[[value_col]][[i]]))
    if (gene %in% genes && cluster %in% clusters && is.finite(value)) {
      out[gene, cluster] <- value
    }
  }
  out
}

summary_rows <- list()
for (sample_id in sample_ids) {
  cells <- colnames(epi_all)[as.character(epi_all$sample_id) == sample_id]
  if (length(cells) < 50) {
    message("Skip ", sample_id, ": fewer than 50 epithelial candidates.")
    next
  }
  out_dir <- file.path(output_dir, sample_id)
  object_file <- file.path(out_dir, "seurat_object.qs")
  if (file.exists(object_file) && !force) {
    message("Skip existing sample (use --force to rebuild): ", sample_id)
    existing <- qs::qread(object_file)
    existing_resolution <- existing@misc$course_selected_resolution
    if (is.null(existing_resolution) || !length(existing_resolution)) {
      existing_resolution <- existing@misc$auto_resolution$best_resolution
    }
    summary_rows[[sample_id]] <- data.frame(
      sample_id = sample_id,
      n_cells = ncol(existing),
      best_resolution = existing_resolution,
      n_clusters = length(unique(as.character(existing$epithelial_course_clusters))),
      n_unknown = sum(as.character(existing$epithelial_subtype_course) == "Unknown"),
      annotation_source = paste(unique(existing$epithelial_subtype_course_source), collapse = ","),
      stringsAsFactors = FALSE
    )
    rm(existing)
    gc()
    next
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  message("=== Course epithelial annotation: ", sample_id, " ===")

  counts <- np_get_counts(epi_all)[, cells, drop = FALSE]
  meta <- epi_all@meta.data[cells, , drop = FALSE]
  seu <- CreateSeuratObject(counts = counts, meta.data = meta, project = sample_id)
  rm(counts)
  gc()
  if (!identical(colnames(seu), cells)) {
    stop("Cell identity changed while rebuilding epithelial sample: ", sample_id)
  }
  seu$epithelial_annotation_input_status <- "integrated_level1_epithelial_no_refilter"

  set.seed(20260718)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  regress_vars <- intersect(c("s_score", "g2m_score"), colnames(seu@meta.data))
  if (length(regress_vars) == 2) {
    seu <- ScaleData(seu, vars.to.regress = regress_vars, verbose = FALSE)
  } else {
    seu <- ScaleData(seu, verbose = FALSE)
  }
  seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:30, seed.use = 20260718, verbose = FALSE)
  seu <- FindNeighbors(seu, dims = 1:30, k.param = 10, verbose = FALSE)

  resolution_result <- auto_resolution(
    object = seu,
    graph.name = "RNA_snn",
    resolutions = seq(0.1, 1, 0.1),
    n_subsamples = n_subsamples,
    use_null_correction = FALSE,
    random.seed = 20260718,
    verbose = FALSE,
    return_details = TRUE
  )
  seu <- resolution_result$object
  selected_resolution <- resolution_result$best_resolution
  resolution_override <- suppressWarnings(as.numeric(
    Sys.getenv(paste0("NP_EPI_RESOLUTION_", sample_id), "")
  ))
  if (is.finite(resolution_override)) {
    seu <- FindClusters(
      seu,
      graph.name = "RNA_snn",
      resolution = resolution_override,
      cluster.name = "epithelial_resolution_override",
      random.seed = 20260718,
      verbose = FALSE
    )
    selected_resolution <- resolution_override
    seu$epithelial_course_clusters <- as.character(
      seu$epithelial_resolution_override
    )
  } else {
    seu$epithelial_course_clusters <- as.character(seu$auto_resolution_clusters)
  }
  seu@misc$course_selected_resolution <- selected_resolution
  seu$seurat_clusters <- factor(seu$epithelial_course_clusters)
  Idents(seu) <- "epithelial_course_clusters"

  p_resolution <- ggplot(
    resolution_result$scores,
    aes(x = factor(resolution), y = stability_real)
  ) +
    geom_col(fill = "#59A14F") +
    geom_errorbar(
      aes(ymin = stability_real - std_real, ymax = stability_real + std_real),
      width = 0.05
    ) +
    labs(x = "Resolution", y = "Bootstrap ARI stability") +
    theme_linedraw()
  ggsave(
    file.path(out_dir, "auto_resolution_score.png"),
    p_resolution,
    width = 5,
    height = 3,
    dpi = 300,
    bg = "white"
  )

  all_markers <- FindAllMarkers(
    seu,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25,
    verbose = FALSE
  )
  all_markers$pct_diff <- all_markers$pct.1 - all_markers$pct.2
  all_markers$rank_metric <- all_markers$pct_diff * -log10(all_markers$p_val_adj + 1e-300)
  all_markers <- all_markers %>% arrange(cluster, desc(rank_metric))
  top_markers <- all_markers %>% group_by(cluster) %>% slice_head(n = 10) %>% ungroup()
  np_write_tsv(all_markers, file.path(out_dir, "markers.tsv"))
  np_write_tsv(top_markers, file.path(out_dir, "top_markers.tsv"))

  sample_markers <- markers[markers$gene %in% rownames(seu), , drop = FALSE]
  roc_df <- FindAllMarkers(
    seu,
    features = unique(sample_markers$gene),
    min.pct = 0,
    only.pos = FALSE,
    logfc.threshold = 0,
    test.use = "roc",
    return.thresh = 0.001,
    verbose = FALSE
  )
  clusters <- sort(unique(as.character(seu$epithelial_course_clusters)))
  genes <- unique(sample_markers$gene)
  auc_mat <- build_metric_matrix(roc_df, genes, clusters, "myAUC", 0.5)
  expr_mat <- build_metric_matrix(roc_df, genes, clusters, "pct.1", 0)
  pred <- snapseed_annotate(
    auc_mat,
    expr_mat,
    sample_markers[, c("cell_type", "gene")],
    auc_weight = 0.8,
    expr_weight = 0.2
  )
  pred$class[pred$score < 0.7 | is.na(pred$score)] <- "Unknown"
  pred$epithelial_subtype_course <- as.character(pred$class)
  pred$epithelial_parent_course <- np_epithelial_parent(pred$class)

  top_strings <- top_markers %>%
    group_by(cluster) %>%
    summarise(top_markers = paste(gene, collapse = ","), .groups = "drop")
  annotation_template <- merge(pred, top_strings, by = "cluster", all.x = TRUE, sort = FALSE)
  annotation_template$confidence <- ifelse(
    annotation_template$score >= 0.8,
    "high",
    ifelse(annotation_template$score >= 0.7, "moderate", "low")
  )
  annotation_template$note <- ""

  annotation_file <- file.path(out_dir, "annotation.txt")
  if (!file.exists(annotation_file)) {
    np_write_tsv(
      annotation_template[, c(
        "cluster", "epithelial_subtype_course", "epithelial_parent_course",
        "confidence", "score", "top_markers", "note"
      )],
      annotation_file
    )
    annotation <- annotation_template
    annotation_source <- "snapseed_epithelial_marker_panel"
  } else {
    annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("cluster", "epithelial_subtype_course") %in% colnames(annotation))) {
      stop("annotation.txt is missing required columns for ", sample_id)
    }
    annotation$epithelial_parent_course <- np_epithelial_parent(
      annotation$epithelial_subtype_course
    )
    annotation_source <- "manual_annotation_txt"
  }

  subtype_map <- setNames(
    annotation$epithelial_subtype_course,
    as.character(annotation$cluster)
  )
  score_map <- setNames(pred$score, as.character(pred$cluster))
  seu$epithelial_subtype_course <- unname(
    subtype_map[as.character(seu$epithelial_course_clusters)]
  )
  seu$epithelial_subtype_course[is.na(seu$epithelial_subtype_course)] <- "Unknown"
  seu$epithelial_parent_course <- np_epithelial_parent(seu$epithelial_subtype_course)
  seu$epithelial_subtype_course_score <- unname(
    score_map[as.character(seu$epithelial_course_clusters)]
  )
  seu$epithelial_subtype_course_source <- annotation_source

  p_cluster <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "epithelial_course_clusters",
    label = TRUE
  )
  p_label <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "epithelial_subtype_course",
    label = TRUE
  )
  ggsave(file.path(out_dir, "umap_epithelial_clusters.png"), p_cluster,
    width = 8, height = 6, dpi = 300, bg = "white"
  )
  ggsave(file.path(out_dir, "umap_epithelial_subtype_course.png"), p_label,
    width = 8, height = 6, dpi = 300, bg = "white"
  )

  marker_genes <- unique(sample_markers$gene)
  p_panel <- DotPlot(seu, features = marker_genes, group.by = "epithelial_course_clusters") +
    RotatedAxis() +
    ggtitle(paste(sample_id, "epithelial marker panel"))
  ggsave(
    file.path(out_dir, "dotplot_epithelial_marker_panel.png"),
    p_panel,
    width = max(12, length(marker_genes) * 0.22),
    height = max(6, length(clusters) * 0.35),
    dpi = 300,
    bg = "white"
  )

  np_write_tsv(pred, file.path(out_dir, "epithelial_pred_cluster_scores.tsv"))
  np_write_tsv(roc_df, file.path(out_dir, "epithelial_pred_roc.tsv"))
  np_write_tsv(seu@meta.data, file.path(out_dir, "metadata.tsv"), row.names = TRUE)
  summary_rows[[sample_id]] <- data.frame(
    sample_id = sample_id,
    n_cells = ncol(seu),
    best_resolution = selected_resolution,
    n_clusters = length(clusters),
    n_unknown = sum(seu$epithelial_subtype_course == "Unknown"),
    annotation_source = annotation_source,
    stringsAsFactors = FALSE
  )

  seu <- np_drop_dense_layers(seu)
  qs::qsave(seu, object_file)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  message("Saved: ", object_file)
}

if (length(summary_rows)) {
  np_write_tsv(do.call(rbind, summary_rows), file.path(output_dir, "run_summary.tsv"))
}
message("Course epithelial per-sample processing complete: ", output_dir)
