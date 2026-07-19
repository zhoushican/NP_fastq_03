suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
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
    file.path(project_dir, "results/qc/filtered_seurat/np_filtered_qc_seurat.rds")
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/annotation/course_level1_82409/per_sample")
  ),
  mustWork = FALSE
)
sample_sheet_file <- file.path(project_dir, "metadata/samples.tsv")
marker_file <- file.path(module_dir, "data/NP_known_markers.tsv")
expected_cells <- as.integer(Sys.getenv("NP_COURSE_EXPECTED_CELLS", "82409"))
n_subsamples <- as.integer(Sys.getenv("NP_COURSE_RESOLUTION_SUBSAMPLES", "50"))
dry_run <- np_flag_present("--dry-run")
force <- np_flag_present("--force")

sample_sheet <- read.delim(sample_sheet_file, stringsAsFactors = FALSE, check.names = FALSE)
sample_ids <- sample_sheet$sample_id
selected <- np_arg_value("--samples", "")
if (nzchar(selected)) {
  requested <- trimws(strsplit(selected, ",", fixed = TRUE)[[1]])
  unknown <- setdiff(requested, sample_ids)
  if (length(unknown)) stop("Unknown sample(s): ", paste(unknown, collapse = ", "))
  sample_ids <- requested
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
message("Loading fixed QC universe: ", input_file)
seu_all <- np_load_seurat(input_file)
np_validate_cell_universe(seu_all, sample_sheet$sample_id, expected_cells)

input_manifest <- as.data.frame(table(sample_id = as.character(seu_all$sample_id)))
names(input_manifest)[2] <- "n_cells"
input_manifest$expected_total <- expected_cells
input_manifest$input_file <- input_file
np_write_tsv(input_manifest, file.path(output_dir, "input_cell_manifest.tsv"))

if (dry_run) {
  print(input_manifest)
  message("Dry run passed. No per-sample objects were written.")
  quit(save = "no", status = 0)
}

markers <- read.delim(marker_file, stringsAsFactors = FALSE, check.names = FALSE)
epithelial_subclasses <- c(
  "Basal", "Suprabasal", "Secretory_Goblet", "Glandular_Serous",
  "Ciliated", "Ionocyte", "Tuft"
)
markers$cell_type[markers$cell_type %in% epithelial_subclasses] <- "Epithelial"
markers <- rbind(
  markers,
  data.frame(
    cell_type = c(
      rep("Myeloid", 5), rep("B", 4), rep("Fibroblast", 4),
      rep("Endothelial", 2), rep("Epithelial", 4)
    ),
    gene = c(
      "LST1", "TYROBP", "FCER1G", "AIF1", "CTSS",
      "CD74", "CD22", "CD83", "BANK1",
      "COL3A1", "PDGFRA", "RGS5", "PDGFRB",
      "EMCN", "RAMP2",
      "KRT5", "KRT14", "TP63", "KRT17"
    ),
    stringsAsFactors = FALSE
  )
)
level1_classes <- c(
  "Epithelial", "T_NK", "B", "Plasma", "Myeloid", "Mast",
  "Fibroblast", "Endothelial", "Cycling"
)
markers <- markers[markers$cell_type %in% level1_classes, , drop = FALSE]
markers <- unique(markers[, c("cell_type", "gene"), drop = FALSE])
markers <- markers[!(
  markers$cell_type == "B" & markers$gene %in% c("HLA-DRA", "CD37")
), , drop = FALSE]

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
  out_dir <- file.path(output_dir, sample_id)
  object_file <- file.path(out_dir, "seurat_object.qs")
  if (file.exists(object_file) && !force) {
    message("Skip existing sample (use --force to rebuild): ", sample_id)
    existing <- qs::qread(object_file)
    existing_resolution <- existing@misc$auto_resolution$best_resolution
    summary_rows[[sample_id]] <- data.frame(
      sample_id = sample_id,
      n_cells = ncol(existing),
      best_resolution = existing_resolution,
      n_clusters = length(unique(as.character(existing$course_clusters))),
      n_unknown = sum(as.character(existing$celltype_level1_course) == "Unknown"),
      annotation_source = paste(unique(existing$celltype_level1_course_source), collapse = ","),
      stringsAsFactors = FALSE
    )
    rm(existing)
    gc()
    next
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  message("=== Course Level1 sample: ", sample_id, " ===")

  cells <- colnames(seu_all)[as.character(seu_all$sample_id) == sample_id]
  counts <- np_get_counts(seu_all)[, cells, drop = FALSE]
  meta <- seu_all@meta.data[cells, , drop = FALSE]
  seu <- CreateSeuratObject(counts = counts, meta.data = meta, project = sample_id)
  rm(counts)
  gc()

  if (!identical(colnames(seu), cells)) {
    stop("Cell identity changed while rebuilding sample: ", sample_id)
  }
  seu$sample_id <- sample_id
  seu$condition <- sample_sheet$condition[match(sample_id, sample_sheet$sample_id)]
  seu$celltype_level1_course_input_status <- "fixed_qc_82409"

  set.seed(20260718)
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(
    seu,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  regress_vars <- intersect(c("s_score", "g2m_score"), colnames(seu@meta.data))
  if (length(regress_vars) == 2) {
    seu <- ScaleData(seu, vars.to.regress = regress_vars, verbose = FALSE)
  } else {
    seu <- CellCycleScoring(
      seu,
      s.features = cc.genes.updated.2019$s.genes,
      g2m.features = cc.genes.updated.2019$g2m.genes
    )
    seu <- ScaleData(seu, vars.to.regress = c("S.Score", "G2M.Score"), verbose = FALSE)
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
    Sys.getenv(paste0("NP_COURSE_RESOLUTION_", sample_id), "")
  ))
  if (is.finite(resolution_override)) {
    seu <- FindClusters(
      seu,
      graph.name = "RNA_snn",
      resolution = resolution_override,
      cluster.name = "course_resolution_override",
      random.seed = 20260718,
      verbose = FALSE
    )
    selected_resolution <- resolution_override
    seu$course_clusters <- as.character(seu$course_resolution_override)
  } else {
    seu$course_clusters <- as.character(seu$auto_resolution_clusters)
  }
  seu$seurat_clusters <- factor(seu$course_clusters)
  Idents(seu) <- "course_clusters"

  p_resolution <- ggplot(
    resolution_result$scores,
    aes(x = factor(resolution), y = stability_real)
  ) +
    geom_col(fill = "#4C78A8") +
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

  p_cluster <- DimPlot(seu, reduction = "umap", group.by = "course_clusters", label = TRUE)
  ggsave(
    file.path(out_dir, "umap_course_clusters.png"),
    p_cluster,
    width = 8,
    height = 6,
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
  clusters <- sort(unique(as.character(seu$course_clusters)))
  genes <- unique(sample_markers$gene)
  auc_mat <- build_metric_matrix(roc_df, genes, clusters, "myAUC", 0.5)
  expr_mat <- build_metric_matrix(roc_df, genes, clusters, "pct.1", 0)
  pred <- snapseed_annotate(
    auc_mat,
    expr_mat,
    sample_markers,
    auc_weight = 0.8,
    expr_weight = 0.2
  )
  pred$class[pred$score < 0.7 | is.na(pred$score)] <- "Unknown"
  pred$celltype_level1_course <- np_canonical_level1(pred$class)
  pred$celltype_level1_broad_course <- np_broad_level1(pred$class)

  top_strings <- top_markers %>%
    group_by(cluster) %>%
    summarise(top_markers = paste(gene, collapse = ","), .groups = "drop")
  annotation_template <- merge(
    pred,
    top_strings,
    by.x = "cluster",
    by.y = "cluster",
    all.x = TRUE,
    sort = FALSE
  )
  annotation_template$confidence <- ifelse(
    annotation_template$score >= 0.8,
    "high",
    ifelse(annotation_template$score >= 0.7, "moderate", "low")
  )
  annotation_template$note <- ""

  annotation_file <- file.path(out_dir, "annotation.txt")
  ## ponytail: --force regenerates annotation from snapseed (stale short-script schema breaks here)
  if (force && file.exists(annotation_file)) {
    file.rename(annotation_file, paste0(annotation_file, ".bak_before_force"))
  }
  if (!file.exists(annotation_file)) {
    np_write_tsv(
      annotation_template[, c(
        "cluster", "celltype_level1_course", "celltype_level1_broad_course",
        "confidence", "score", "top_markers", "note"
      )],
      annotation_file
    )
    annotation_source <- "snapseed_course_marker_panel"
    annotation <- annotation_template
  } else {
    annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
    ## accept legacy celltype_level1 column from short-script runs
    if (!"celltype_level1_course" %in% colnames(annotation) &&
        "celltype_level1" %in% colnames(annotation)) {
      annotation$celltype_level1_course <- annotation$celltype_level1
    }
    required <- c("cluster", "celltype_level1_course")
    if (length(setdiff(required, colnames(annotation)))) {
      stop("annotation.txt is missing required columns for ", sample_id)
    }
    annotation$celltype_level1_course <- np_canonical_level1(annotation$celltype_level1_course)
    annotation$celltype_level1_broad_course <- np_broad_level1(annotation$celltype_level1_course)
    annotation_source <- "manual_annotation_txt"
  }

  course_map <- setNames(
    annotation$celltype_level1_course,
    as.character(annotation$cluster)
  )
  broad_map <- setNames(
    annotation$celltype_level1_broad_course,
    as.character(annotation$cluster)
  )
  score_map <- setNames(pred$score, as.character(pred$cluster))
  seu$annotation_marker_pred <- np_canonical_level1(course_map[seu$course_clusters])
  seu$celltype_level1_course <- seu$annotation_marker_pred
  seu$celltype_level1_broad_course <- unname(broad_map[seu$course_clusters])
  seu$celltype_level1_broad_course[
    is.na(seu$celltype_level1_broad_course)
  ] <- "Unknown"
  seu$celltype_level1_course_score <- unname(score_map[seu$course_clusters])
  seu$celltype_level1_course_source <- annotation_source

  p_label <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "celltype_level1_course",
    label = TRUE
  )
  ggsave(
    file.path(out_dir, "umap_celltype_level1_course.png"),
    p_label,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
  )

  marker_genes <- unique(sample_markers$gene)
  marker_genes <- marker_genes[marker_genes %in% rownames(seu)]
  p_panel <- DotPlot(seu, features = marker_genes, group.by = "course_clusters") +
    RotatedAxis() +
    ggtitle(paste(sample_id, "course Level1 marker panel"))
  ggsave(
    file.path(out_dir, "dotplot_level1_marker_panel.png"),
    p_panel,
    width = max(12, length(marker_genes) * 0.22),
    height = max(6, length(clusters) * 0.35),
    dpi = 300,
    bg = "white"
  )

  coords <- Embeddings(seu, reduction = "umap")
  colnames(coords) <- c("UMAP_1_course", "UMAP_2_course")
  seu <- AddMetaData(seu, as.data.frame(coords))
  np_write_tsv(seu@meta.data, file.path(out_dir, "metadata.tsv"), row.names = TRUE)
  np_write_tsv(roc_df, file.path(out_dir, "annotation_marker_pred_roc.tsv"))
  np_write_tsv(pred, file.path(out_dir, "annotation_marker_pred_cluster_scores.tsv"))

  summary_rows[[sample_id]] <- data.frame(
    sample_id = sample_id,
    n_cells = ncol(seu),
    best_resolution = selected_resolution,
    n_clusters = length(clusters),
    n_unknown = sum(seu$celltype_level1_course == "Unknown"),
    annotation_source = annotation_source,
    stringsAsFactors = FALSE
  )

  seu <- np_drop_dense_layers(seu)
  qs::qsave(seu, object_file)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
  message("Saved: ", object_file)
}

if (length(summary_rows)) {
  np_write_tsv(
    do.call(rbind, summary_rows),
    file.path(output_dir, "run_summary.tsv")
  )
}
message("Course per-sample Level1 processing complete: ", output_dir)
