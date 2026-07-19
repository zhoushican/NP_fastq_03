suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))

object_file <- normalizePath(
  np_arg_value("--object", ""),
  mustWork = TRUE
)
annotation_file <- normalizePath(
  np_arg_value("--annotation-file", ""),
  mustWork = TRUE
)
candidate_file <- normalizePath(
  np_arg_value("--candidate", ""),
  mustWork = TRUE
)
per_sample_dir <- normalizePath(
  np_arg_value("--per-sample-dir", ""),
  mustWork = TRUE
)
output_dir <- normalizePath(
  np_arg_value("--outdir", dirname(object_file)),
  mustWork = FALSE
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sample_sheet <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_ids <- sample_sheet$sample_id
seu <- qs::qread(object_file)
candidate <- qs::qread(candidate_file)
if (anyDuplicated(colnames(seu)) || anyDuplicated(colnames(candidate))) {
  stop("Duplicated cell names detected in integrated or candidate object.")
}
if (!setequal(colnames(seu), colnames(candidate))) {
  stop("Integrated object does not exactly match the Level1 epithelial candidate set.")
}

level1_columns <- intersect(
  c(
    "celltype_level1_course", "celltype_level1_course_confidence",
    "celltype_level1_harmony_support", "celltype_level1_final",
    "level1_annotation", "epithelial_candidate", "epithelial_candidate_source",
    "epithelial_marker_n", "non_epithelial_marker_n", "harmony_clusters",
    "epithelial_candidate_version"
  ),
  colnames(candidate@meta.data)
)
for (column in level1_columns) {
  seu@meta.data[[column]] <- candidate@meta.data[colnames(seu), column]
}

object_files <- file.path(per_sample_dir, sample_ids, "seurat_object.qs")
missing_files <- sample_ids[!file.exists(object_files)]
if (length(missing_files)) {
  stop("Missing per-sample epithelial objects: ", paste(missing_files, collapse = ", "))
}
sample_objects <- lapply(object_files, qs::qread)
sample_cells <- unlist(lapply(sample_objects, colnames), use.names = FALSE)
if (anyDuplicated(sample_cells) || !setequal(sample_cells, colnames(seu))) {
  stop("Per-sample epithelial objects do not exactly match the integrated object.")
}
sample_meta <- dplyr::bind_rows(lapply(sample_objects, function(x) {
  meta <- x@meta.data
  meta$.cell_id_sync <- rownames(meta)
  meta
}))
if (anyDuplicated(sample_meta$.cell_id_sync)) {
  stop("Duplicated cell IDs detected while combining per-sample metadata.")
}
rownames(sample_meta) <- sample_meta$.cell_id_sync
sample_meta$.cell_id_sync <- NULL
course_columns <- intersect(
  c(
    "epithelial_annotation_input_status", "auto_resolution_clusters",
    "epithelial_course_clusters", "epithelial_subtype_course",
    "epithelial_parent_course", "epithelial_subtype_course_score",
    "epithelial_subtype_course_source",
    "epithelial_subtype_course_before_manual",
    "epithelial_parent_course_before_manual", "epithelial_resolution_override"
  ),
  colnames(sample_meta)
)
for (column in course_columns) {
  seu@meta.data[[column]] <- sample_meta[colnames(seu), column]
}
rm(candidate, sample_objects, sample_meta)
gc()

cluster_column <- "epithelial_harmony_clusters"
if (!cluster_column %in% colnames(seu@meta.data)) {
  stop(cluster_column, " is missing from the integrated object.")
}
annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("cluster", "epithelial_subtype_final")
if (!all(required %in% colnames(annotation))) {
  stop("Integrated annotation table is missing required columns.")
}
annotation$cluster <- as.character(annotation$cluster)
if (anyDuplicated(annotation$cluster)) {
  stop("Integrated annotation table contains duplicated cluster rows.")
}
object_clusters <- sort(unique(as.character(seu@meta.data[[cluster_column]])))
missing_clusters <- setdiff(object_clusters, annotation$cluster)
extra_clusters <- setdiff(annotation$cluster, object_clusters)
if (length(missing_clusters) || length(extra_clusters)) {
  stop(
    "Integrated annotation cluster mismatch; missing: ",
    paste(missing_clusters, collapse = ","),
    "; extra: ", paste(extra_clusters, collapse = ",")
  )
}

annotation$epithelial_parent_final <- np_epithelial_parent(
  annotation$epithelial_subtype_final
)
subtype_map <- setNames(annotation$epithelial_subtype_final, annotation$cluster)
parent_map <- setNames(annotation$epithelial_parent_final, annotation$cluster)
if ("review_status" %in% colnames(annotation)) {
  status_map <- setNames(annotation$review_status, annotation$cluster)
} else {
  status_map <- setNames(rep("manual_review", nrow(annotation)), annotation$cluster)
}
cell_clusters <- as.character(seu@meta.data[[cluster_column]])
seu$epithelial_subtype_final <- unname(subtype_map[cell_clusters])
seu$epithelial_parent_final <- unname(parent_map[cell_clusters])
seu$epithelial_annotation_source <- unname(status_map[cell_clusters])
seu$is_epithelial_clean <- !seu$epithelial_parent_final %in% c(
  "Exclude", "Epithelial_unresolved", "Unknown"
)

plot_vars <- intersect(
  c(
    "epithelial_harmony_clusters", "sample_id", "condition",
    "epithelial_subtype_course", "epithelial_subtype_final",
    "epithelial_parent_final"
  ),
  colnames(seu@meta.data)
)
p <- DimPlot(seu, reduction = "umap", group.by = plot_vars, ncol = 1, pt.size = 0.05)
ggsave(
  file.path(output_dir, "check_batch_effect_and_epithelial_annotation.png"),
  p,
  width = 8,
  height = max(7, length(plot_vars) * 5),
  dpi = 300,
  bg = "white"
)
p_parent <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "epithelial_parent_final",
  label = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_epithelial_parent_final.png"),
  p_parent,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)
p_subtype <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "epithelial_subtype_final",
  label = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_epithelial_subtype_final.png"),
  p_subtype,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

counts_by_sample <- as.data.frame(table(
  sample_id = as.character(seu$sample_id),
  epithelial_parent_final = as.character(seu$epithelial_parent_final)
))
counts_by_sample <- counts_by_sample[counts_by_sample$Freq > 0, , drop = FALSE]
np_write_tsv(counts_by_sample, file.path(output_dir, "epithelial_parent_by_sample.tsv"))
subtype_counts <- as.data.frame(table(
  epithelial_subtype_final = as.character(seu$epithelial_subtype_final)
))
subtype_counts <- subtype_counts[subtype_counts$Freq > 0, , drop = FALSE]
np_write_tsv(subtype_counts, file.path(output_dir, "epithelial_subtype_final_counts.tsv"))
np_write_tsv(seu@meta.data, file.path(output_dir, "metadata.tsv"), row.names = TRUE)

seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object.qs"))
clean_cells <- colnames(seu)[as.logical(seu$is_epithelial_clean)]
clean <- subset(seu, cells = clean_cells)
p_parent_clean <- DimPlot(
  clean,
  reduction = "umap",
  group.by = "epithelial_parent_final",
  cells = colnames(clean),
  label = TRUE,
  repel = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_epithelial_parent_clean.png"),
  p_parent_clean,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)
p_clean <- DimPlot(
  clean,
  reduction = "umap",
  group.by = "epithelial_subtype_final",
  cells = colnames(clean),
  label = TRUE,
  repel = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_epithelial_subtype_clean.png"),
  p_clean,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)
qs::qsave(clean, file.path(output_dir, "seurat_object_clean.qs"))
summary_table <- data.frame(
  candidate_cells = ncol(seu),
  clean_cells = ncol(clean),
  excluded_cells = ncol(seu) - ncol(clean),
  unknown_final = sum(as.character(seu$epithelial_subtype_final) == "Unknown"),
  unresolved_final = sum(
    as.character(seu$epithelial_parent_final) == "Epithelial_unresolved"
  ),
  exact_candidate_match = setequal(colnames(seu), sample_cells),
  stringsAsFactors = FALSE
)
np_write_tsv(summary_table, file.path(output_dir, "integrated_annotation_summary.tsv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Applied integrated epithelial annotation: ", output_dir)
