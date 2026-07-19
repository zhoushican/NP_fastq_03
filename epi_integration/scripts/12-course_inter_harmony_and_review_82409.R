suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(dplyr)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))

input_file <- normalizePath(
  np_arg_value(
    "--input",
    file.path(
      project_dir,
      "results/epi_integration/course_hybrid_82409/no_correction/seurat_object.qs"
    )
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/epi_integration/course_hybrid_82409/harmony")
  ),
  mustWork = FALSE
)
annotation_file <- np_arg_value(
  "--annotation-file",
  file.path(output_dir, "annotation_integrated_epithelial.tsv")
)
template_only <- np_flag_present("--template-only")
## default = ccreg (publication mainline); --no-ccreg = sensitivity v3
no_ccreg <- np_flag_present("--no-ccreg")
resolution <- as.numeric(Sys.getenv("NP_EPI_HARMONY_RESOLUTION", "0.4"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

seu <- np_load_seurat(input_file)
if (!all(c("sample_id", "epithelial_subtype_course") %in% colnames(seu@meta.data))) {
  stop("Required epithelial course metadata is missing.")
}

set.seed(20260718)
seu <- JoinLayers(seu)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
regress_vars <- intersect(c("s_score", "g2m_score"), colnames(seu@meta.data))
if (!no_ccreg && length(regress_vars) == 2) {
  message("ScaleData: regressing ", paste(regress_vars, collapse = ", "), " (v3_ccreg)")
  seu <- ScaleData(seu, vars.to.regress = regress_vars, verbose = FALSE)
} else {
  message("ScaleData: no cell-cycle regression", if (no_ccreg) " (--no-ccreg)" else "")
  seu <- ScaleData(seu, verbose = FALSE)
}
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunHarmony(
  seu,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:30,
  theta = 2,
  verbose = FALSE
)
seu <- RunUMAP(
  seu,
  reduction = "harmony",
  dims = 1:30,
  reduction.name = "umap",
  seed.use = 20260718,
  verbose = FALSE
)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:30, verbose = FALSE)
for (res in c(0.2, 0.4, 0.6, 0.8, 1.0)) {
  seu <- FindClusters(seu, resolution = res, random.seed = 20260718, verbose = FALSE)
}
cluster_col <- paste0("RNA_snn_res.", resolution)
if (!cluster_col %in% colnames(seu@meta.data)) {
  stop("Requested epithelial Harmony cluster column not found: ", cluster_col)
}
seu$epithelial_harmony_clusters <- as.character(seu@meta.data[[cluster_col]])
seu$seurat_clusters <- factor(seu$epithelial_harmony_clusters)
Idents(seu) <- "epithelial_harmony_clusters"

markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0.25,
  verbose = FALSE
)
markers$pct_diff <- markers$pct.1 - markers$pct.2
markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
markers <- markers %>% arrange(cluster, desc(rank_metric))
top_markers <- markers %>% group_by(cluster) %>% slice_head(n = 15) %>% ungroup()
np_write_tsv(markers, file.path(output_dir, "epithelial_harmony_cluster_markers.tsv"))
np_write_tsv(top_markers, file.path(output_dir, "epithelial_harmony_cluster_top_markers.tsv"))

agreement <- np_cluster_majority(
  seu$epithelial_harmony_clusters,
  seu$epithelial_subtype_course
)
np_write_tsv(
  agreement$distribution,
  file.path(output_dir, "course_subtype_distribution_by_harmony_cluster.tsv")
)
top_strings <- top_markers %>%
  group_by(cluster) %>%
  summarise(top_markers = paste(gene, collapse = ","), .groups = "drop")
template <- agreement$majority
template$cluster <- as.character(template$cluster)
template$epithelial_subtype_final <- as.character(template$majority_label)
template$epithelial_parent_final <- np_epithelial_parent(template$epithelial_subtype_final)
template$review_status <- "provisional_course_majority"
template$note <- "Review marker panel and top markers before publication use."
template <- merge(template, top_strings, by = "cluster", all.x = TRUE, sort = FALSE)
template <- template[, c(
  "cluster", "epithelial_subtype_final", "epithelial_parent_final",
  "fraction", "cluster_n", "top_markers", "review_status", "note"
)]
names(template)[names(template) == "fraction"] <- "course_majority_fraction"
if (!file.exists(annotation_file)) {
  np_write_tsv(template, annotation_file)
  message("Created integrated epithelial review table: ", annotation_file)
}
if (template_only) {
  message("Template-only run complete. Review integrated epithelial clusters before final labels.")
  quit(save = "no", status = 0)
}
annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("cluster", "epithelial_subtype_final")
if (length(setdiff(required, colnames(annotation)))) {
  stop("Integrated epithelial annotation table is missing required columns.")
}
annotation$cluster <- as.character(annotation$cluster)
if (anyDuplicated(annotation$cluster)) {
  stop("Integrated epithelial annotation table contains duplicated clusters.")
}
object_clusters <- sort(unique(as.character(seu$epithelial_harmony_clusters)))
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
subtype_map <- setNames(
  annotation$epithelial_subtype_final,
  as.character(annotation$cluster)
)
parent_map <- setNames(
  annotation$epithelial_parent_final,
  as.character(annotation$cluster)
)
status_map <- if ("review_status" %in% colnames(annotation)) {
  setNames(annotation$review_status, as.character(annotation$cluster))
} else {
  setNames(rep("manual_review", nrow(annotation)), as.character(annotation$cluster))
}
seu$epithelial_subtype_final <- unname(
  subtype_map[as.character(seu$epithelial_harmony_clusters)]
)
seu$epithelial_subtype_final[is.na(seu$epithelial_subtype_final)] <- "Unknown"
seu$epithelial_parent_final <- unname(
  parent_map[as.character(seu$epithelial_harmony_clusters)]
)
seu$epithelial_parent_final[is.na(seu$epithelial_parent_final)] <- "Unknown"
seu$epithelial_annotation_source <- unname(
  status_map[as.character(seu$epithelial_harmony_clusters)]
)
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
p_label <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "epithelial_parent_final",
  label = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_epithelial_parent_final.png"),
  p_label,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)

counts_by_sample <- as.data.frame(table(
  sample_id = as.character(seu$sample_id),
  epithelial_parent_final = as.character(seu$epithelial_parent_final)
))
counts_by_sample <- counts_by_sample[counts_by_sample$Freq > 0, , drop = FALSE]
np_write_tsv(counts_by_sample, file.path(output_dir, "epithelial_parent_by_sample.tsv"))
np_write_tsv(seu@meta.data, file.path(output_dir, "metadata.tsv"), row.names = TRUE)

seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object.qs"))
clean <- subset(seu, cells = colnames(seu)[seu$is_epithelial_clean])
qs::qsave(clean, file.path(output_dir, "seurat_object_clean.qs"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Saved integrated course-style epithelial object: ", output_dir)
