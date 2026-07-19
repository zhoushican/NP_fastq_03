suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

script_file <- sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]]
)
project_dir <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
source(file.path(project_dir, "R/np_course_helpers.R"))

harmony_dir <- normalizePath(
  np_arg_value(
    "--harmony-dir",
    file.path(project_dir, "results/integration/course_level1_82409/harmony")
  ),
  mustWork = FALSE
)
input_file <- normalizePath(
  np_arg_value("--input", file.path(harmony_dir, "seurat_object.qs")),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/annotation/course_level1_82409/integrated_review")
  ),
  mustWork = FALSE
)
epithelial_dir <- normalizePath(
  np_arg_value(
    "--epithelial-outdir",
    file.path(project_dir, "results/annotation/course_level1_82409/epithelial_candidates")
  ),
  mustWork = FALSE
)
reference_file <- normalizePath(
  np_arg_value(
    "--reference",
    file.path(project_dir, "results/qc/filtered_seurat/np_filtered_qc_seurat.rds")
  ),
  mustWork = FALSE
)
annotation_file <- np_arg_value(
  "--annotation-file",
  file.path(output_dir, "annotation_integrated_level1.tsv")
)
template_only <- np_flag_present("--template-only")
expected_cells <- as.integer(Sys.getenv("NP_COURSE_EXPECTED_CELLS", "82409"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(epithelial_dir, recursive = TRUE, showWarnings = FALSE)

seu <- np_load_seurat(input_file)
sample_ids <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE
)$sample_id
np_validate_cell_universe(seu, sample_ids, expected_cells)
if (!"harmony_clusters" %in% colnames(seu@meta.data)) {
  stop("harmony_clusters is missing. Run 14-course_inter_harmony_82409.R first.")
}

majority <- np_cluster_majority(seu$harmony_clusters, seu$celltype_level1_course)
top_markers_file <- file.path(harmony_dir, "harmony_cluster_top_markers.tsv")
top_markers <- read.delim(top_markers_file, stringsAsFactors = FALSE, check.names = FALSE)
top_strings <- top_markers %>%
  group_by(cluster) %>%
  summarise(top_markers = paste(gene, collapse = ","), .groups = "drop")

template <- majority$majority
template$cluster <- as.character(template$cluster)
template$celltype_level1_harmony_support <- np_canonical_level1(template$majority_label)
template$review_status <- "provisional_course_majority"
template$note <- "Review marker panel and top markers before publication use."
template <- merge(template, top_strings, by = "cluster", all.x = TRUE, sort = FALSE)
template <- template[, c(
  "cluster", "celltype_level1_harmony_support",
  "fraction", "cluster_n", "top_markers", "review_status", "note"
)]
names(template)[names(template) == "fraction"] <- "course_majority_fraction"

if (!file.exists(annotation_file)) {
  np_write_tsv(template, annotation_file)
  message("Created integrated Level1 review table: ", annotation_file)
  message("Provisional majority labels are being applied; edit this table and rerun for manual final labels.")
}
if (template_only) {
  message("Template-only run complete. Review the integrated annotation table before extraction.")
  quit(save = "no", status = 0)
}
annotation <- read.delim(annotation_file, stringsAsFactors = FALSE, check.names = FALSE)
required <- c("cluster", "celltype_level1_harmony_support")
missing <- setdiff(required, colnames(annotation))
if (length(missing)) {
  stop("Integrated annotation table is missing: ", paste(missing, collapse = ", "))
}
annotation$celltype_level1_harmony_support <- np_canonical_level1(
  annotation$celltype_level1_harmony_support
)
allowed_level1 <- c(
  "Epithelial", "T_NK", "B_Plasma", "Myeloid", "Mast",
  "Fibroblast_Stromal", "Endothelial", "Cycling_or_Proliferating", "Unknown"
)
if (length(setdiff(unique(annotation$celltype_level1_harmony_support), allowed_level1))) {
  stop("Unexpected celltype_level1_harmony_support values in integrated annotation table.")
}

support_map <- setNames(
  annotation$celltype_level1_harmony_support,
  as.character(annotation$cluster)
)
status_map <- if ("review_status" %in% colnames(annotation)) {
  setNames(annotation$review_status, as.character(annotation$cluster))
} else {
  setNames(rep("manual_review", nrow(annotation)), as.character(annotation$cluster))
}
seu$celltype_level1_harmony_support <- np_canonical_level1(
  support_map[as.character(seu$harmony_clusters)]
)
seu$celltype_level1_harmony_support_source <- unname(
  status_map[as.character(seu$harmony_clusters)]
)

if (!"data" %in% Layers(seu[["RNA"]])) {
  seu <- NormalizeData(seu, verbose = FALSE)
}

# ponytail: a small explicit marker gate prevents whole Harmony clusters from
# being rescued as epithelial solely because they are nearby in the embedding.
epi_markers <- intersect(
  c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN4"),
  rownames(seu)
)
contaminant_markers <- intersect(
  c("PTPRC", "PECAM1", "CLDN5", "EMCN", "COL1A1", "COL1A2", "DCN", "LUM"),
  rownames(seu)
)
rna_data <- LayerData(seu, assay = "RNA", layer = "data")
seu$epithelial_marker_n <- Matrix::colSums(
  rna_data[epi_markers, , drop = FALSE] > 0
)
seu$non_epithelial_marker_n <- Matrix::colSums(
  rna_data[contaminant_markers, , drop = FALSE] > 0
)
strong_epi_evidence <- seu$epithelial_marker_n >= 2 &
  seu$non_epithelial_marker_n == 0

# Cycling is a state, not a lineage. Retain cycling cells only when the
# expression profile is strongly epithelial and has at most one detected
# contaminant marker; epithelial-only integration will resolve their lineage.
cycling_epi_evidence <- seu$epithelial_marker_n >= 3 &
  seu$non_epithelial_marker_n <= 1

course <- np_canonical_level1(seu$celltype_level1_course)
if (!"celltype_level1_course_confidence" %in% colnames(seu@meta.data)) {
  score <- seu$celltype_level1_course_score
  seu$celltype_level1_course_confidence <- ifelse(
    score >= 0.8, "high", ifelse(score >= 0.7, "moderate", "low")
  )
}
support <- seu$celltype_level1_harmony_support
course_low <- course == "Unknown" |
  seu$celltype_level1_course_confidence == "low"
course_epi <- course == "Epithelial"
support_epi <- support == "Epithelial"
cycling_epi <- !course_epi &
  course == "Cycling_or_Proliferating" &
  cycling_epi_evidence
rescue_epi <- !course_epi & !cycling_epi & support_epi & strong_epi_evidence

seu$celltype_level1_final <- course
use_support <- course_low & support != "Unknown"
use_support[support_epi & !strong_epi_evidence] <- FALSE
seu$celltype_level1_final[use_support] <- support[use_support]
seu$celltype_level1_final[rescue_epi | cycling_epi] <- "Epithelial"
seu$level1_annotation <- seu$celltype_level1_final

seu$epithelial_candidate <- course_epi | rescue_epi | cycling_epi
seu$epithelial_candidate_source <- "not_candidate"
seu$epithelial_candidate_source[course_epi & support_epi] <- "both"
seu$epithelial_candidate_source[course_epi & !support_epi] <- "course"
seu$epithelial_candidate_source[rescue_epi] <- "harmony_rescue"
seu$epithelial_candidate_source[cycling_epi] <- "cycling_lineage_rescue"

p <- DimPlot(
  seu,
  reduction = "umap",
  group.by = "celltype_level1_final",
  label = TRUE,
  pt.size = 0.05
)
ggsave(
  file.path(output_dir, "umap_level1_annotation.png"),
  p,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)

level1_counts <- as.data.frame(table(
  sample_id = as.character(seu$sample_id),
  celltype_level1_final = as.character(seu$celltype_level1_final)
))
level1_counts <- level1_counts[level1_counts$Freq > 0, , drop = FALSE]
np_write_tsv(level1_counts, file.path(output_dir, "level1_counts_by_sample.tsv"))
rescue_counts <- as.data.frame(table(
  sample_id = as.character(seu$sample_id),
  epithelial_candidate_source = as.character(seu$epithelial_candidate_source)
))
rescue_counts <- rescue_counts[rescue_counts$Freq > 0, , drop = FALSE]
np_write_tsv(rescue_counts, file.path(output_dir, "epithelial_candidate_source_by_sample.tsv"))
np_write_tsv(seu@meta.data, file.path(output_dir, "metadata_level1.tsv"), row.names = TRUE)

epi_cells <- colnames(seu)[seu$epithelial_candidate]
if (!length(epi_cells)) stop("No cells were labeled Epithelial after integrated review.")
reference <- readRDS(reference_file)
if (!all(epi_cells %in% colnames(reference))) {
  stop("Integrated epithelial cells are not all present in the fixed QC object.")
}
counts <- np_get_counts(reference)[, epi_cells, drop = FALSE]
epi_meta <- reference@meta.data[epi_cells, , drop = FALSE]
integrated_fields <- c(
  "celltype_level1_course", "celltype_level1_course_confidence",
  "celltype_level1_harmony_support", "celltype_level1_final",
  "level1_annotation", "epithelial_candidate",
  "epithelial_candidate_source", "epithelial_marker_n",
  "non_epithelial_marker_n", "harmony_clusters"
)
integrated_fields <- intersect(integrated_fields, colnames(seu@meta.data))
epi_meta[, integrated_fields] <- seu@meta.data[epi_cells, integrated_fields, drop = FALSE]
epi <- CreateSeuratObject(counts = counts, meta.data = epi_meta, project = "NP_epithelial_course")
if (!identical(colnames(epi), epi_cells)) {
  stop("Cell identity changed while rebuilding epithelial candidates.")
}
epi$epithelial_candidate_version <- "course_consistent_82409_v3"

epi_manifest <- as.data.frame(table(
  sample_id = as.character(epi$sample_id),
  condition = as.character(epi$condition)
))
epi_manifest <- epi_manifest[epi_manifest$Freq > 0, , drop = FALSE]
np_write_tsv(epi_manifest, file.path(epithelial_dir, "epithelial_candidate_manifest.tsv"))
np_write_tsv(epi@meta.data, file.path(epithelial_dir, "metadata.tsv"), row.names = TRUE)
qs::qsave(epi, file.path(epithelial_dir, "seurat_object_counts.qs"))

seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object_level1.qs"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Integrated Level1 object saved: ", output_dir)
message("Epithelial candidate object saved: ", epithelial_dir)
message("Epithelial candidates: ", ncol(epi), " / ", expected_cells)
