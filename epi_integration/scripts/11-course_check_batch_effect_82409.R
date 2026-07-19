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

sample_sheet <- read.delim(
  file.path(project_dir, "metadata/samples.tsv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
sample_ids <- sample_sheet$sample_id
input_dir <- normalizePath(
  np_arg_value(
    "--input-dir",
    file.path(project_dir, "results/epi_annotation/course_hybrid_82409/per_sample")
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/epi_integration/course_hybrid_82409/no_correction")
  ),
  mustWork = FALSE
)
candidate_file <- normalizePath(
  np_arg_value(
    "--candidate",
    file.path(
      project_dir,
      "results/annotation/course_level1_82409/epithelial_candidates/seurat_object_counts.qs"
    )
  ),
  mustWork = FALSE
)
dry_run <- np_flag_present("--dry-run")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

object_files <- file.path(input_dir, sample_ids, "seurat_object.qs")
for (i in seq_along(sample_ids)) {
  override <- Sys.getenv(paste0("NP_EPI_OBJECT_", sample_ids[[i]]), "")
  if (nzchar(override)) object_files[[i]] <- override
}
missing <- sample_ids[!file.exists(object_files)]
if (length(missing)) {
  stop("Missing epithelial per-sample objects: ", paste(missing, collapse = ", "))
}
seu_list <- lapply(seq_along(sample_ids), function(i) {
  seu <- qs::qread(object_files[[i]])
  if (!"epithelial_subtype_course" %in% colnames(seu@meta.data)) {
    stop("epithelial_subtype_course missing for ", sample_ids[[i]])
  }
  resolution_cols <- grep("^RNA_snn_res\\.", colnames(seu@meta.data), value = TRUE)
  for (column in resolution_cols) seu@meta.data[[column]] <- NULL
  seu
})

course_cells <- unlist(lapply(seu_list, colnames), use.names = FALSE)
candidate <- qs::qread(candidate_file)
candidate_cells <- colnames(candidate)
cell_set_check <- data.frame(
  candidate_cells = length(candidate_cells),
  course_cells = length(course_cells),
  missing_from_course = length(setdiff(candidate_cells, course_cells)),
  extra_in_course = length(setdiff(course_cells, candidate_cells)),
  duplicate_course_cells = anyDuplicated(course_cells),
  exact_cell_set_match = setequal(candidate_cells, course_cells) &&
    !anyDuplicated(course_cells)
)
np_write_tsv(cell_set_check, file.path(output_dir, "cell_set_check.tsv"))
if (!cell_set_check$exact_cell_set_match) {
  stop("Epithelial per-sample objects do not match the integrated Level1 candidate set.")
}
rm(candidate)
gc()
if (dry_run) {
  print(cell_set_check)
  message("Dry run passed. No merged epithelial object was written.")
  quit(save = "no", status = 0)
}

seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  merge.data = FALSE,
  merge.dr = FALSE
)
seu <- JoinLayers(seu)
rm(seu_list)
gc()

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
seu <- RunUMAP(seu, reduction = "pca", dims = 1:30, seed.use = 20260718, verbose = FALSE)

plot_vars <- intersect(
  c("sample_id", "condition", "epithelial_subtype_course", "epithelial_parent_course"),
  colnames(seu@meta.data)
)
p <- DimPlot(seu, reduction = "umap", group.by = plot_vars, ncol = 1, pt.size = 0.05)
ggsave(
  file.path(output_dir, "check_batch_effect_no_correction.png"),
  p,
  width = 8,
  height = max(6, length(plot_vars) * 5),
  dpi = 300,
  bg = "white"
)
np_write_tsv(seu@meta.data, file.path(output_dir, "metadata.tsv"), row.names = TRUE)
seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object.qs"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Saved epithelial no-correction object: ", output_dir)
