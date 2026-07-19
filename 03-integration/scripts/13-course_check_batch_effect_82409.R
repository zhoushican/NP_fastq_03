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
    file.path(project_dir, "results/annotation/course_level1_82409/per_sample")
  ),
  mustWork = FALSE
)
output_dir <- normalizePath(
  np_arg_value(
    "--outdir",
    file.path(project_dir, "results/integration/course_level1_82409/no_correction")
  ),
  mustWork = FALSE
)
reference_file <- file.path(
  project_dir,
  "results/qc/filtered_seurat/np_filtered_qc_seurat.rds"
)
expected_cells <- as.integer(Sys.getenv("NP_COURSE_EXPECTED_CELLS", "82409"))
dry_run <- np_flag_present("--dry-run")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

object_files <- file.path(input_dir, sample_ids, "seurat_object.qs")
for (i in seq_along(sample_ids)) {
  override <- Sys.getenv(paste0("NP_COURSE_OBJECT_", sample_ids[[i]]), "")
  if (nzchar(override)) object_files[[i]] <- override
}
missing <- sample_ids[!file.exists(object_files)]
if (length(missing)) {
  stop(
    "Missing per-sample course objects: ", paste(missing, collapse = ", "),
    ". Run 02-annotation/scripts/04-np_level1_course_per_sample_82409.R first."
  )
}

seu_list <- lapply(seq_along(sample_ids), function(i) {
  sample_id <- sample_ids[[i]]
  seu <- qs::qread(object_files[[i]])
  if (any(as.character(seu$sample_id) != sample_id)) {
    stop("sample_id mismatch in object: ", sample_id)
  }
  if (!"celltype_level1_course" %in% colnames(seu@meta.data)) {
    stop("celltype_level1_course missing in object: ", sample_id)
  }
  resolution_cols <- grep("^RNA_snn_res\\.", colnames(seu@meta.data), value = TRUE)
  for (column in resolution_cols) seu@meta.data[[column]] <- NULL
  seu
})

all_cells <- unlist(lapply(seu_list, colnames), use.names = FALSE)
if (length(all_cells) != expected_cells || anyDuplicated(all_cells)) {
  stop(
    "Per-sample cell universe failed: n=", length(all_cells),
    ", duplicates=", anyDuplicated(all_cells)
  )
}

reference <- readRDS(reference_file)
np_validate_cell_universe(reference, sample_ids, expected_cells)
missing_from_course <- setdiff(colnames(reference), all_cells)
extra_in_course <- setdiff(all_cells, colnames(reference))
cell_set_check <- data.frame(
  expected_cells = expected_cells,
  per_sample_cells = length(all_cells),
  reference_cells = ncol(reference),
  missing_from_course = length(missing_from_course),
  extra_in_course = length(extra_in_course),
  exact_cell_set_match = !length(missing_from_course) && !length(extra_in_course)
)
np_write_tsv(cell_set_check, file.path(output_dir, "cell_set_check.tsv"))
if (!cell_set_check$exact_cell_set_match) {
  stop("Per-sample objects do not exactly match the fixed QC cell universe.")
}
rm(reference)
gc()

if (dry_run) {
  print(cell_set_check)
  message("Dry run passed. No merged object was written.")
  quit(save = "no", status = 0)
}

message("Merging nine course-labeled objects without changing the cell set.")
seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  merge.data = FALSE,
  merge.dr = FALSE
)
seu <- JoinLayers(seu)
if (!setequal(colnames(seu), all_cells) || ncol(seu) != expected_cells) {
  stop("Merged object changed the fixed cell universe.")
}
rm(seu_list)
gc()

set.seed(20260718)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunUMAP(
  seu,
  reduction = "pca",
  dims = 1:30,
  seed.use = 20260718,
  verbose = FALSE
)

plot_vars <- intersect(
  c(
    "sample_id", "condition", "celltype_level1_course",
    "celltype_level1_broad_course"
  ),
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

composition <- as.data.frame(table(
  sample_id = as.character(seu$sample_id),
  celltype_level1_course = as.character(seu$celltype_level1_course)
))
composition <- composition[composition$Freq > 0, , drop = FALSE]
np_write_tsv(composition, file.path(output_dir, "course_level1_by_sample.tsv"))
np_write_tsv(seu@meta.data, file.path(output_dir, "metadata.tsv"), row.names = TRUE)

seu <- np_drop_dense_layers(seu)
qs::qsave(seu, file.path(output_dir, "seurat_object.qs"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Saved no-correction course object: ", output_dir)
