setwd("scripts")

## NP level1 / epithelial level2 manual annotation on a Harmony-integrated object.
## Course-style workflow: generate dotplots → fill annotation.txt → rerun.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

arg_value <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (!is.na(hit) && hit < length(args)) {
    return(args[[hit + 1]])
  }
  prefix <- paste0(flag, "=")
  hit2 <- grep(paste0("^", prefix), args, value = TRUE)
  if (length(hit2) > 0) {
    return(sub(paste0("^", prefix), "", hit2[[1]]))
  }
  default
}

flag_present <- function(flag) flag %in% args

save_plot <- function(plot, path, width, height) {
  ggsave(filename = path, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  message("Wrote: ", path)
}

write_tsv <- function(x, path) {
  data.table::fwrite(x, file = path, sep = "\t", quote = FALSE)
  message("Wrote: ", path)
}

sort_cluster_ids <- function(x) {
  x <- as.character(x)
  numeric_x <- suppressWarnings(as.numeric(x))
  if (all(!is.na(numeric_x))) {
    return(x[order(numeric_x)])
  }
  sort(x)
}

has_reduction <- function(object, reduction) {
  reduction %in% names(object@reductions)
}

panel_to_table <- function(panels, level_name) {
  data.table::rbindlist(lapply(names(panels), function(celltype) {
    data.table(level = level_name, celltype = celltype, gene = panels[[celltype]])
  }))
}

present_genes <- function(object, genes, assay) {
  genes[genes %in% rownames(object[[assay]])]
}

load_seurat_input <- function(path) {
  if (grepl("\\.qs$", path, ignore.case = TRUE)) {
    return(qs::qread(path))
  }
  readRDS(path)
}

input_file <- normalizePath(
  arg_value("--input-rds", "../../results/integration/harmony/seurat_object.qs"),
  mustWork = FALSE
)
outdir <- normalizePath(
  arg_value("--outdir", "../../results/annotation/level1"),
  mustWork = FALSE
)
prefix <- arg_value("--prefix", "np_level1")
cluster_col <- arg_value("--cluster-col", "seurat_clusters")
assay <- arg_value("--assay", "RNA")
annotation_file <- arg_value(
  "--annotation-file",
  file.path(outdir, "annotation.txt")
)
annotation_tsv <- file.path(outdir, paste0(prefix, "_annotation_template.tsv"))
dry_run <- flag_present("--dry-run")
skip_find_markers <- flag_present("--skip-find-markers")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

level1_panels <- list(
  Epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN4"),
  T_NK = c("PTPRC", "CD3D", "CD3E", "TRBC1", "TRBC2", "IL7R", "CCL5", "NKG7", "GNLY", "KLRD1"),
  B = c("MS4A1", "CD79A", "CD79B", "CD19", "CD37", "HLA-DRA"),
  Plasma = c("JCHAIN", "MZB1", "SDC1", "IGHG1", "IGHA1", "IGKC", "IGLC2"),
  Myeloid = c("LYZ", "S100A8", "S100A9", "CD14", "FCGR3A", "C1QA", "C1QB", "HLA-DRA", "IL1B"),
  Mast = c("TPSAB1", "TPSB2", "CPA3", "HPGD"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "MGP", "TAGLN", "CALD1", "ACTA2", "FGF7"),
  Endothelial = c("PECAM1", "VWF", "CLDN5", "ACKR1", "DARC", "SELE", "SPARCL1"),
  Cycling = c("MKI67", "TOP2A", "UBE2C", "CDC20", "STMN1")
)

epithelial_level2_panels <- list(
  Basal = c("KRT5", "KRT14", "TP63", "KRT15", "S100A2"),
  Suprabasal = c("KRT4", "KRT13", "KRT17", "SERPINB3", "SERPINB4", "KRT6A", "KRT16"),
  Secretory_Goblet = c("SCGB1A1", "SCGB3A1", "MUC5AC", "MUC5B", "TFF3", "CST1"),
  Glandular_Serous = c("LTF", "LYZ", "STATH", "ZG16B", "MUC7"),
  Ciliated = c("FOXJ1", "TPPP3", "PIFO", "CAPS", "C20orf85", "C9orf24"),
  Ionocyte = c("FOXI1", "CFTR", "ASCL3"),
  Tuft = c("POU2F3", "DCLK1", "RGS13", "LRMP")
)

marker_panels <- rbind(
  panel_to_table(level1_panels, "celltype_level1"),
  panel_to_table(epithelial_level2_panels, "epithelial_level2")
)

if (!file.exists(input_file)) {
  stop("Input object not found: ", input_file,
    "\nRun 03-integration/03-inter-harmony.R first or pass --input-rds.")
}

message("Loading: ", input_file)
seu <- load_seurat_input(input_file)
DefaultAssay(seu) <- assay

if (!cluster_col %in% colnames(seu@meta.data)) {
  if ("harmony_clusters" %in% colnames(seu@meta.data)) {
    cluster_col <- "harmony_clusters"
    message("Using harmony_clusters as cluster column.")
  } else {
    stop("Cluster column not found in metadata: ", cluster_col)
  }
}
if (!assay %in% names(seu@assays)) {
  stop("Assay not found: ", assay)
}

if (!"data" %in% Layers(seu[[assay]])) {
  message("No normalized data layer found. Running NormalizeData().")
  seu <- NormalizeData(seu, assay = assay, verbose = FALSE)
}

Idents(seu) <- cluster_col
cluster_ids <- sort_cluster_ids(unique(seu[[cluster_col]][, 1]))

message("Cells: ", ncol(seu))
message("Genes: ", nrow(seu))
message("Clusters: ", length(cluster_ids), " [", paste(cluster_ids, collapse = ", "), "]")

if (dry_run) {
  message("Dry run only. No plots, markers, annotation, or Seurat object were written.")
  quit(save = "no", status = 0)
}

write_tsv(marker_panels, file.path(outdir, paste0(prefix, "_marker_panels.tsv")))

cluster_summary <- as.data.table(seu@meta.data)
cluster_summary[, cluster := as.character(get(cluster_col))]
cluster_counts <- cluster_summary[, .N, by = .(cluster)][order(as.numeric(cluster))]
write_tsv(cluster_counts, file.path(outdir, paste0(prefix, "_cluster_counts.tsv")))

level1_features <- present_genes(seu, unique(unlist(level1_panels)), assay)
if (length(level1_features) > 0) {
  p <- DotPlot(seu, features = level1_features, assay = assay) +
    RotatedAxis() +
    ggtitle("NP level1 marker panel")
  save_plot(
    p,
    file.path(outdir, paste0(prefix, "_dotplot_level1_markers.png")),
    width = max(10, length(level1_features) * 0.25),
    height = max(6, length(cluster_ids) * 0.22)
  )
}

epithelial_features <- present_genes(seu, unique(unlist(epithelial_level2_panels)), assay)
if (length(epithelial_features) > 0) {
  p <- DotPlot(seu, features = epithelial_features, assay = assay) +
    RotatedAxis() +
    ggtitle("NP epithelial level2 marker panel")
  save_plot(
    p,
    file.path(outdir, paste0(prefix, "_dotplot_epithelial_level2_markers.png")),
    width = max(10, length(epithelial_features) * 0.25),
    height = max(6, length(cluster_ids) * 0.22)
  )
}

if (has_reduction(seu, "umap")) {
  p <- DimPlot(seu, reduction = "umap", group.by = cluster_col, label = TRUE) +
    ggtitle("Clusters before level1 annotation")
  save_plot(p, file.path(outdir, paste0(prefix, "_umap_by_cluster.png")), width = 9, height = 7)
}

markers_path <- file.path(outdir, paste0(prefix, "_markers.tsv.gz"))
top_markers_path <- file.path(outdir, paste0(prefix, "_top_markers.tsv"))
top_markers <- NULL

if (!skip_find_markers) {
  message("Running FindAllMarkers(). Use --skip-find-markers to skip this slow step.")
  markers <- FindAllMarkers(
    seu, assay = assay, only.pos = TRUE, min.pct = 0.10,
    logfc.threshold = 0.25, test.use = "wilcox", verbose = FALSE
  )
  markers <- as.data.table(markers)
  markers[, pct_diff := pct.1 - pct.2]
  markers[, rank_metric := pct_diff * -log10(p_val_adj + 1e-300)]
  setorder(markers, cluster, -rank_metric)
  data.table::fwrite(markers, file = markers_path, sep = "\t", quote = FALSE)
  top_markers <- markers[, head(.SD, 10), by = cluster]
  write_tsv(top_markers, top_markers_path)
}

if (is.null(top_markers) && file.exists(top_markers_path)) {
  top_markers <- data.table::fread(top_markers_path)
}

make_template <- function() {
  if (is.null(top_markers)) {
    return(data.table(
      cluster = cluster_ids,
      celltype_level1 = "Unknown",
      celltype_level2 = "Unknown"
    ))
  }
  top_marker_strings <- top_markers[, .(
    top_markers = paste(gene[seq_len(min(.N, 10))], collapse = ",")
  ), by = cluster]
  template <- data.table(cluster = cluster_ids)
  template <- merge(template, top_marker_strings, by = "cluster", all.x = TRUE, sort = FALSE)
  template[, `:=`(celltype_level1 = "Unknown", celltype_level2 = "Unknown")]
  template
}

if (!file.exists(annotation_file)) {
  template <- make_template()
  write.table(
    template[, .(cluster, celltype_level1, celltype_level2)],
    annotation_file,
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write_tsv(template, annotation_tsv)
  message("Fill annotation.txt (course-style), then rerun this script:")
  message(annotation_file)
  quit(save = "no", status = 0)
}

annotation <- as.data.table(read.table(
  annotation_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE
))
required_cols <- c("cluster", "celltype_level1")
if (!"celltype_level2" %in% colnames(annotation)) {
  annotation[, celltype_level2 := "Unknown"]
}
missing_cols <- setdiff(required_cols, colnames(annotation))
if (length(missing_cols) > 0) {
  stop("annotation.txt is missing columns: ", paste(missing_cols, collapse = ", "))
}

annotation[, cluster := as.character(cluster)]
annotation[, celltype_level1 := ifelse(is.na(celltype_level1) | celltype_level1 == "", "Unknown", celltype_level1)]
annotation[, celltype_level2 := ifelse(is.na(celltype_level2) | celltype_level2 == "", "Unknown", celltype_level2)]

allowed_level1 <- c(
  "Epithelial", "T_NK", "B", "Plasma", "Myeloid", "Mast",
  "Fibroblast", "Endothelial", "Cycling", "Low_quality_or_Doublet", "Unknown"
)
bad_labels <- setdiff(unique(annotation$celltype_level1), allowed_level1)
if (length(bad_labels) > 0) {
  stop("Unexpected celltype_level1 label(s): ", paste(bad_labels, collapse = ", "))
}

missing_clusters <- setdiff(cluster_ids, annotation$cluster)
if (length(missing_clusters) > 0) {
  stop("annotation.txt does not include cluster(s): ", paste(missing_clusters, collapse = ", "))
}

if (all(annotation$celltype_level1 == "Unknown")) {
  message("annotation.txt exists but all celltype_level1 labels are Unknown.")
  message("Edit annotation.txt first, then rerun.")
  quit(save = "no", status = 0)
}

level_file <- file.path(outdir, "annotation_levels.txt")
if (!file.exists(level_file)) {
  writeLines(unique(annotation$celltype_level1), level_file)
}
annotation_levels <- readLines(level_file)

level1_map <- setNames(annotation$celltype_level1, annotation$cluster)
level2_map <- setNames(annotation$celltype_level2, annotation$cluster)
cell_clusters <- as.character(seu[[cluster_col]][, 1])
seu$celltype_level1 <- factor(unname(level1_map[cell_clusters]), levels = annotation_levels)
seu$celltype_level2 <- unname(level2_map[cell_clusters])
seu$celltype_level1[is.na(seu$celltype_level1)] <- "Unknown"
seu$celltype_level2[is.na(seu$celltype_level2)] <- "Unknown"

if (has_reduction(seu, "umap")) {
  p <- DimPlot(seu, reduction = "umap", group.by = "celltype_level1", label = TRUE) +
    ggtitle("NP celltype_level1")
  save_plot(p, file.path(outdir, paste0(prefix, "_umap_by_celltype_level1.png")), width = 9, height = 7)
}

annotated_qs <- file.path(outdir, paste0(prefix, "_annotated_seurat.qs"))
seu[["RNA"]]@layers$scale.data <- NULL
seu[["RNA"]]@layers$data <- NULL
qs::qsave(seu, annotated_qs)
message("Wrote: ", annotated_qs)

write.table(seu@meta.data, file.path(outdir, "metadata.tsv"),
  sep = "\t", quote = FALSE, row.names = TRUE
)

sink(file.path(outdir, paste0(prefix, "_sessionInfo.txt")))
print(sessionInfo())
sink()
