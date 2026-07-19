## DEPRECATED: use NP_fastq course scripts (13-15 / 11-13) + run_course_consistent_82409_v3_ccreg.sh
setwd("scripts")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(data.table)
})
source("../R/integration_helpers.R")

## v3 stage F (reuses existing full-cell Harmony = stages 13-14):
## attach course Level1, spatially review on integrated harmony clusters,
## then extract epithelial candidates via rescue rule:
##   candidate = (reviewed Level1 == Epithelial)
##             UNION (proliferating/ambiguous cell with >=3 epithelial markers and <=1 non-epithelial marker)

harmony_qs <- "../../results/integration/harmony/seurat_object.qs"
level1_tsv <- "../../results/annotation/course_consistent_level1_82409_v3/level1_all_cells.tsv.gz"
out_root <- "../../results/integration/course_consistent_82409_v3"
review_dir <- file.path(out_root, "integrated_review")
cand_dir <- file.path(out_root, "epithelial_candidates")
dir.create(review_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cand_dir, showWarnings = FALSE, recursive = TRUE)

npcs <- 30L
review_res <- 0.6

epi_core <- c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14", "KRT13", "KRT17",
  "TP63", "SERPINB3", "SCGB1A1", "SCGB3A1", "MUC5AC", "MUC5B", "TFF3",
  "FOXJ1", "TPPP3", "CAPS", "PIFO", "LTF", "STATH", "FOXI1", "KRT7", "CLDN4", "CLDN7")
nonepi_core <- c("PTPRC", "CD3D", "CD3E", "TRBC2", "CCL5", "NKG7", "MS4A1", "CD79A",
  "MZB1", "JCHAIN", "PECAM1", "VWF", "CLDN5", "COL1A1", "COL1A2", "DCN", "LUM",
  "TPSAB1", "TPSB2", "CPA3", "PDGFRB")

stopifnot(file.exists(harmony_qs), file.exists(level1_tsv))
message("Loading full-cell Harmony: ", harmony_qs)
seu <- qs::qread(harmony_qs)
DefaultAssay(seu) <- "RNA"
if (inherits(seu[["RNA"]], "Assay5")) seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
message("Full object: ", nrow(seu), " genes x ", ncol(seu), " cells")
stopifnot("harmony" %in% names(seu@reductions))

## attach course Level1 (join by barcode = cell name)
l1 <- fread(level1_tsv)
setkey(l1, barcode)
seu$course_level1 <- l1[colnames(seu), on = "barcode"]$celltype_level1
seu$course_level2 <- l1[colnames(seu), on = "barcode"]$celltype_level2
message("course_level1 NA: ", sum(is.na(seu$course_level1)), " / ", ncol(seu))

## integrated spatial review: recluster on harmony, majority-vote course level1
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:npcs,
  graph.name = c("harmony_nn", "harmony_snn"), verbose = FALSE)
seu <- FindClusters(seu, graph.name = "harmony_snn", resolution = review_res,
  cluster.name = "review_clusters", verbose = FALSE)
seu$review_clusters <- seu@meta.data[["review_clusters"]]
message("review clusters: ", length(unique(seu$review_clusters)))

meta <- as.data.table(seu@meta.data, keep.rownames = "barcode")
majority <- meta[!is.na(course_level1), .N, by = .(review_clusters, course_level1)][
  order(review_clusters, -N)][, .SD[1], by = review_clusters]
setnames(majority, "course_level1", "level1_reviewed")
meta <- merge(meta, majority[, .(review_clusters, level1_reviewed)], by = "review_clusters", all.x = TRUE)
setkey(meta, barcode)
seu$level1_reviewed <- meta[colnames(seu), on = "barcode"]$level1_reviewed

## per-cell marker detection counts (on counts layer)
cm <- GetAssayData(seu, assay = "RNA", layer = "counts")
epi_g <- intersect(epi_core, rownames(cm))
non_g <- intersect(nonepi_core, rownames(cm))
seu$n_epi_markers <- Matrix::colSums(cm[epi_g, , drop = FALSE] > 0)
seu$n_nonepi_markers <- Matrix::colSums(cm[non_g, , drop = FALSE] > 0)
rm(cm); gc()

## candidate rule
base_epi <- seu$level1_reviewed == "Epithelial" & !is.na(seu$level1_reviewed)
ambiguous <- (seu$level1_reviewed %in% c("Cycling_or_Proliferating", "Low_quality_or_Doublet")) |
  (seu$course_level1 == "Epithelial" & seu$level1_reviewed != "Epithelial") |
  is.na(seu$level1_reviewed)
ambiguous[is.na(ambiguous)] <- FALSE
rescue <- ambiguous & (seu$n_epi_markers >= 3) & (seu$n_nonepi_markers <= 1)
seu$is_epithelial_candidate <- base_epi | rescue

message("base_epi: ", sum(base_epi), " | rescued: ", sum(rescue & !base_epi),
  " | candidates: ", sum(seu$is_epithelial_candidate))

## save review outputs
full_meta <- as.data.table(seu@meta.data, keep.rownames = "barcode")
fwrite(full_meta, file.path(review_dir, "cell_metadata_level1.tsv.gz"), sep = "\t")
fwrite(full_meta[, .N, by = level1_reviewed][order(-N)], file.path(review_dir, "level1_reviewed_counts.tsv"), sep = "\t")
fwrite(majority, file.path(review_dir, "review_cluster_majority.tsv"), sep = "\t")

if ("umap" %in% names(seu@reductions)) {
  save_plot(DimPlot(seu, reduction = "umap", group.by = "level1_reviewed", label = TRUE, pt.size = 0.05) +
    ggtitle("Reviewed Level1"), file.path(review_dir, "umap_level1_reviewed.png"), 9, 7)
  save_plot(DimPlot(seu, reduction = "umap", group.by = "is_epithelial_candidate", pt.size = 0.05) +
    ggtitle("Epithelial candidates"), file.path(review_dir, "umap_epithelial_candidates.png"), 9, 7)
}

seu_review <- strip_expression_layers(seu)
qs::qsave(seu_review, file.path(review_dir, "seurat_object_level1.qs"))
rm(seu_review); gc()

## build epithelial candidate counts object (minimal, from counts)
cand_cells <- colnames(seu)[seu$is_epithelial_candidate]
stopifnot(length(cand_cells) > 0)
counts <- GetAssayData(seu, assay = "RNA", layer = "counts")[, cand_cells, drop = FALSE]
cand_meta <- seu@meta.data[cand_cells,
  intersect(c("sample_id", "condition", "n_genes", "n_UMIs", "mito_frac", "nuclear_frac",
    "s_score", "g2m_score", "phase", "doublet_score", "ambient_frac_decontx",
    "course_level1", "course_level2", "level1_reviewed", "n_epi_markers", "n_nonepi_markers"),
    colnames(seu@meta.data)), drop = FALSE]
cand <- CreateSeuratObject(counts = counts, meta.data = cand_meta, project = "NP_epithelial_candidates_v3")
rm(counts, seu); gc()
qs::qsave(cand, file.path(cand_dir, "seurat_object_counts.qs"))

cand_meta_dt <- as.data.table(cand@meta.data, keep.rownames = "barcode")
fwrite(cand_meta_dt[, .(barcode, sample_id, condition, course_level1, level1_reviewed)],
  file.path(cand_dir, "candidate_barcodes.tsv.gz"), sep = "\t")
fwrite(cand_meta_dt[, .N, by = .(sample_id, condition)][order(sample_id)],
  file.path(cand_dir, "candidate_counts_by_sample.tsv"), sep = "\t")
fwrite(data.table(n_candidates = ncol(cand), n_genes = nrow(cand)),
  file.path(cand_dir, "candidate_object_summary.tsv"), sep = "\t")

message("Stage F done. Epithelial candidates: ", ncol(cand))
message("Outputs: ", normalizePath(out_root))
