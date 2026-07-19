library(Seurat)
library(ggplot2)
library(dplyr)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_file <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  "scripts/06-NP-epithelial-review-unknown-clusters.R"
}
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
module_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
project_dir <- normalizePath(file.path(module_dir, ".."), mustWork = TRUE)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(prefix, default) {
  hit <- grep(paste0("^", prefix, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^", prefix, "="), "", hit[[1]]) else default
}

npcs <- as.integer(get_arg("--npcs", "30"))
resolution <- as.numeric(get_arg("--resolution", "0.6"))
min_pct <- as.numeric(get_arg("--min-pct", "0.20"))
logfc_threshold <- as.numeric(get_arg("--logfc", "0.25"))
top_n <- as.integer(get_arg("--top-n", "20"))
force_markers <- "--force-markers" %in% args

integration_root <- Sys.getenv(
  "NP_EPI_INT_ROOT",
  file.path(project_dir, "results/epi_integration/NP_epithelial_integrated")
)
harmony_dir <- file.path(integration_root, "harmony")
object_file <- file.path(harmony_dir, "seurat_object.qs")
out_dir <- file.path(harmony_dir, "marker_review")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(object_file)) {
  stop("Missing Harmony epithelial object: ", object_file)
}

write_tsv <- function(x, path) {
  write.table(as.data.frame(x), file = path, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Wrote: ", path)
}

save_plot <- function(plot, path, width, height) {
  ggsave(path, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  message("Wrote: ", path)
}

strip_expression_layers <- function(object, assay = "RNA") {
  if ("data" %in% Layers(object[[assay]])) {
    object[[assay]]@layers$data <- NULL
  }
  if ("scale.data" %in% Layers(object[[assay]])) {
    object[[assay]]@layers$scale.data <- NULL
  }
  object
}

message("Reading: ", object_file)
seu <- qs::qread(object_file)
DefaultAssay(seu) <- "RNA"

required_meta <- c("sample_id", "condition", "epithelial_subtype")
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta)) {
  stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
}
if (!"harmony" %in% names(seu@reductions)) {
  stop("Harmony reduction not found in object.")
}

if (!"data" %in% Layers(seu[["RNA"]])) {
  seu <- NormalizeData(seu)
}

message("Building Harmony neighbor graph and clusters at resolution ", resolution)
seu <- FindNeighbors(
  seu,
  reduction = "harmony",
  dims = seq_len(npcs),
  graph.name = c("epithelial_harmony_nn", "epithelial_harmony_snn")
)
seu <- FindClusters(
  seu,
  graph.name = "epithelial_harmony_snn",
  resolution = resolution
)

cluster_col <- paste0("epithelial_harmony_snn_res.", resolution)
if (!cluster_col %in% colnames(seu@meta.data)) {
  cluster_col <- tail(grep("^epithelial_harmony_snn_res", colnames(seu@meta.data), value = TRUE), 1)
}
if (!length(cluster_col)) {
  cluster_col <- "seurat_clusters"
}
seu$epithelial_harmony_clusters <- as.character(seu@meta.data[[cluster_col]])
seu$unknown_status <- ifelse(
  as.character(seu$epithelial_subtype) == "Unknown",
  "Unknown",
  "Annotated"
)

meta <- seu@meta.data
meta$cell_barcode <- rownames(meta)

cluster_label_counts <- meta %>%
  count(epithelial_harmony_clusters, epithelial_subtype, name = "n_cells") %>%
  group_by(epithelial_harmony_clusters) %>%
  mutate(
    cluster_total = sum(n_cells),
    frac = n_cells / cluster_total,
    is_majority = n_cells == max(n_cells)
  ) %>%
  arrange(as.numeric(epithelial_harmony_clusters), desc(n_cells)) %>%
  ungroup()
write_tsv(cluster_label_counts, file.path(out_dir, "harmony_cluster_label_composition.tsv"))

cluster_sample_counts <- meta %>%
  count(epithelial_harmony_clusters, condition, sample_id, name = "n_cells") %>%
  group_by(epithelial_harmony_clusters) %>%
  mutate(cluster_total = sum(n_cells), frac = n_cells / cluster_total) %>%
  arrange(as.numeric(epithelial_harmony_clusters), condition, sample_id) %>%
  ungroup()
write_tsv(cluster_sample_counts, file.path(out_dir, "harmony_cluster_sample_composition.tsv"))

unknown_summary <- cluster_label_counts %>%
  filter(epithelial_subtype == "Unknown") %>%
  transmute(
    epithelial_harmony_clusters,
    unknown_n = n_cells,
    cluster_total,
    unknown_frac = frac
  ) %>%
  arrange(desc(unknown_n), desc(unknown_frac))
write_tsv(unknown_summary, file.path(out_dir, "unknown_cells_by_harmony_cluster.tsv"))

unknown_clusters <- as.character(unknown_summary$epithelial_harmony_clusters)
unknown_majority_clusters <- cluster_label_counts %>%
  filter(is_majority, epithelial_subtype == "Unknown") %>%
  pull(epithelial_harmony_clusters) %>%
  as.character()

writeLines(
  c(
    paste0("cells\t", ncol(seu)),
    paste0("features\t", nrow(seu)),
    paste0("samples\t", length(unique(seu$sample_id))),
    paste0("resolution\t", resolution),
    paste0("clusters\t", length(unique(seu$epithelial_harmony_clusters))),
    paste0("unknown_cells\t", sum(seu$unknown_status == "Unknown")),
    paste0("unknown_clusters_any\t", paste(unknown_clusters, collapse = ",")),
    paste0("unknown_clusters_majority\t", paste(unknown_majority_clusters, collapse = ","))
  ),
  file.path(out_dir, "review_summary.txt")
)

Idents(seu) <- "epithelial_harmony_clusters"

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_harmony_clusters", label = TRUE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_by_harmony_cluster.png"), 9, 7)

p <- DimPlot(seu, reduction = "umap", group.by = "epithelial_subtype", label = TRUE, pt.size = 0.05)
save_plot(p, file.path(out_dir, "umap_by_epithelial_subtype_current.png"), 9, 7)

p <- DimPlot(seu, reduction = "umap", group.by = "unknown_status", pt.size = 0.05) +
  scale_color_manual(values = c(Annotated = "grey80", Unknown = "#d73027"))
save_plot(p, file.path(out_dir, "umap_highlight_unknown_cells.png"), 8, 6)

marker_file <- file.path(project_dir, "epi_annotation/data/NP_epithelial_markers.tsv")
marker_panel <- read.delim(marker_file, stringsAsFactors = FALSE, check.names = FALSE)
marker_panel$gene <- toupper(marker_panel$gene)
marker_genes <- unique(marker_panel$gene)
marker_genes <- marker_genes[marker_genes %in% rownames(seu)]

if (length(marker_genes)) {
  p <- DotPlot(seu, features = marker_genes, group.by = "epithelial_harmony_clusters") +
    RotatedAxis()
  save_plot(
    p,
    file.path(out_dir, "dotplot_epithelial_markers_by_harmony_cluster.png"),
    max(12, length(marker_genes) * 0.22),
    max(6, length(unique(seu$epithelial_harmony_clusters)) * 0.35)
  )
}

feature_genes <- c(
  "KRT5", "KRT14", "KRT15", "TP63", "KRT6A", "KRT13", "KRT17",
  "SCGB1A1", "SCGB3A1", "MUC1", "MUC5AC", "MUC5B", "TFF3", "AGR2",
  "LTF", "LYZ", "STATH", "BPIFA1", "FOXJ1", "PIFO", "TPPP3", "RSPH1",
  "FOXI1", "CFTR", "POU2F3", "TRPM5", "SAA1", "CXCL8", "MKI67", "TOP2A"
)
feature_genes <- feature_genes[feature_genes %in% rownames(seu)]
if (length(feature_genes)) {
  p <- FeaturePlot(seu, features = feature_genes, ncol = 5, pt.size = 0.05)
  save_plot(
    p,
    file.path(out_dir, "featureplot_canonical_epithelial_markers.png"),
    18,
    max(6, ceiling(length(feature_genes) / 5) * 3)
  )
}

markers_file <- file.path(out_dir, "harmony_cluster_markers.tsv")
top_markers_file <- file.path(out_dir, "harmony_cluster_top_markers.tsv")
unknown_top_markers_file <- file.path(out_dir, "unknown_harmony_cluster_top_markers.tsv")

if (!force_markers && file.exists(markers_file) && file.exists(top_markers_file)) {
  message("Using existing marker tables. Pass --force-markers to recompute.")
  markers <- read.delim(markers_file, stringsAsFactors = FALSE, check.names = FALSE)
  top_markers <- read.delim(top_markers_file, stringsAsFactors = FALSE, check.names = FALSE)
} else {
  message("Finding markers for Harmony epithelial clusters")
  markers <- FindAllMarkers(
    seu,
    only.pos = TRUE,
    min.pct = min_pct,
    logfc.threshold = logfc_threshold
  )
  markers$pct_diff <- markers$pct.1 - markers$pct.2
  markers$rank_metric <- markers$pct_diff * -log10(markers$p_val_adj + 1e-300)
  markers <- markers %>%
    arrange(as.numeric(as.character(cluster)), desc(rank_metric), p_val_adj)
  write_tsv(markers, markers_file)

  top_markers <- markers %>%
    group_by(cluster) %>%
    arrange(desc(rank_metric), .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    ungroup()
  write_tsv(top_markers, top_markers_file)
}

unknown_top_markers <- top_markers %>%
  filter(as.character(cluster) %in% unknown_clusters)
write_tsv(unknown_top_markers, unknown_top_markers_file)

score_one_cluster <- function(cluster_id) {
  genes <- unknown_top_markers %>%
    filter(as.character(cluster) == as.character(cluster_id)) %>%
    arrange(desc(rank_metric)) %>%
    pull(gene) %>%
    toupper()
  genes <- unique(genes)

  scores <- marker_panel %>%
    group_by(epithelial_subtype) %>%
    summarise(
      score = sum(gene %in% genes),
      matched_markers = paste(intersect(gene, genes), collapse = ","),
      .groups = "drop"
    ) %>%
    arrange(desc(score), epithelial_subtype)

  best <- scores[1, , drop = FALSE]
  if (!nrow(best) || is.na(best$score) || best$score == 0) {
    best_label <- "Needs_manual_review"
    best_score <- 0
    matched <- ""
  } else {
    best_label <- best$epithelial_subtype
    best_score <- best$score
    matched <- best$matched_markers
  }

  current <- cluster_label_counts %>%
    filter(epithelial_harmony_clusters == as.character(cluster_id)) %>%
    arrange(desc(n_cells)) %>%
    slice_head(n = 1)
  unknown <- unknown_summary %>%
    filter(epithelial_harmony_clusters == as.character(cluster_id))

  data.frame(
    epithelial_harmony_clusters = as.character(cluster_id),
    current_majority_label = current$epithelial_subtype,
    current_majority_frac = current$frac,
    unknown_n = ifelse(nrow(unknown), unknown$unknown_n, 0),
    unknown_frac = ifelse(nrow(unknown), unknown$unknown_frac, 0),
    suggested_subtype = best_label,
    marker_score = best_score,
    matched_markers = matched,
    top_markers = paste(head(genes, 10), collapse = ","),
    stringsAsFactors = FALSE
  )
}

if (length(unknown_clusters)) {
  suggestions <- bind_rows(lapply(unknown_clusters, score_one_cluster)) %>%
    arrange(desc(unknown_n), desc(marker_score))
  write_tsv(suggestions, file.path(out_dir, "unknown_cluster_marker_suggestions.tsv"))

  classify_unknown_cluster <- function(row) {
    marker_text <- toupper(paste(row[["top_markers"]], row[["matched_markers"]], collapse = ","))
    has_any <- function(markers) any(vapply(markers, grepl, logical(1), x = marker_text, fixed = TRUE))

    if (has_any(c("PTPRC", "CD3D", "CD3E", "TRBC2", "CCL5", "CD52", "CXCR4"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "Immune_T_NK_like",
        review_reason = "top markers include T/NK immune genes"
      ))
    }
    if (has_any(c("IL1B", "AIF1", "TYROBP", "FCER1G", "LST1", "MNDA"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "Immune_myeloid_like",
        review_reason = "top markers include myeloid immune genes"
      ))
    }
    if (has_any(c("JCHAIN", "MZB1", "CD79A", "IGHG1", "IGKC", "IGLC2"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "B_Plasma_like",
        review_reason = "top markers include B/plasma genes"
      ))
    }
    if (has_any(c("TPSB2", "TPSAB1", "CPA3", "MS4A2", "HDC"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "Mast_like",
        review_reason = "top markers include mast cell genes"
      ))
    }
    if (has_any(c("COL1A2", "COL3A1", "PDGFRB", "PRRX1", "AEBP1", "BGN"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "Fibroblast_Stromal_like",
        review_reason = "top markers include stromal/pericyte genes"
      ))
    }
    if (has_any(c("PECAM1", "CLDN5", "EMCN", "CLEC14A", "RAMP2", "ADGRL4"))) {
      return(c(
        review_action = "exclude_suspect_non_epithelial",
        proposed_label = "Endothelial_like",
        review_reason = "top markers include endothelial genes"
      ))
    }
    marker_score <- as.numeric(row[["marker_score"]])
    unknown_frac <- as.numeric(row[["unknown_frac"]])
    current_majority_label <- row[["current_majority_label"]]
    suggested_subtype <- row[["suggested_subtype"]]

    if (marker_score >= 2) {
      return(c(
        review_action = "relabel_candidate",
        proposed_label = suggested_subtype,
        review_reason = paste0("epithelial marker score=", marker_score)
      ))
    }
    if (current_majority_label != "Unknown" && unknown_frac < 0.2) {
      return(c(
        review_action = "minor_unknown_keep_current_majority",
        proposed_label = current_majority_label,
        review_reason = "Unknown is a small minority in an annotated cluster"
      ))
    }
    c(
      review_action = "manual_review",
      proposed_label = suggested_subtype,
      review_reason = "weak or ambiguous epithelial marker support"
    )
  }

  review_calls <- lapply(seq_len(nrow(suggestions)), function(i) {
    classify_unknown_cluster(suggestions[i, , drop = FALSE])
  })
  manual_review <- bind_cols(
    suggestions,
    as.data.frame(do.call(rbind, review_calls), stringsAsFactors = FALSE)
  ) %>%
    arrange(
      factor(review_action, levels = c(
        "exclude_suspect_non_epithelial",
        "manual_review",
        "relabel_candidate",
        "minor_unknown_keep_current_majority"
      )),
      desc(unknown_n)
    )
  write_tsv(manual_review, file.path(out_dir, "unknown_cluster_manual_review_priority.tsv"))

  unknown_features <- unique(unknown_top_markers$gene)
  unknown_features <- head(unknown_features[unknown_features %in% rownames(seu)], 60)
  if (length(unknown_features)) {
    seu_unknown_clusters <- subset(seu, subset = epithelial_harmony_clusters %in% unknown_clusters)
    p <- DotPlot(seu_unknown_clusters, features = unknown_features, group.by = "epithelial_harmony_clusters") +
      RotatedAxis()
    save_plot(
      p,
      file.path(out_dir, "dotplot_unknown_cluster_top_markers.png"),
      max(12, length(unknown_features) * 0.24),
      max(5, length(unknown_clusters) * 0.35)
    )
  }
} else {
  write_tsv(data.frame(), file.path(out_dir, "unknown_cluster_marker_suggestions.tsv"))
}

meta_out <- seu@meta.data
factor_cols <- vapply(meta_out, is.factor, FUN.VALUE = logical(1))
if (any(factor_cols)) {
  meta_out[factor_cols] <- lapply(meta_out[factor_cols], as.character)
}
meta_out$cell_barcode <- rownames(meta_out)
meta_out <- meta_out[, c("cell_barcode", setdiff(colnames(meta_out), "cell_barcode"))]
write_tsv(meta_out, file.path(out_dir, "cell_metadata_with_review_clusters.tsv"))

seu_to_save <- strip_expression_layers(seu)
qs::qsave(seu_to_save, file.path(out_dir, "seurat_object_with_review_clusters.qs"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("Done. Review outputs under: ", normalizePath(out_dir, mustWork = FALSE))
