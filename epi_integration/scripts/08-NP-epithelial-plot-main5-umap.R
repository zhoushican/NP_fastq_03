library(Seurat)
library(ggplot2)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_file <- if (length(file_arg)) {
  sub("^--file=", "", file_arg[[1]])
} else {
  "scripts/08-NP-epithelial-plot-main5-umap.R"
}
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
module_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

object_file <- file.path(
  module_dir, "data/NP_epithelial_integrated/harmony/marker_naming_0725",
  "seurat_object_0725_marker_named.qs"
)
out_dir <- dirname(object_file)

GROUP_MAP <- c(
  Control1 = "control", Control2 = "control", Control3 = "control",
  NP3 = "nECRSwNP", NP5 = "nECRSwNP", NP6 = "nECRSwNP",
  NP1 = "ECRSwNP", NP2 = "ECRSwNP", NP4 = "ECRSwNP"
)
MAIN5_LEVELS <- c("Basal", "Suprabasal", "Secretory", "Glandular", "Ciliated")

save_plot <- function(plot, path, width, height) {
  ggsave(path, plot = plot, width = width, height = height, units = "in", dpi = 300, bg = "white")
  message("Wrote: ", path)
}

if (!file.exists(object_file)) {
  stop("Missing: ", object_file, " — run 07-NP-epithelial-apply-0725-marker-naming.R first.")
}

seu <- qs::qread(object_file)
if (!"epithelial_keep_main5_0725" %in% colnames(seu@meta.data)) {
  stop("Missing epithelial_keep_main5_0725 in object metadata.")
}

seu_main5 <- subset(seu, epithelial_keep_main5_0725 == TRUE)
message("main5 cells: ", ncol(seu_main5), " / ", ncol(seu))

seu_main5$main5_label <- as.character(seu_main5$epithelial_parent_0725)
seu_main5$main5_label[seu_main5$epithelial_subtype_0725 == "Cycling_Basal"] <- "Basal"
seu_main5$main5_label <- factor(seu_main5$main5_label, levels = MAIN5_LEVELS)

sid <- as.character(seu_main5$sample_id)
seu_main5$group <- factor(unname(GROUP_MAP[sid]), levels = c("control", "nECRSwNP", "ECRSwNP"))

p1 <- DimPlot(
  seu_main5, reduction = "umap", group.by = "main5_label",
  label = TRUE, repel = TRUE, pt.size = 0.05, cols = NULL
) + ggtitle("main5 only (Basal includes Cycling_Basal)")
save_plot(p1, file.path(out_dir, "umap_main5_only.png"), 9, 7)

p2 <- DimPlot(
  seu_main5, reduction = "umap", group.by = "main5_label",
  label = FALSE, pt.size = 0.05
) + ggtitle("main5 only")
save_plot(p2, file.path(out_dir, "umap_main5_only_no_label.png"), 9, 7)

p3 <- DimPlot(
  seu_main5, reduction = "umap", group.by = "group",
  pt.size = 0.05
) + ggtitle("main5 cells by ECRS group")
save_plot(p3, file.path(out_dir, "umap_main5_only_by_group.png"), 8, 6)

p4 <- DimPlot(
  seu_main5, reduction = "umap", group.by = "main5_label",
  split.by = "group", label = FALSE, pt.size = 0.03, ncol = 3
) + ggtitle("main5 by ECRS group")
save_plot(p4, file.path(out_dir, "umap_main5_only_split_by_group.png"), 15, 5)

write.table(
  as.data.frame(table(main5 = seu_main5$main5_label, group = seu_main5$group)),
  file.path(out_dir, "main5_only_counts_by_group.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
message("Done.")
