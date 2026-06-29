#### ---- Attach np_endotype (3-group) to epi_main Seurat objects ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
})

source("../R/np_epi_main_config.R")

cfg <- np_epi_main_config()
sample_map <- fread(cfg$sample_map_file)
stopifnot(all(c("sample_id", "np_endotype") %in% colnames(sample_map)))

endotype_levels <- c("control", "nECRSwNP", "ECRSwNP")
sample_map[, np_endotype := factor(np_endotype, levels = endotype_levels)]

attach_endotype <- function(seu) {
  seu <- repair_epi_main_seurat(seu)
  if (!"sample_id" %in% colnames(seu@meta.data)) {
    stop("sample_id column missing in Seurat metadata.")
  }
  endotype_map <- setNames(as.character(sample_map$np_endotype), sample_map$sample_id)
  endotype_vec <- factor(endotype_map[as.character(seu$sample_id)], levels = endotype_levels)
  if (any(is.na(endotype_vec))) {
    missing_samples <- unique(seu$sample_id[is.na(endotype_vec)])
    stop("Missing np_endotype for samples: ", paste(missing_samples, collapse = ", "))
  }
  names(endotype_vec) <- rownames(seu@meta.data)
  seu <- Seurat::AddMetaData(seu, endotype_vec, col.name = "np_endotype")
  group_vec <- as.character(seu$np_endotype)
  names(group_vec) <- rownames(seu@meta.data)
  seu <- Seurat::AddMetaData(seu, group_vec, col.name = "group")
  if (cfg$celltype_col %in% colnames(seu@meta.data)) {
    ct_vec <- as.character(seu@meta.data[[cfg$celltype_col]])
    names(ct_vec) <- rownames(seu@meta.data)
    seu <- Seurat::AddMetaData(seu, ct_vec, col.name = "celltype")
  }
  seu
}

out_dir <- "../../results/grn/np_epi_main_endotype_qc"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message("Updating cluster_annotation epi_main object ...")
epi <- qs::qread(cfg$input_qs)
epi <- attach_endotype(epi)
qs::qsave(epi, cfg$input_qs)

composition <- as.data.table(epi@meta.data)[, .N, by = .(
  np_endotype, sample_id, epithelial_level2_final
)][order(np_endotype, epithelial_level2_final, -N)]
fwrite(composition, file.path(out_dir, "composition_level2_by_endotype_sample.tsv"), sep = "\t")

composition_summary <- as.data.table(epi@meta.data)[, .N, by = .(np_endotype, epithelial_level2_final)]
composition_summary[, frac := N / sum(N), by = np_endotype]
fwrite(composition_summary[order(np_endotype, -N)], file.path(out_dir, "composition_level2_by_endotype.tsv"), sep = "\t")

message("Composition by np_endotype:")
print(composition_summary[, .(np_endotype, epithelial_level2_final, N, frac = round(frac, 3))][order(np_endotype, -N)])

pyscenic_file <- file.path(cfg$pyscenic_dir, "seurat_object.qs")
if (file.exists(pyscenic_file)) {
  message("Skipping pySCENIC seurat_object.qs metadata sync; ECRSwNP downstream loads epi_main qs directly.")
}

p <- ggplot(as.data.table(epi@meta.data), aes(x = np_endotype, fill = epithelial_level2_final)) +
  geom_bar(position = "fill") +
  labs(x = NULL, y = "Fraction", title = "epi_main level2 by np_endotype") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(out_dir, "bar_level2_by_endotype.png"), p, width = 7, height = 5, dpi = 300)

message("Done. np_endotype attached to epi_main and pySCENIC seurat objects.")
