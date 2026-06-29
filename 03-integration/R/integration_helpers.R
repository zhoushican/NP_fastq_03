## Shared helpers for 03-integration NP extension scripts (08–11).

save_plot <- function(plot, path, width, height) {
  ggsave(
    filename = path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  message("Wrote: ", path)
}

write_tsv <- function(x, path) {
  data.table::fwrite(as.data.table(x), file = path, sep = "\t", quote = FALSE)
  message("Wrote: ", path)
}

present_genes <- function(object, genes, assay = "RNA") {
  unique(genes[genes %in% rownames(object[[assay]])])
}

res_label <- function(x) {
  gsub("\\.", "_", as.character(x))
}

cluster_col <- function(prefix, res) {
  paste0(prefix, "_res_", res_label(res))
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

panel_to_table <- function(panels, level_name) {
  data.table::rbindlist(lapply(names(panels), function(celltype) {
    data.table(level = level_name, celltype = celltype, gene = panels[[celltype]])
  }))
}

panel_to_table_simple <- function(panels) {
  data.table::rbindlist(lapply(names(panels), function(panel) {
    data.table(panel = panel, gene = panels[[panel]])
  }))
}

contamination_panels <- function() {
  list(
    Suspect_Immune = c(
      "PTPRC", "CD3D", "CD3E", "TRBC1", "TRBC2", "IL7R", "CCL5",
      "NKG7", "GNLY", "MS4A1", "CD79A", "LYZ", "LST1"
    ),
    Suspect_Endothelial = c("PECAM1", "VWF", "EMCN", "CD93", "CLDN5", "ACKR1"),
    Suspect_Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB", "TAGLN", "ACTA2"),
    Suspect_Mast = c("TPSAB1", "TPSB2", "CPA3", "MS4A2"),
    Suspect_Plasma = c("MZB1", "JCHAIN", "IGHG1", "IGLC3", "CD38")
  )
}

epithelial_level2_labels <- function() {
  c(
    "Basal", "Suprabasal", "Secretory", "Glandular_Serous",
    "Ciliated", "Ionocyte", "Tuft", "Cycling"
  )
}

contaminant_level2_labels <- function() {
  names(contamination_panels())
}

is_contaminant_label <- function(x) {
  x %in% contaminant_level2_labels()
}

propose_contamination <- function(cont_panel_scores, min_pct = 0.30) {
  if (is.null(cont_panel_scores) || nrow(cont_panel_scores) == 0) {
    return(list(label = NA_character_, pct = NA_real_, flag = FALSE))
  }
  top <- cont_panel_scores[which.max(panel_pct)]
  flag <- !is.na(top$panel_pct) && top$panel_pct >= min_pct
  list(
    label = if (flag) as.character(top$panel) else NA_character_,
    pct = top$panel_pct,
    flag = flag
  )
}

map_epithelial_proposed <- function(top_panel, second_panel = NA_character_) {
  level2 <- fifelse(
    top_panel == "Squamous_Differentiated", "Suprabasal",
    fifelse(top_panel == "Proliferating", "Cycling",
      fifelse(top_panel == "Secretory_Goblet", "Secretory",
        fifelse(top_panel %in% c("Secretory_Club"), "Secretory", top_panel)))
  )
  level3 <- fifelse(
    top_panel == "Squamous_Differentiated", "Squamous_metaplastic",
    fifelse(top_panel == "Proliferating", "Cycling_Basal",
      fifelse(top_panel == "Secretory_Goblet", "Goblet",
        fifelse(top_panel == "Secretory_Club", "Club", level2)))
  )
  if (!is.na(second_panel) && top_panel == "Secretory_Goblet" && second_panel == "Secretory_Club") {
    level3 <- "Club"
  }
  list(level2 = level2, level3 = level3)
}
