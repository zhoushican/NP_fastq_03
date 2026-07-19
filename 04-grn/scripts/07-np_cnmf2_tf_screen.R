## NP epithelial: cNMF program 2 → TF screen (sc06 04-hypothesis_driven_partIII 同构)
##
## 回顾：靶细胞 Basal；分子表型 cnmf_2 usage↑ in ECRSwNP
## Q1: ECRS 中哪类上皮 program 变化最大？ → cnmf_2（Suprabasal-like）
## Q2: 上游 TF？ → cor(cnmf_2 usage, regulon AUC) + gs ∩ regulon_targets + de_regulon
##
## 用法:
##   cd 04-grn && pixi run Rscript scripts/07-np_cnmf2_tf_screen.R
## 可选环境变量:
##   CNMF_PROGRAM=cnmf_2  FOCUS_CELLTYPE=Suprabasal|Basal

#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(dplyr)
library(magrittr)
library(tidyr)
library(glue)
library(ggplot2)
source("../R/themes.R")
config_path <- Sys.getenv("GRN_CONFIG", "../R/np_project_config_ecrs.R")
if (nzchar(config_path) && file.exists(config_path)) {
  source(config_path)
}
source("../R/grn_config.R")

# Suprabasal (main5 0725) = Squamous_metaplastic in pySCENIC Seurat
CELLTYPE_ALIASES <- c(
  Suprabasal = "Squamous_metaplastic",
  Squamous_metaplastic = "Squamous_metaplastic"
)
if (nzchar(Sys.getenv("FOCUS_CELLTYPE", ""))) {
  FOCUS_CELLTYPE <- Sys.getenv("FOCUS_CELLTYPE")
}
if (FOCUS_CELLTYPE %in% names(CELLTYPE_ALIASES)) {
  message("Map FOCUS_CELLTYPE ", FOCUS_CELLTYPE, " -> ", CELLTYPE_ALIASES[[FOCUS_CELLTYPE]])
  FOCUS_CELLTYPE <- CELLTYPE_ALIASES[[FOCUS_CELLTYPE]]
}

CNMF_DIR <- file.path("..", "..", "05-from-pathway-to-program", "data", "NP_epithelial_ECRS_cNMF")
CNMF_PROGRAM <- Sys.getenv("CNMF_PROGRAM", "cnmf_2")
PROGRAM_LABEL <- CNMF_PROGRAM
TOP_N_GENES <- as.integer(Sys.getenv("CNMF_TOP_N", "50"))

out_dir <- file.path(
  OUT_AFTER,
  if (identical(FOCUS_CELLTYPE, "Squamous_metaplastic")) {
    "7-np_cnmf2_tf_screen_Suprabasal"
  } else {
    "7-np_cnmf2_tf_screen"
  }
)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TF_SHOW_PRIMARY <- Sys.getenv("TF_SHOW_PRIMARY", "")
TF_SHOW_SECONDARY <- Sys.getenv("TF_SHOW_SECONDARY", "")

pick_cnmf2_tfs <- function(data_plot, primary, secondary, n = 2) {
  preset <- c(primary, secondary)
  preset <- preset[!is.na(preset) & nzchar(preset)]
  if (length(preset) > 0) {
    preset_ok <- data_plot %>%
      filter(regulon %in% preset, PCC > 0, n_overlaps > 0) %>%
      arrange(desc(PCC), desc(n_overlaps))
    if (nrow(preset_ok) > 0) {
      return(head(preset_ok$regulon, min(n, nrow(preset_ok))))
    }
    message(
      "Preset TFs (", paste(preset, collapse = ", "),
      ") not in regulons or failed PCC/overlap filters; auto-picking."
    )
  }
  ranked <- data_plot %>%
    filter(n_overlaps > 0, PCC > 0) %>%
    mutate(
      de_up = grepl("\\+", de_change) & !grepl("-", gsub("\\+", "", de_change))
    ) %>%
    arrange(desc(de_up), desc(PCC), desc(n_overlaps))
  head(ranked$regulon, n)
}

message("Output: ", normalizePath(out_dir, mustWork = FALSE))
message("Focus celltype: ", FOCUS_CELLTYPE, " | Program: ", CNMF_PROGRAM)
message("Comparison: ", GROUP_STIM, " vs ", GROUP_REF)

#### ---- Load data ---- ####
ras_mat <- qs::qread(file.path(OUT_PYSCENIC, "regulon_activity_score.qs"))
seu <- qs::qread(file.path(OUT_PYSCENIC, "seurat_object.qs"))
if ("sample_id" %in% colnames(seu@meta.data)) {
  seu <- assign_ecrs_group(seu, sample_col = "sample_id", group_col = GROUP_COL)
} else {
  seu <- ensure_project_groups(seu)
}

usage <- read.csv(file.path(CNMF_DIR, "usage.csv"), header = TRUE, row.names = 1)
colnames(usage) <- paste0("cnmf_", seq_len(ncol(usage)))
if (!CNMF_PROGRAM %in% colnames(usage)) {
  stop("Program not found in usage.csv: ", CNMF_PROGRAM, call. = FALSE)
}

top_genes <- read.csv(file.path(CNMF_DIR, "top_genes.csv"), header = TRUE, row.names = 1)
colnames(top_genes) <- paste0("cnmf_", seq_len(ncol(top_genes)))

common_cells <- intersect(colnames(seu), rownames(usage))
common_cells <- intersect(common_cells, rownames(ras_mat))
if (length(common_cells) < 100) {
  stop("Too few cells overlap among Seurat, usage, and regulon AUC.", call. = FALSE)
}
message("Cells with cNMF usage + regulon AUC: ", length(common_cells))

seu <- subset(seu, cells = common_cells)
ras_mat <- ras_mat[common_cells, , drop = FALSE]
usage <- usage[common_cells, , drop = FALSE]

seu[[PROGRAM_LABEL]] <- usage[, CNMF_PROGRAM]

#### ---- Basal subset (主分析 compartment) ---- ####
ct_vec <- as.character(seu[[CELLTYPE_COL]][, 1])
seu_basal <- subset(seu, cells = colnames(seu)[ct_vec == FOCUS_CELLTYPE])
if (ncol(seu_basal) < 50) {
  stop("Too few ", FOCUS_CELLTYPE, " cells: ", ncol(seu_basal), call. = FALSE)
}
message(FOCUS_CELLTYPE, " cells: ", ncol(seu_basal))

basal_cells <- colnames(seu_basal)
Y <- seu_basal[[PROGRAM_LABEL]][, 1]
ras_basal <- ras_mat[basal_cells, , drop = FALSE]

#### ---- 筛选TF: 1. 相关性入手 ---- ####
cor_res <- cor(Y, ras_basal, use = "pairwise.complete.obs", method = "spearman")
cor_res <- as.numeric(cor_res)
names(cor_res) <- colnames(ras_basal)

data_use <- data.frame(
  regulon = sub("(+)", "", names(cor_res), fixed = TRUE),
  PCC = cor_res,
  stringsAsFactors = FALSE
)
data_use <- data_use %>%
  arrange(desc(PCC)) %>%
  mutate(rank = seq_len(nrow(.)))

topN <- 5
data_plot_cor <- rbind(
  head(data_use, topN),
  tail(data_use, topN)
)
data_plot_cor <- data_plot_cor %>%
  arrange(rank) %>%
  mutate(regulon = factor(regulon, levels = regulon))

p <- ggplot(data_plot_cor, aes(regulon, PCC)) +
  geom_col(color = "black", fill = "lightblue") +
  xlab(NULL) +
  ggtitle(glue("{PROGRAM_LABEL} usage vs regulon AUC ({FOCUS_CELLTYPE})")) +
  coord_flip() +
  theme_general()
fn <- file.path(out_dir, glue("{PROGRAM_LABEL}_TF_correlation.png"))
ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)

#### ---- 筛选TF: 2. 加入调控信息 (gs ∩ regulon targets) ---- ####
gs_raw <- top_genes[[CNMF_PROGRAM]]
gs_raw <- gs_raw[!is.na(gs_raw) & nzchar(as.character(gs_raw))]
gs_raw <- unique(as.character(gs_raw))
if (length(gs_raw) > TOP_N_GENES) {
  gs_raw <- gs_raw[seq_len(TOP_N_GENES)]
}

regulons <- readRDS(file.path(OUT_PYSCENIC, "regulon_list.rds"))
regulon_tfs <- unique(sub("(+)", "", names(regulons), fixed = TRUE))

gs <- gs_raw[!grepl("^(RPL|RPS|MRPL|MRPS|MT-)", gs_raw)]
gs <- setdiff(gs, regulon_tfs)

message("Signature genes (gs), n=", length(gs), ": ", paste(head(gs, 8), collapse = ", "))

write.table(
  data.frame(gene = gs_raw, in_gs = gs_raw %in% gs),
  file.path(out_dir, glue("{PROGRAM_LABEL}_signature_genes.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

n_overlaps <- vapply(regulons, function(xx) length(intersect(gs, xx)), integer(1))

data_use2 <- data.frame(
  regulon = sub("(+)", "", names(n_overlaps), fixed = TRUE),
  n_overlaps = as.integer(n_overlaps),
  regulon_size = vapply(regulons, length, integer(1)),
  stringsAsFactors = FALSE
)
data_use2 <- data_use2 %>% mutate(frac_of_hits = n_overlaps / regulon_size)

#### ---- 筛选TF: 3. de_regulon (ECRS vs control, Basal) ---- ####
seu_de <- subset(
  seu_basal,
  cells = colnames(seu_basal)[as.character(seu_basal[[GROUP_COL]][, 1]) %in% c(GROUP_REF, GROUP_STIM)]
)
seu_de[[GROUP_COL]] <- factor(
  as.character(seu_de[[GROUP_COL]][, 1]),
  levels = c(GROUP_REF, GROUP_STIM)
)
seu_de[["Regulon"]] <- CreateAssayObject(data = t(ras_mat[colnames(seu_de), , drop = FALSE]))
DefaultAssay(seu_de) <- "Regulon"

seu_de$new.group <- paste0(
  as.character(seu_de[[CELLTYPE_COL]][, 1]), "_",
  as.character(seu_de[[GROUP_COL]][, 1])
)
Idents(seu_de) <- "new.group"
ident_stim <- paste0(FOCUS_CELLTYPE, "_", GROUP_STIM)
ident_ref <- paste0(FOCUS_CELLTYPE, "_", GROUP_REF)

de_reg <- FindMarkers(
  seu_de,
  ident.1 = ident_stim,
  ident.2 = ident_ref,
  fc.name = "avg_diff",
  logfc.threshold = 0,
  assay = "Regulon",
  test.use = "wilcox"
)
de_regulons <- de_reg %>%
  mutate(
    change = case_when(
      p_val_adj < 1e-6 & avg_diff > 0.3 ~ "+++",
      p_val_adj < 1e-6 & avg_diff > 0.1 & avg_diff <= 0.3 ~ "++",
      p_val_adj < 1e-6 & avg_diff > 0.05 & avg_diff <= 0.1 ~ "+",
      p_val_adj < 1e-6 & avg_diff < -0.3 ~ "---",
      p_val_adj < 1e-6 & avg_diff < -0.1 & avg_diff >= -0.3 ~ "--",
      p_val_adj < 1e-6 & avg_diff < -0.05 & avg_diff >= -0.1 ~ "-",
      TRUE ~ ""
    ),
    gene = rownames(.)
  ) %>%
  select(gene, change)
colnames(de_regulons)[2] <- FOCUS_CELLTYPE
fn_de <- file.path(out_dir, glue("{PROGRAM_LABEL}_de_regulons_{GROUP_STIM}_vs_{GROUP_REF}.tsv"))
write.table(de_regulons, fn_de, sep = "\t", quote = FALSE, row.names = FALSE)

de_focus <- de_regulons %>%
  transmute(
    regulon = sub("(+)", "", gene, fixed = TRUE),
    de_change = .data[[FOCUS_CELLTYPE]]
  )

#### ---- 综合筛选 ---- ####
data_plot <- left_join(data_use, data_use2, by = "regulon") %>%
  left_join(de_focus, by = "regulon")

regulons_label <- pick_cnmf2_tfs(
  data_plot, TF_SHOW_PRIMARY, TF_SHOW_SECONDARY, n = 2
)
message("TF labels for plots: ", paste(regulons_label, collapse = ", "))

data_plot <- data_plot %>%
  mutate(
    candidate = regulon %in% regulons_label |
      (n_overlaps >= 3 & PCC >= quantile(PCC, 0.9, na.rm = TRUE) &
         grepl("\\+", de_change) & !grepl("-", gsub("\\+", "", de_change)))
  )

fn_screen <- file.path(out_dir, glue("{PROGRAM_LABEL}_TF_screen.tsv"))
write.table(data_plot, fn_screen, sep = "\t", quote = FALSE, row.names = FALSE)

data_label <- data_plot %>% filter(regulon %in% regulons_label)

p <- ggplot(data_plot %>% filter(n_overlaps > 0), aes(PCC, n_overlaps, size = frac_of_hits)) +
  geom_point(
    aes(fill = candidate),
    shape = 21, color = "black", stroke = .5
  ) +
  scale_fill_manual(values = c("TRUE" = "orange", "FALSE" = "lightblue"), guide = "none") +
  ggrepel::geom_text_repel(
    data = data_label, mapping = aes(label = regulon),
    show.legend = FALSE, size = 4
  ) +
  labs(
    title = glue("{PROGRAM_LABEL} TF screen ({FOCUS_CELLTYPE})"),
    y = "Number of overlapped targets",
    size = "Frac. of hits"
  ) +
  theme_general()
fn <- file.path(out_dir, glue("{PROGRAM_LABEL}_TF_screen.png"))
ggsave(fn, p, width = 6, height = 4.5, units = "in", dpi = 300)

#### ---- 验证关键分子 ---- ####
seu <- NormalizeData(seu)
seu[["Regulon"]] <- CreateAssayObject(data = t(ras_mat))

seu_plot <- subset(seu, cells = colnames(seu)[as.character(seu[[CELLTYPE_COL]][, 1]) == FOCUS_CELLTYPE])

p <- VlnPlot(
  seu_plot, features = PROGRAM_LABEL,
  group.by = GROUP_COL, pt.size = 0
) +
  xlab(NULL) +
  ylab(glue("{PROGRAM_LABEL} usage"))
fn <- file.path(out_dir, glue("{PROGRAM_LABEL}_usage_VlnPlot_{FOCUS_CELLTYPE}.png"))
ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)

for (TF_show in regulons_label) {
  if (TF_show %in% rownames(seu_plot)) {
    p <- VlnPlot(
      seu_plot, features = TF_show,
      group.by = GROUP_COL, pt.size = 0
    ) +
      xlab(NULL)
    fn <- file.path(out_dir, glue("{TF_show}_expr_VlnPlot_{FOCUS_CELLTYPE}.png"))
    ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)
  }

  regulon_feat <- glue("{TF_show}(+)")
  if (regulon_feat %in% rownames(seu_plot[["Regulon"]])) {
    p <- VlnPlot(
      seu_plot, features = regulon_feat,
      group.by = GROUP_COL, pt.size = 0
    ) +
      xlab(NULL) +
      ylab("AUCell score")
    fn <- file.path(out_dir, glue("{TF_show}_regulon_VlnPlot_{FOCUS_CELLTYPE}.png"))
    ggsave(fn, p, width = 5, height = 4, units = "in", dpi = 300)
  }
}

#### ---- 发表级的调控图 ---- ####
source("../R/network_plot.R")
source("../R/IO.R")

fc_file <- file.path(out_dir, glue("{FOCUS_CELLTYPE}_{GROUP_STIM}_vs_{GROUP_REF}_FC.rds"))
if (!file.exists(fc_file)) {
  seu_fc <- subset(
    seu_plot,
    cells = colnames(seu_plot)[as.character(seu_plot[[GROUP_COL]][, 1]) %in% c(GROUP_REF, GROUP_STIM)]
  )
  seu_fc[[GROUP_COL]] <- factor(
    as.character(seu_fc[[GROUP_COL]][, 1]),
    levels = c(GROUP_REF, GROUP_STIM)
  )
  Idents(seu_fc) <- factor(as.character(seu_fc[[GROUP_COL]][, 1]), levels = c(GROUP_REF, GROUP_STIM))
  fc_df <- FindMarkers(
    seu_fc,
    ident.1 = GROUP_STIM,
    ident.2 = GROUP_REF,
    logfc.threshold = 0
  )
  genes_fc <- fc_df$avg_log2FC
  names(genes_fc) <- rownames(fc_df)
  saveRDS(genes_fc, fc_file)
} else {
  genes_fc <- readRDS(fc_file)
}

scenic <- LoadpySCENICOutput(
  regulon.gmt = file.path(OUT_PYSCENIC, "02-step2_regulons.gmt"),
  adj.mat.file = file.path(OUT_PYSCENIC, "01-step1_adj.tsv")
)

tf_show <- regulons_label
data_plot_net <- scenic %>%
  filter(TF %in% tf_show & target %in% gs)

if (nrow(data_plot_net) == 0) {
  warning("No network edges for selected TFs; skipping regulatory network plot.")
} else {
  data <- data_plot_net
  edge_alpha <- 0.6
  edge_color <- "lightblue"

  edges <- data[, c("TF", "target", "importance")]
  names(edges)[1:2] <- c("from", "to")
  edges <- edges %>%
    group_by(from) %>%
    arrange(desc(importance))
  targets_show_df <- edges
  targets_show <- unique(data$target)

  nodes <- data.frame(name = unique(union(edges$from, edges$to)))
  nodes$annot <- ifelse(nodes$name %in% unique(data$TF), "TF", "target")
  nodes$fc <- genes_fc[nodes$name]
  nodes$label_tf_black <- ifelse(
    nodes$annot == "TF" & !nodes$name %in% targets_show, nodes$name, NA_character_
  )
  nodes$label_tf_red <- ifelse(
    nodes$annot == "TF" & nodes$name %in% targets_show, nodes$name, NA_character_
  )
  nodes$label_target <- ifelse(
    nodes$name %in% targets_show_df$to & !nodes$name %in% tf_show,
    nodes$name, NA_character_
  )

  g <- tbl_graph(nodes = nodes, edges = edges)

  lw_breaks <- quantile(edges$importance, c(.01, .5, .99))
  lw_ranges <- c(.3, 2)

  p <- ggraph(g, layout = "stress") +
    geom_edge_link(aes(width = importance), alpha = edge_alpha, color = edge_color) +
    geom_node_point(aes(filter = name %in% targets_show_df$to), size = 5, color = "black") +
    geom_node_point(aes(color = fc, size = annot)) +
    geom_node_text(aes(label = label_tf_black), size = 4, color = "black", repel = TRUE, na.rm = TRUE) +
    geom_node_text(aes(label = label_tf_red), size = 4, color = "red", repel = TRUE, na.rm = TRUE) +
    geom_node_text(aes(label = label_target), size = 3, color = "red", repel = TRUE, na.rm = TRUE) +
    scale_color_gradientn(colors = c("blue", "white", "red"), limits = c(-2, 2)) +
    scale_size_manual(values = c(4, 10)) +
    scale_edge_width_continuous(breaks = lw_breaks, labels = round(lw_breaks, 1), range = lw_ranges) +
    guides(
      color = guide_legend(title = "log2FC", override.aes = list(size = 4, alpha = 1)),
      size = guide_legend(title = "")
    ) +
    labs(title = glue("{PROGRAM_LABEL} regulatory network ({FOCUS_CELLTYPE})")) +
    theme_graph() +
    theme(plot.title = element_text(hjust = .5))
  fn <- file.path(out_dir, glue("{PROGRAM_LABEL}_regulatory_network.png"))
  ggsave(fn, p, width = 8, height = 5, units = "in", dpi = 300)
}

#### ---- 结论 ---- ####
message("Done. Key outputs:")
message("  ", fn_screen)
message("  ", fn)
message(
  "Interpretation template: ",
  PROGRAM_LABEL, " usage increases in ", GROUP_STIM,
  " ", FOCUS_CELLTYPE,
  "; candidate TFs (", paste(regulons_label, collapse = ", "), ")",
  " show correlated regulon activity and overlap with program signature genes."
)
message("Limitation: this screen does not recover negative regulators of ", PROGRAM_LABEL, ".")
