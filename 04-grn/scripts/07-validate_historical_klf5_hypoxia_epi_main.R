#### ---- Setup ---- ####
setwd("scripts")
library(Seurat)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(qs)
source("../R/themes.R")
source("../R/np_epi_main_config.R")

theme_general_fn <- get("theme_general")
cfg <- np_epi_config("ecrs")
out_dir <- "../../results/grn/np_epi_main_historical_validation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#### ---- Load current finalized epi_main and regulon activity ---- ####
seu <- load_np_epi_seurat(cfg = cfg)
seu$group <- factor(seu$group, levels = c("control", "nECRSwNP", "ECRSwNP"))
seu$celltype <- factor(seu$celltype)

ras_mat <- qs::qread(file.path(cfg$pyscenic_dir, "regulon_activity_score.qs"))
if (is.null(rownames(ras_mat))) {
  stop("regulon_activity_score.qs must have cell barcodes as rownames.")
}

cells <- intersect(Cells(seu), rownames(ras_mat))
if (length(cells) == 0L) {
  stop("No overlapping cells between current epi_main object and regulon activity matrix.")
}
seu <- seu[, cells]
ras_mat <- ras_mat[cells, , drop = FALSE]

message("Using ", length(cells), " cells for historical KLF5/Hypoxia validation.")

#### ---- Hypoxia score from Hallmark GMT ---- ####
read_gmt_set <- function(gmt_file, set_name) {
  stopifnot(file.exists(gmt_file))
  lines <- readLines(gmt_file, warn = FALSE)
  hit <- grep(paste0("^", set_name, "\t"), lines, value = TRUE)
  if (length(hit) != 1L) {
    stop("Expected exactly one GMT entry for ", set_name, "; found ", length(hit), ".")
  }
  fields <- strsplit(hit, "\t", fixed = TRUE)[[1]]
  unique(fields[-c(1, 2)])
}

hypoxia_genes <- read_gmt_set(cfg$hallmark_gmt, "HALLMARK_HYPOXIA")
hypoxia_genes <- intersect(hypoxia_genes, rownames(seu[["RNA"]]))
if (length(hypoxia_genes) < 10L) {
  stop("Too few HALLMARK_HYPOXIA genes found in the RNA assay: ", length(hypoxia_genes))
}

seu <- NormalizeData(seu, verbose = FALSE)
seu <- AddModuleScore(
  seu,
  features = list(hypoxia_genes),
  name = "HALLMARK_HYPOXIA_",
  assay = "RNA"
)
hypoxia_col <- grep("^HALLMARK_HYPOXIA_", colnames(seu@meta.data), value = TRUE)
hypoxia_col <- hypoxia_col[length(hypoxia_col)]

#### ---- Collect per-cell evidence ---- ####
get_expr <- function(gene) {
  if (!gene %in% rownames(seu[["RNA"]])) {
    return(rep(NA_real_, length(Cells(seu))))
  }
  expr <- SeuratObject::LayerData(seu, assay = "RNA", layer = "data")
  as.numeric(expr[gene, Cells(seu)])
}

get_regulon <- function(regulon) {
  if (!regulon %in% colnames(ras_mat)) {
    return(rep(NA_real_, nrow(ras_mat)))
  }
  as.numeric(ras_mat[, regulon])
}

validation_df <- seu@meta.data %>%
  mutate(
    cell = rownames(seu@meta.data),
    KLF5_regulon = get_regulon("KLF5(+)"),
    TP63_regulon = get_regulon("TP63(+)"),
    TCF7L1_regulon = get_regulon("TCF7L1(+)"),
    SMAD1_regulon = get_regulon("SMAD1(+)"),
    NFIL3_regulon = get_regulon("NFIL3(+)"),
    FOSL2_regulon = get_regulon("FOSL2(+)"),
    MAFF_regulon = get_regulon("MAFF(+)"),
    JUN_regulon = get_regulon("JUN(+)"),
    CD44_expr = get_expr("CD44"),
    KLF5_expr = get_expr("KLF5"),
    Hypoxia_score = .data[[hypoxia_col]]
  ) %>%
  select(
    cell,
    sample_id = all_of(cfg$sample_col),
    group,
    celltype,
    level3 = all_of(cfg$level3_col),
    KLF5_regulon:JUN_regulon,
    CD44_expr,
    KLF5_expr,
    Hypoxia_score
  )

write_tsv(validation_df, file.path(out_dir, "historical_klf5_hypoxia_per_cell.tsv.gz"))

summary_df <- validation_df %>%
  group_by(celltype, group) %>%
  summarise(
    n_cells = n(),
    mean_KLF5_regulon = mean(KLF5_regulon, na.rm = TRUE),
    median_KLF5_regulon = median(KLF5_regulon, na.rm = TRUE),
    mean_Hypoxia_score = mean(Hypoxia_score, na.rm = TRUE),
    median_Hypoxia_score = median(Hypoxia_score, na.rm = TRUE),
    mean_CD44_expr = mean(CD44_expr, na.rm = TRUE),
    pct_CD44_positive = mean(CD44_expr > 0, na.rm = TRUE),
    mean_KLF5_expr = mean(KLF5_expr, na.rm = TRUE),
    pct_KLF5_positive = mean(KLF5_expr > 0, na.rm = TRUE),
    .groups = "drop"
  )
write_tsv(summary_df, file.path(out_dir, "historical_klf5_hypoxia_summary_by_celltype_group.tsv"))

level3_summary_df <- validation_df %>%
  group_by(level3, group) %>%
  summarise(
    n_cells = n(),
    mean_KLF5_regulon = mean(KLF5_regulon, na.rm = TRUE),
    mean_Hypoxia_score = mean(Hypoxia_score, na.rm = TRUE),
    mean_CD44_expr = mean(CD44_expr, na.rm = TRUE),
    .groups = "drop"
  )
write_tsv(level3_summary_df, file.path(out_dir, "historical_klf5_hypoxia_summary_by_level3_group.tsv"))

#### ---- Correlation evidence ---- ####
cor_row <- function(label, dat) {
  dat <- dat %>% filter(!is.na(.data$KLF5_regulon), !is.na(.data$Hypoxia_score))
  if (nrow(dat) < 20L || sd(dat$KLF5_regulon) == 0 || sd(dat$Hypoxia_score) == 0) {
    return(data.frame(subset = label, n_cells = nrow(dat), spearman_rho = NA_real_, p_value = NA_real_))
  }
  ct <- suppressWarnings(cor.test(dat$KLF5_regulon, dat$Hypoxia_score, method = "spearman"))
  data.frame(
    subset = label,
    n_cells = nrow(dat),
    spearman_rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}

cor_rows <- list(cor_row("all_epi_main", validation_df))
for (ct in sort(unique(as.character(validation_df$celltype)))) {
  cor_rows[[length(cor_rows) + 1L]] <- cor_row(
    paste0("celltype:", ct),
    validation_df %>% filter(celltype == ct)
  )
}
for (lv in c("Basal", "Suprabasal", "Squamous_metaplastic")) {
  if (lv %in% validation_df$level3) {
    cor_rows[[length(cor_rows) + 1L]] <- cor_row(
      paste0("level3:", lv),
      validation_df %>% filter(level3 == lv)
    )
  }
}
cor_df <- bind_rows(cor_rows) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))
write_tsv(cor_df, file.path(out_dir, "klf5_regulon_hypoxia_correlations.tsv"))

#### ---- TF evidence matrix ---- ####
tf_regulons <- c("KLF5(+)", "TP63(+)", "TCF7L1(+)", "SMAD1(+)", "NFIL3(+)", "FOSL2(+)", "MAFF(+)", "JUN(+)")

mean_diff <- function(x, group_case = "ECRSwNP", group_ctrl = "control") {
  mean(x[validation_df$group == group_case], na.rm = TRUE) -
    mean(x[validation_df$group == group_ctrl], na.rm = TRUE)
}

tf_evidence <- lapply(tf_regulons, function(regulon) {
  values <- get_regulon(regulon)
  gene <- sub("(+)", "", regulon, fixed = TRUE)
  dat <- data.frame(values = values, hypoxia = validation_df$Hypoxia_score)
  dat <- dat[complete.cases(dat), , drop = FALSE]
  rho <- NA_real_
  if (nrow(dat) >= 20L && sd(dat$values) > 0 && sd(dat$hypoxia) > 0) {
    rho <- suppressWarnings(cor(dat$values, dat$hypoxia, method = "spearman"))
  }
  data.frame(
    TF = gene,
    regulon = regulon,
    current_regulon_exists = regulon %in% colnames(ras_mat),
    ecrs_vs_control_mean_diff_all = mean_diff(values),
    ecrs_vs_control_mean_diff_basal = mean(values[validation_df$group == "ECRSwNP" & validation_df$celltype == "Basal"], na.rm = TRUE) -
      mean(values[validation_df$group == "control" & validation_df$celltype == "Basal"], na.rm = TRUE),
    ecrs_vs_control_mean_diff_suprabasal = mean(values[validation_df$group == "ECRSwNP" & validation_df$celltype == "Suprabasal"], na.rm = TRUE) -
      mean(values[validation_df$group == "control" & validation_df$celltype == "Suprabasal"], na.rm = TRUE),
    spearman_rho_with_hypoxia = rho,
    historical_support_project = case_when(
      gene == "KLF5" ~ "epithelial_GRN;0723_basic_epi",
      gene %in% c("SMAD1", "NFIL3") ~ "0723_basic_epi",
      gene %in% c("TP63", "TCF7L1") ~ "current_NP_fastq_GRN",
      gene %in% c("FOSL2", "MAFF", "JUN") ~ "epithelial_GRN_AP1_KLF_axis",
      TRUE ~ "current_validation"
    )
  )
}) %>%
  bind_rows() %>%
  mutate(
    priority = case_when(
      TF == "KLF5" & current_regulon_exists & !is.na(spearman_rho_with_hypoxia) & spearman_rho_with_hypoxia > 0.3 ~ "high",
      TF %in% c("TP63", "TCF7L1", "SMAD1", "NFIL3") & current_regulon_exists ~ "medium",
      current_regulon_exists ~ "watch",
      TRUE ~ "missing"
    )
  )
write_tsv(tf_evidence, file.path(out_dir, "tf_evidence_matrix.tsv"))

#### ---- Figures ---- ####
plot_metric <- function(metric, ylab, filename) {
  p <- ggplot(validation_df, aes(celltype, .data[[metric]], fill = group)) +
    geom_violin(scale = "width", trim = TRUE, na.rm = TRUE) +
    geom_boxplot(width = 0.12, outlier.size = 0.2, alpha = 0.7, na.rm = TRUE) +
    coord_flip() +
    labs(x = NULL, y = ylab, fill = NULL) +
    theme_general_fn()
  ggsave(file.path(out_dir, filename), p, width = 8, height = 4.5, units = "in", dpi = 300)
}

plot_metric("KLF5_regulon", "KLF5(+) AUCell score", "KLF5_regulon_by_celltype_group.png")
plot_metric("Hypoxia_score", "HALLMARK_HYPOXIA module score", "Hypoxia_score_by_celltype_group.png")
plot_metric("CD44_expr", "CD44 normalized expression", "CD44_expr_by_celltype_group.png")

set.seed(20260623)
scatter_df <- validation_df %>%
  filter(!is.na(KLF5_regulon), !is.na(Hypoxia_score))
scatter_n <- min(5000L, nrow(scatter_df))
scatter_df <- scatter_df %>%
  slice_sample(n = scatter_n)
p <- ggplot(scatter_df, aes(KLF5_regulon, Hypoxia_score, color = group)) +
  geom_point(size = 0.4, alpha = 0.35) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.5) +
  facet_wrap(~celltype, scales = "free") +
  labs(x = "KLF5(+) AUCell score", y = "HALLMARK_HYPOXIA module score", color = NULL) +
  theme_general_fn()
ggsave(file.path(out_dir, "KLF5_regulon_vs_Hypoxia_score_scatter.png"), p, width = 9, height = 6, units = "in", dpi = 300)

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
