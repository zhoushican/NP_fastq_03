#### ---- Cell type proportion (3-group) ---- ####
setwd("scripts")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Seurat)
  library(qs)
})

source("../R/np_epi_da_config.R")

cfg <- np_epi_da_config()
out_dir <- prep_out_dir("proportion", cfg)

seu <- load_np_epi_da_seurat(cfg)
meta <- seu@meta.data %>%
  dplyr::select(all_of(c(cfg$celltype_col, "group"))) %>%
  filter(!is.na(.data[[cfg$celltype_col]]), !is.na(group))

counts <- meta %>%
  count(group, .data[[cfg$celltype_col]], name = "n") %>%
  complete(group, .data[[cfg$celltype_col]], fill = list(n = 0)) %>%
  rename(celltype = !!cfg$celltype_col)

group_totals <- meta %>% count(group, name = "N_group")
counts <- counts %>%
  left_join(group_totals, by = "group") %>%
  mutate(prop_in_group = n / N_group)

write.csv(counts, file.path(out_dir, "celltype_counts_props_long.csv"), row.names = FALSE)

wide <- counts %>%
  select(group, celltype, n, prop_in_group) %>%
  pivot_wider(names_from = group, values_from = c(n, prop_in_group), values_fill = 0)

eps <- 1e-6
wide <- wide %>%
  mutate(
    log2FC_ECR_vs_ctl = log2((prop_in_group_ECRSwNP + eps) / (prop_in_group_control + eps)),
    log2FC_nECR_vs_ctl = log2((prop_in_group_nECRSwNP + eps) / (prop_in_group_control + eps)),
    log2FC_ECR_vs_nECR = log2((prop_in_group_ECRSwNP + eps) / (prop_in_group_nECRSwNP + eps))
  )

celltypes <- sort(unique(meta[[cfg$celltype_col]]))
test_res <- lapply(celltypes, function(ct) {
  tab <- table(meta$group, meta[[cfg$celltype_col]] == ct)
  chi_ok <- TRUE
  chi <- tryCatch(
    chisq.test(tab, correct = FALSE),
    error = function(e) {
      chi_ok <<- FALSE
      NULL
    }
  )
  use_fisher <- (!chi_ok) || any(chi$expected < 5)
  if (use_fisher) {
    ft <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
    pval <- ft$p.value
    chisq_stat <- NA_real_
    cramerV <- NA_real_
    method <- "fisher_sim"
  } else {
    pval <- chi$p.value
    chisq_stat <- as.numeric(chi$statistic)
    n <- sum(tab)
    cramerV <- sqrt(chisq_stat / (n * (min(dim(tab)) - 1)))
    method <- "chisq"
  }
  data.frame(celltype = ct, p_value = pval, method = method, chisq = chisq_stat, cramerV = cramerV)
}) %>%
  bind_rows() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

res <- wide %>%
  left_join(test_res, by = "celltype") %>%
  arrange(p_adj_BH)

write.csv(res, file.path(out_dir, "celltype_composition_change_stats.csv"), row.names = FALSE)

p_stack <- counts %>%
  ggplot(aes(x = group, y = prop_in_group, fill = celltype)) +
  geom_col(position = "fill", width = 0.75, color = "white", linewidth = 0.4) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(y = "Cell type proportion", x = NULL, fill = "Cell type") +
  theme_bw(base_size = 12)
ggsave(file.path(out_dir, "celltype_composition_stackedbar.png"), p_stack, width = 9, height = 5, dpi = 300)

p_fc <- res %>%
  mutate(celltype = reorder(celltype, log2FC_ECR_vs_ctl)) %>%
  ggplot(aes(x = log2FC_ECR_vs_ctl, y = celltype)) +
  geom_point() +
  geom_vline(xintercept = 0, linetype = 2) +
  xlab("log2FC (ECRSwNP vs control, within-group proportion)") +
  ylab(NULL) +
  theme_bw()
ggsave(file.path(out_dir, "celltype_log2FC_ECR_vs_control.png"), p_fc, width = 8, height = 6, dpi = 300)

message("Done. Results in: ", normalizePath(out_dir))
