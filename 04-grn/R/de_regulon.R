DERegulon <- function(seu, celltype, group, test.use = "wilcox", assay = NULL) {
  if (is.null(assay)) {
    assay <- DefaultAssay(seu)
  }

  celltype.values <- seu[[celltype, drop = TRUE]]
  group.values <- seu[[group, drop = TRUE]]
  celltypes <- if (is.factor(celltype.values)) {
    levels(celltype.values)
  } else {
    unique(as.character(celltype.values))
  }
  groups <- if (is.factor(group.values)) {
    levels(group.values)
  } else {
    unique(as.character(group.values))
  }

  if (length(groups) != 2) {
    stop("`group` must contain exactly two groups.", call. = FALSE)
  }

  seu$new.group <- paste(celltype.values, group.values, sep = "_")
  Idents(seu) <- factor(seu$new.group)

  seu2 <- subset(seu, cells = colnames(seu)[group.values == groups[1]])
  Idents(seu2) <- seu2[[celltype, drop = TRUE]]
  baseline.levels <- AverageExpression(seu2, assays = assay)[[assay]]

  de.list <- list()
  for (ct in celltypes) {
    message(glue::glue("processing {ct} ..."))
    ct1 <- paste(ct, groups[1], sep = "_")
    ct2 <- paste(ct, groups[2], sep = "_")
    if (!all(c(ct1, ct2) %in% levels(Idents(seu)))) {
      message("Skipping ", ct, ": missing contrast groups in identities.")
      next
    }
    if (!ct %in% colnames(baseline.levels)) {
      message("Skipping ", ct, ": no cells in baseline group ", groups[1])
      next
    }
    de <- FindMarkers(seu, ident.1 = ct1, ident.2 = ct2, test.use = test.use, fc.name = "avg_diff", logfc.threshold = 0)
    de$change <- ifelse(de$avg_diff > 0,
      paste("up in", groups[1]),
      paste("up in", groups[2])
    )
    de$avg_diff <- -de$avg_diff
    de$diff_rate <- de$avg_diff / baseline.levels[rownames(de), ct]
    de$group <- ct
    de.list[[ct]] <- de
  }
  de.list
}

#' regulon activity ~ (0,1)
format_change.df <- . %>%
  mutate(change = case_when(
    p_val_adj < 1e-6 & avg_diff > 0.3 ~ "+++",
    p_val_adj < 1e-6 & avg_diff > 0.1 & avg_diff <= 0.3 ~ "++",
    p_val_adj < 1e-6 & avg_diff > 0.05 & avg_diff <= 0.1 ~ "+",
    p_val_adj < 1e-6 & avg_diff < -0.3 ~ "---",
    p_val_adj < 1e-6 & avg_diff < -0.1 & avg_diff >= -0.3 ~ "--",
    p_val_adj < 1e-6 & avg_diff < -0.05 & avg_diff >= -0.1 ~ "-",
    TRUE ~ ""
  )) %>%
  mutate(gene = rownames(.)) %>%
  dplyr::select(gene, change, group)

#'
format_change <- function(mylist, celltype.levels) {
  f.change <- lapply(mylist, format_change.df) %>%
    Reduce(rbind, .) %>%
    pivot_wider(names_from = "group", values_from = "change")
  f.change <- f.change %>% dplyr::select(c("gene", all_of(celltype.levels)))
  f.change[is.na(f.change)] <- ""
  f.change
}
