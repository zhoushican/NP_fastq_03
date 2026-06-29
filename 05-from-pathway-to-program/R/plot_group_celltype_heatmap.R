## Heatmap: mean activity/usage by group x celltype (faceted by celltype).

plot_group_celltype_heatmap <- function(
    mat_t,
    meta,
    cell_col = "celltype",
    group_col = "group",
    value_name = "activity",
    facet_ncol = 4L,
    width = 14,
    height = 5
) {
  pathway_cols <- colnames(mat_t)
  celltypes <- sort(unique(meta[[cell_col]]))

  data_plot <- as.data.frame(mat_t) %>%
    dplyr::mutate(
      celltype = meta[[cell_col]][match(rownames(.), rownames(meta))],
      group = meta[[group_col]][match(rownames(.), rownames(meta))]
    ) %>%
    dplyr::filter(celltype %in% celltypes) %>%
    dplyr::group_by(.data$group, .data$celltype) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(pathway_cols), mean), .groups = "drop") %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(pathway_cols),
      names_to = "feature",
      values_to = value_name
    )

  data_plot$feature <- factor(data_plot$feature, levels = pathway_cols)
  data_plot$celltype <- factor(data_plot$celltype, levels = celltypes)
  data_plot$group <- factor(data_plot$group, levels = unique(meta[[group_col]]))

  colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu"))
  colors_use <- grDevices::colorRampPalette(colors = colors)(100)

  ggplot2::ggplot(data_plot, ggplot2::aes(x = .data$group, y = .data$feature, fill = .data[[value_name]])) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::facet_wrap(~celltype, ncol = facet_ncol) +
    ggplot2::scale_fill_gradientn(colors = colors_use) +
    ggplot2::theme_classic() +
    ggplot2::labs(x = "", y = "", fill = value_name) +
    Seurat::RotatedAxis() +
    ggplot2::theme(
      strip.text.x = ggplot2::element_text(size = 8),
      strip.background = ggplot2::element_blank()
    )
}
