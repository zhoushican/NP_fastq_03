get_label_pos <- function(data, emb = "tSNE", group.by = "ClusterID") {
  new.data <- data[, c(paste(emb, 1:2, sep = "_"), group.by)]
  colnames(new.data) <- c("x", "y", "cluster")
  clusters <- names(table(new.data$cluster))
  new.pos <- lapply(clusters, function(i) {
    tmp.data <- subset(new.data, cluster == i)
    data.frame(
      x = median(tmp.data$x),
      y = median(tmp.data$y),
      label = i
    )
  })
  do.call(rbind, new.pos)
}


#' Calculate cell population percentage
#'
#' This function calculates percentage statistics based on a given dataset and grouping variables.
#'
#' @param cellmeta A data frame containing cell metadata.
#' @param by A character vector specifying the variable(s) used to group the data.
#' @param fill A character vector specifying the variable used to fill the data.
#'
#' @return A data frame containing the calculated percentage statistics.
#'
#' @examples
#' PercentageStat(mtcars, "cyl", "gear")
#'
#' @import dplyr
#' @importFrom rlang .data
#' @importFrom magrittr %>%
#' @concept differential_population
#' @export
PercentageStat <- function(cellmeta, by, fill) {
  # Check if cellmeta is a data.frame or tibble
  if (!is.data.frame(cellmeta)) {
    stop("cellmeta must be a data.frame or tibble.")
  }

  # Check if by and fill are character vectors
  if (!is.character(by) || !is.character(fill)) {
    stop("by and fill must be character vectors.")
  }

  # Check if by and fill exist in cellmeta
  if (!(by %in% names(cellmeta)) || !(fill %in% names(cellmeta))) {
    stop("by and fill must be columns in cellmeta.")
  }
  data.stat <- as.data.frame(table(cellmeta[[by]], cellmeta[[fill]]))
  colnames(data.stat)[1:2] <- c(by, fill)
  data.stat <- data.stat %>%
    group_by_at(by) %>%
    mutate(margin.freq = sum(.data$Freq)) %>%
    mutate(proportion = .data$Freq / .data$margin.freq)
  return(data.stat)
}

#' Plot Alluvial Plot
#'
#' @param cellmeta a data frame containing the cell metadata.
#' @param by a character string specifying the column name in \code{cellmeta} which will be used to group the cells.
#' @param fill a character string specifying the column name in \code{cellmeta} which will be used to fill the plot.
#' @param colors (optional) vector of colours to use for filling the plot. If not specified, the default colour scheme will be used.
#' @param bar.width a numeric value between 0 and 1 specifying the width of the bars in the plot.
#' @param legend.ncol an integer specifying the number of columns in the legend.
#'
#' @return A ggplot object representing an alluvial plot.
#'
#' @importFrom ggplot2 ggplot geom_area geom_col scale_x_continuous scale_y_continuous guides guide_legend
#' @importFrom dplyr group_by arrange mutate ungroup summarise filter
#' @importFrom rlang .data
#' @importFrom magrittr %>%
#'
#' @examples
#' AlluviaPlot(mtcars, "cyl", "gear")
#'
#' @export
#' @concept plot
#' @references https://stackoverflow.com/questions/73372641/shaded-area-between-bars-using-ggplot2
AlluviaPlot <- function(cellmeta, by, fill, colors = NULL, bar.width = 0.5, legend.ncol = 1) {
  pop.stat <- PercentageStat(cellmeta, by, fill)

  alluvia <- pop.stat %>%
    group_by(get(by)) %>%
    arrange(get(by), get(fill), by_group = TRUE) %>%
    mutate(y = .data$proportion) %>%
    ungroup() %>%
    mutate(x = as.numeric(as.factor(get(by)))) %>%
    group_by(get(by), get(fill)) %>%
    reframe(
      x = c(.data$x - 0.25, .data$x, .data$x + 0.25),
      y = .data$y
    )
  colnames(alluvia)[1:2] <- c(by, fill)

  x.labels <- unique(alluvia[[by]])

  p <- ggplot(alluvia %>% filter(.data$x %% 1 == 0), aes(.data$x, .data$y, fill = get(fill))) +
    geom_area(data = alluvia, alpha = 0.4, position = "fill") +
    geom_col(width = bar.width, color = "gray50", position = "fill") +
    scale_x_continuous(breaks = 1:length(x.labels), labels = x.labels) +
    scale_y_continuous(labels = scales::label_percent()) +
    guides(fill = guide_legend(ncol = legend.ncol))

  if (!is.null(colors)) {
    p <- p + scale_fill_manual(values = colors)
  }
  p <- p +
    theme_classic(base_size = 15) +
    theme(
      legend.title = element_blank(),
      axis.text = element_text(color = "black"),
      axis.title = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )
  p
}

#' Create Group Preference Plot
#'
#' A function to create a heatmap that displays the O/E ratio of a two-column table grouped by a selected column.
#'
#' @param cellmeta A data frame.
#' @param group.by A character string indicating the name of the column in `cellmeta` used for grouping.
#' @param preference.on A character string indicating the name of the column in `cellmeta` used for calculating O/E ratio.
#' @param palette A color palette to use in the plot. Default is "Blues".
#' @param column_names_rot degree (0-360) to rotate x-axis labels. Default is 0.
#' @param ... additional arguments passed to the 'Heatmap' function from ComplexHeatmap package.
#'
#' @return A heatmap that displays the O/E ratio of a two-column table grouped by a selected column.
#'
#' @import ggplot2
#' @import ComplexHeatmap
#' @importFrom grid grid.text gpar
#' @importFrom stats quantile
#'
#' @examples
#' data(mtcars)
#' mtcars$cyl <- factor(mtcars$cyl)
#' mtcars$carb <- factor(mtcars$carb)
#' GroupPreferencePlot(mtcars, "cyl", "carb")
#' @concept plot
#' @export
GroupPreferencePlot <- function(cellmeta, group.by, preference.on, palette = "Blues", column_names_rot = 0, ...) {
  library(ComplexHeatmap)
  # Check if cellmeta is a data frame
  if (!is.data.frame(cellmeta)) {
    stop("cellmeta must be a data frame")
  }

  # Check if group.by and preference.on are character variables in cellmeta
  if (!(group.by %in% names(cellmeta)) || !(preference.on %in% names(cellmeta))) {
    stop("group.by and preference.on must be character variables in cellmeta")
  }

  ## calculate O/E ratio
  pop.stat.mat <- table(cellmeta[[group.by]], cellmeta[[preference.on]])
  pop.stat.mat.o <- apply(pop.stat.mat, 1, function(xx) xx / sum(xx)) %>% t()
  pop.stat.mat.e <- colSums(pop.stat.mat) / sum(pop.stat.mat)
  pop.stat.mat.e <- matrix(rep(pop.stat.mat.e, nrow(pop.stat.mat)), ncol = nrow(pop.stat.mat)) %>% t()
  pop.stat.mat.oe <- t(pop.stat.mat.o / pop.stat.mat.e)
  pop.stat.mat.oe[is.na(pop.stat.mat.oe)] <- 1
  col.names.order <- levels(cellmeta[[group.by]])
  row.names.order <- rev(levels(cellmeta[[preference.on]]))
  if (is.null(row.names.order)) {
    pop.stat.mat.oe <- pop.stat.mat.oe[order(pop.stat.mat.oe[, 1], decreasing = T), ]
  } else {
    pop.stat.mat.oe <- pop.stat.mat.oe[row.names.order, ]
  }
  if (is.null(col.names.order)) {
    pop.stat.mat.oe <- pop.stat.mat.oe[, order(pop.stat.mat.oe[1, ], decreasing = T)]
  } else {
    pop.stat.mat.oe <- pop.stat.mat.oe[, col.names.order]
  }

  ## plots

  cut.off <- quantile(pop.stat.mat.oe, .95, na.rm = TRUE)
  cut.off2 <- round(quantile(pop.stat.mat.oe, .9, na.rm = TRUE), 1)
  pop.stat.mat.oe.tile <- ifelse(pop.stat.mat.oe > cut.off, cut.off, pop.stat.mat.oe)

  colors <- tryCatch(
    {
      RColorBrewer::brewer.pal(n = 7, name = palette)
    },
    error = function(e) {
      message(e$message, "Use default: Blues")
      RColorBrewer::brewer.pal(n = 7, name = "Blues")
    }
  )

  Heatmap(pop.stat.mat.oe.tile,
    name = "Ratio (o/e)", cluster_rows = F, cluster_columns = F, col = colors,
    column_names_rot = column_names_rot,
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (pop.stat.mat.oe[i, j] > cut.off2) {
        grid.text(sprintf("%.2f", pop.stat.mat.oe[i, j]), x, y, gp = gpar(fontsize = 10, col = "white", fontface = "bold"))
      } else {
        grid.text(sprintf("%.2f", pop.stat.mat.oe[i, j]), x, y, gp = gpar(fontsize = 10, col = "black"))
      }
    }, ...
  )
}
