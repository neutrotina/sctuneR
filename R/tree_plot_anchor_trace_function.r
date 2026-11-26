#' Plot the trace of an anchor cluster through a clustering tree
#'
#' @param tree_layout Result from layout_cluster_tree().
#' @param pie_data Result from get_tree_pie_data().
#' @param trace Result from get_tree_anchor_trace().
#' @param solution_map Data frame mapping solutions to resolutions.
#' @param colours Optional anchor-cluster colours, passed to plot_tree_pies().
#' @param edge_fraction_threshold Threshold for grey background edges.
#' @param edge_colour Colour for background edges.
#' @param label_colour Colour for node labels.
#' @param label_size Size of node labels.
#'
#' @return A list containing the plot, traced edges, background edges,
#'   anchor colour mapping and trace settings.
#'
#' @details Non-zero traced edges are drawn regardless of the background
#'   edge threshold. Traced and total edge counts use the same linewidth
#'   scale. Inputs must be derived from the same cell assignments.
#'
#' @export
plot_tree_anchor_trace <- function(
    tree_layout,
    pie_data,
    trace,
    solution_map,
    colours = NULL,
    edge_fraction_threshold = 0.1,
    edge_colour = "grey65",
    label_colour = "black",
    label_size = 2.5
) {
  # --------------------------------------------------
  # Validate trace and anchor
  # --------------------------------------------------

  if (!is.list(trace) ||
      !all(c("edges", "anchor_cell_ids", "settings") %in% names(trace))) {
    stop("`trace` is missing required components.", call. = FALSE)
  }

  if (!is.list(trace$settings) ||
      !all(
        c("anchor", "anchor_cluster", "solution_order") %in%
          names(trace$settings)
      )) {
    stop("Trace settings are incomplete.", call. = FALSE)
  }

  if (!is.list(pie_data) ||
      !all(c("nodes", "wedges", "polygons", "settings") %in% names(pie_data))) {
    stop("`pie_data` is missing required components.", call. = FALSE)
  }

  if (!"anchor" %in% names(pie_data$settings)) {
    stop("Pie settings do not contain an anchor.", call. = FALSE)
  }

  trace_anchor <- as.character(trace$settings$anchor)
  pie_anchor <- as.character(pie_data$settings$anchor)

  if (length(trace_anchor) != 1L ||
      length(pie_anchor) != 1L ||
      anyNA(trace_anchor) ||
      anyNA(pie_anchor) ||
      !identical(trace_anchor, pie_anchor)) {
    stop(
      "The trace and pie data must use the same anchor solution.",
      call. = FALSE
    )
  }

  anchor_cluster <- as.character(
    trace$settings$anchor_cluster
  )

  if (length(anchor_cluster) != 1L ||
      is.na(anchor_cluster) ||
      !nzchar(trimws(anchor_cluster))) {
    stop("Trace anchor cluster is invalid.", call. = FALSE)
  }

  if (length(trace$anchor_cell_ids) == 0L ||
      anyNA(trace$anchor_cell_ids) ||
      anyDuplicated(trace$anchor_cell_ids)) {
    stop("Trace anchor cell IDs are invalid.", call. = FALSE)
  }

  # Reuse the existing renderer's layout and palette checks.
  base_plot <- plot_tree_pies(
    tree_layout = tree_layout,
    pie_data = pie_data,
    colours = colours,
    edge_fraction_threshold = edge_fraction_threshold,
    edge_colour = edge_colour,
    label_colour = label_colour,
    label_size = label_size
  )

  if (!anchor_cluster %in% names(base_plot$colours)) {
    stop(
      "The traced anchor cluster has no pie colour.",
      call. = FALSE
    )
  }

  trace_colour <- unname(
    base_plot$colours[anchor_cluster]
  )

  # This matches against the complete edge table, so a traced edge
  # is retained even when its grey background edge is hidden.
  trace_edges <- get_tree_trace_geometry(
    trace = trace,
    tree_layout = tree_layout,
solution_map = solution_map
  )

  # --------------------------------------------------
  # Check trace counts against the selected pie sectors
  # --------------------------------------------------

  wedge_columns <- c(
    "solution",
    "cluster",
    "anchor_cluster",
    "n_cells"
  )

  if (!all(wedge_columns %in% names(pie_data$wedges))) {
    stop("Pie wedges are missing required columns.", call. = FALSE)
  }

  solution_order <- as.character(
    trace$settings$solution_order
  )

  for (i in seq_along(solution_order)) {
    solution <- solution_order[i]

    expected <- pie_data$wedges[
      pie_data$wedges$solution == solution &
        pie_data$wedges$anchor_cluster == anchor_cluster,
      ,
      drop = FALSE
    ]

    if (nrow(expected) == 0L) {
      stop(
        "The selected anchor has no pie sector in a solution.",
        call. = FALSE
      )
    }

    if (i < length(solution_order)) {
      current_edges <- trace_edges[
        trace_edges$from_solution == solution,
        ,
        drop = FALSE
      ]

      node_labels <- as.character(
        current_edges$from_cluster
      )
    } else {
      current_edges <- trace_edges[
        trace_edges$to_solution == solution,
        ,
        drop = FALSE
      ]

      node_labels <- as.character(
        current_edges$to_cluster
      )
    }

    actual <- tapply(
      current_edges$trace_cells,
      node_labels,
      sum
    )

    expected_labels <- as.character(
      expected$cluster
    )

    if (anyDuplicated(expected_labels) ||
        !setequal(expected_labels, names(actual))) {
      stop(
        "Trace nodes do not match the selected pie sectors.",
        call. = FALSE
      )
    }

    if (any(
      expected$n_cells !=
        as.numeric(actual[expected_labels])
    )) {
      stop(
        "Trace counts do not match the selected pie sectors.",
        call. = FALSE
      )
    }
  }

  # --------------------------------------------------
  # Prepare plot data
  # --------------------------------------------------

  nodes <- pie_data$nodes
  polygons <- pie_data$polygons
  background_edges <- base_plot$visible_edges

  anchor_clusters <- names(base_plot$colours)

  polygons$anchor_cluster <- factor(
    as.character(polygons$anchor_cluster),
    levels = anchor_clusters
  )

  resolution_axis <- unique(
    nodes[, c("resolution", "plot_y"), drop = FALSE]
  )

  resolution_axis <- resolution_axis[
    order(resolution_axis$resolution),
    ,
    drop = FALSE
  ]

  anchor_resolution <- base_plot$settings$anchor_resolution

  # --------------------------------------------------
  # Draw background, trace, pies and labels
  # --------------------------------------------------

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = background_edges,
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linewidth = n_cells
      ),
      colour = edge_colour,
      alpha = 0.8,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::geom_segment(
      data = trace_edges,
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linewidth = trace_cells
      ),
      colour = trace_colour,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::geom_polygon(
      data = polygons,
      ggplot2::aes(
        x = x,
        y = y,
        group = wedge_id,
        fill = anchor_cluster
      ),
      colour = "grey35",
      linewidth = 0.1
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(
        x = x,
        y = plot_y,
        label = cluster
      ),
      colour = label_colour,
      size = label_size
    ) +
    ggplot2::scale_fill_manual(
      values = base_plot$colours,
      limits = anchor_clusters,
      drop = FALSE,
      name = paste(
        "Anchor cluster",
        "\nResolution",
        anchor_resolution
      )
    ) +
ggplot2::scale_y_continuous(
      breaks = resolution_axis$plot_y,
      labels = resolution_axis$resolution
    ) +
    ggplot2::scale_linewidth(
      range = c(0.5, 1.5),
      name = "Cells on connection"
    ) +
    ggplot2::coord_equal(
      clip = "off"
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Clustering resolution",
      subtitle = paste(
        "Tracing anchor cluster",
        anchor_cluster,
        "at resolution",
        anchor_resolution
      ),
      caption = paste(
        "Grey: all cells on a displayed connection.",
        "Colour: cells from the selected anchor cluster."
      )
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  list(
    plot = p,
    trace_edges = trace_edges,
    background_edges = background_edges,
    trace_colour = trace_colour,
    colours = base_plot$colours,
    settings = list(
      anchor = trace_anchor,
      anchor_cluster = anchor_cluster,
      anchor_resolution = anchor_resolution,
      edge_fraction_threshold = edge_fraction_threshold
    )
  )
}
