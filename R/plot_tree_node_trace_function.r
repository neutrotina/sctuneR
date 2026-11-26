#' Plot a directional trace from or to a selected tree node
#'
#' @param tree_layout Result from layout_cluster_tree().
#' @param pie_data Result from get_tree_pie_data().
#' @param node_trace Result from get_tree_node_trace().
#' @param solution_map Data frame mapping solutions to resolutions.
#' @param colours Optional anchor colours passed to plot_tree_pies().
#' @param edge_fraction_threshold Display threshold for grey edges.
#' @param trace_colour Colour used for the selected-node trace.
#' @param edge_colour Colour for grey background edges.
#' @param label_colour Colour for node labels.
#' @param label_size Size of node labels.
#'
#' @return A list containing the plot, trace edges, background edges,
#'   selected cell IDs, colours and settings.
#'
#' @details The trace colour identifies cells selected at the specified
#'   node; it is independent of the pie-colour anchor. Direction refers
#'   to solution order, not biological time. Inputs must be derived from
#'   the same cell assignments.
#'
#' @export
plot_tree_node_trace <- function(
    tree_layout,
    pie_data,
    node_trace,
    solution_map,
    colours = NULL,
    edge_fraction_threshold = 0.1,
    trace_colour = "#CC0044",
    edge_colour = "grey65",
    label_colour = "black",
    label_size = 2.5
) {
  # --------------------------------------------------
  # Validate the selected trace
  # --------------------------------------------------

  if (!is.list(node_trace) ||
      !all(
        c("edges", "all_edges", "selected_cell_ids", "settings") %in%
          names(node_trace)
      )) {
    stop("`node_trace` is missing required components.", call. = FALSE)
  }

  if (!is.list(node_trace$settings) ||
      !all(
        c("direction", "selected_node", "solution_order") %in%
          names(node_trace$settings)
      )) {
    stop("Node-trace settings are incomplete.", call. = FALSE)
  }

  direction <- node_trace$settings$direction
  selected_node <- node_trace$settings$selected_node
  solution_order <- node_trace$settings$solution_order

  if (!is.character(direction) ||
      length(direction) != 1L ||
      is.na(direction) ||
      !direction %in% c("from", "to")) {
    stop("Trace direction must be 'from' or 'to'.", call. = FALSE)
  }

  if (!is.list(selected_node) ||
      !all(
        c("resolution", "cluster", "solution") %in%
          names(selected_node)
      )) {
    stop("Selected-node settings are incomplete.", call. = FALSE)
  }

  selected_ids <- node_trace$selected_cell_ids

  if (length(selected_ids) == 0L ||
      anyNA(selected_ids) ||
      anyDuplicated(selected_ids)) {
    stop("Selected cell IDs are invalid.", call. = FALSE)
  }

  if (!is.character(trace_colour) ||
      length(trace_colour) != 1L ||
      is.na(trace_colour) ||
      !nzchar(trace_colour)) {
    stop("`trace_colour` must be one colour.", call. = FALSE)
  }

  tryCatch(
    grDevices::col2rgb(trace_colour),
    error = function(e) {
      stop("`trace_colour` is invalid.", call. = FALSE)
    }
  )

  # Reuse the existing renderer's layout and palette validation.
  base_plot <- plot_tree_pies(
    tree_layout = tree_layout,
    pie_data = pie_data,
    colours = colours,
    edge_fraction_threshold = edge_fraction_threshold,
    edge_colour = edge_colour,
    label_colour = label_colour,
    label_size = label_size
  )

  # --------------------------------------------------
  # Match and validate the selected node
  # --------------------------------------------------

  nodes <- pie_data$nodes

  node_columns <- c(
    "resolution",
    "solution",
    "cluster",
    "n_cells",
    "x",
    "plot_y",
    "radius"
  )

  if (!all(node_columns %in% names(nodes))) {
stop("Pie nodes are missing required columns.", call. = FALSE)
  }

  selected_index <- which(
    nodes$resolution == selected_node$resolution &
      as.character(nodes$cluster) ==
        as.character(selected_node$cluster)
  )

  if (length(selected_index) != 1L) {
    stop(
      "The selected node was not uniquely found in the pie layout.",
      call. = FALSE
    )
  }

  selected <- nodes[
    selected_index,
    ,
    drop = FALSE
  ]

  if (!identical(
    as.character(selected$solution),
    as.character(selected_node$solution)
  )) {
    stop(
      "The selected node's solution does not match the pie layout.",
      call. = FALSE
    )
  }

  if (selected$n_cells != length(selected_ids)) {
    stop(
      "Selected-cell count does not match the selected node size.",
      call. = FALSE
    )
  }

  if (!is.numeric(selected$radius) ||
      !is.finite(selected$radius) ||
      selected$radius <= 0) {
    stop("The selected node radius is invalid.", call. = FALSE)
  }

  # --------------------------------------------------
  # Match trace edges to the complete layout
  # --------------------------------------------------

  if (!is.data.frame(node_trace$edges) ||
      !is.data.frame(node_trace$all_edges)) {
    stop("Trace edges must be data frames.", call. = FALSE)
  }

  if (!"pair_index" %in% names(node_trace$edges)) {
    stop("Trace edges must contain pair_index.", call. = FALSE)
  }

  selected_position <- match(
    selected_node$solution,
    solution_order
  )

  if (is.na(selected_position)) {
    stop(
      "The selected solution is missing from solution_order.",
      call. = FALSE
    )
  }

  n_solutions <- length(solution_order)

  if (direction == "from") {
    expected_pairs <- if (selected_position < n_solutions) {
      seq.int(selected_position, n_solutions - 1L)
    } else {
      integer()
    }
  } else {
    expected_pairs <- if (selected_position > 1L) {
      seq_len(selected_position - 1L)
    } else {
      integer()
    }
  }

  if (!setequal(
    unique(node_trace$edges$pair_index),
    expected_pairs
  )) {
    stop(
      "Trace edges do not match the requested direction.",
      call. = FALSE
    )
  }

  if (nrow(node_trace$edges) > 0L) {
    trace_edges <- get_tree_trace_geometry(
      trace = node_trace,
      tree_layout = tree_layout,
      solution_map = solution_map
    )

    for (i in expected_pairs) {
      pair_total <- sum(
        trace_edges$trace_cells[
          trace_edges$pair_index == i
        ]
      )

      if (pair_total != length(selected_ids)) {
        stop(
          "Trace counts do not conserve the selected cells.",
          call. = FALSE
        )
      }
    }
  } else {
    # At an endpoint there may be no edges in the requested direction.
    # Match the complete trace first, then retain an empty table with
    # the same coordinate columns.
    complete_geometry <- get_tree_trace_geometry(
      trace = list(
        edges = node_trace$all_edges,
        settings = node_trace$settings
      ),
      tree_layout = tree_layout,
      solution_map = solution_map
    )

    trace_edges <- complete_geometry[
      FALSE,
      ,
      drop = FALSE
    ]
  }

  # --------------------------------------------------
  # Draw trace, then redraw pies and labels on top
  # --------------------------------------------------

  polygons <- pie_data$polygons

  polygons$anchor_cluster <- factor(
    as.character(polygons$anchor_cluster),
    levels = names(base_plot$colours)
  )

  p <- base_plot$plot

  if (nrow(trace_edges) > 0L) {
    p <- p +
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
      )
  }

  # Redraw the pies above the trace lines so that lines do not
  # obscure the sectors or pass through node labels.
  p <- p +
ggplot2::geom_polygon(
      data = polygons,
      ggplot2::aes(
        x = x,
        y = y,
        group = wedge_id,
        fill = anchor_cluster
      ),
      colour = "grey35",
      linewidth = 0.1,
      show.legend = FALSE
    )

  # Outline the selected node in the trace colour.
  circle_angles <- seq(
    0,
    2 * pi,
    length.out = 97L
  )

  selected_outline <- data.frame(
    x = selected$x + selected$radius * cos(circle_angles),
    y = selected$plot_y + selected$radius * sin(circle_angles)
  )

  p <- p +
    ggplot2::geom_path(
      data = selected_outline,
      ggplot2::aes(x = x, y = y),
      colour = trace_colour,
      linewidth = 0.75,
      inherit.aes = FALSE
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
    ggplot2::labs(
      subtitle = paste(
        "Trace", direction,
        "resolution", selected_node$resolution,
        "cluster", selected_node$cluster
      ),
      caption = paste(
        "Grey edges: all cells on displayed connections.",
        "Trace colour: cells selected at the outlined node.",
        "Pie colours: composition relative to the pie anchor.",
        "Node area is proportional to cell count.",
        sep = "\n"
      )
    )

  list(
    plot = p,
    trace_edges = trace_edges,
    background_edges = base_plot$visible_edges,
    selected_cell_ids = selected_ids,
    trace_colour = trace_colour,
    colours = base_plot$colours,
    settings = list(
      direction = direction,
      selected_node = selected_node,
      pie_anchor = pie_data$settings$anchor,
      edge_fraction_threshold = edge_fraction_threshold
    )
  )
}
