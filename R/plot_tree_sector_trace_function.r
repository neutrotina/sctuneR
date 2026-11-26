#' Plot the trace of a selected pie sector
#'
#' @param tree_layout Result from layout_cluster_tree().
#' @param pie_data Result from get_tree_pie_data().
#' @param sector_trace Result from get_tree_sector_trace().
#' @param solution_map Data frame mapping solutions to resolutions.
#' @param colours Optional anchor colours passed to plot_tree_pies().
#' @param edge_fraction_threshold Display threshold for grey edges.
#' @param edge_colour Colour for background edges.
#' @param outline_colour Colour used to outline the anchor node.
#' @param label_colour Colour for node labels.
#' @param label_size Size of node labels.
#'
#' @return A list containing the plot, traced edges, background edges,
#'   selected cell IDs, colours and settings.
#'
#' @details The trace colour is the selected sector's anchor colour.
#'   Non-zero trace edges are drawn regardless of the grey-edge display
#'   threshold. Grey widths represent total edge cells; coloured widths
#'   represent selected-sector cells, using the same linewidth scale.
#'
#' @export
plot_tree_sector_trace <- function(
    tree_layout,
    pie_data,
    sector_trace,
    solution_map,
    colours = NULL,
    edge_fraction_threshold = 0.1,
    edge_colour = "grey65",
    outline_colour = "black",
    label_colour = "black",
    label_size = 2.5
) {
  # --------------------------------------------------
  # Validate the sector trace
  # --------------------------------------------------

  if (!is.list(sector_trace) ||
      !all(
        c("edges", "all_edges", "selected_cell_ids", "settings") %in%
          names(sector_trace)
      )) {
    stop("`sector_trace` is missing required components.", call. = FALSE)
  }

  if (!is.list(sector_trace$settings) ||
      !all(
        c(
          "direction",
          "anchor_node",
          "selected_node",
          "solution_order"
        ) %in% names(sector_trace$settings)
      )) {
    stop("Sector-trace settings are incomplete.", call. = FALSE)
  }

  if (!is.list(pie_data) ||
      !all(c("nodes", "wedges", "polygons", "settings") %in%
        names(pie_data))) {
    stop("`pie_data` is missing required components.", call. = FALSE)
  }

  if (!"anchor" %in% names(pie_data$settings)) {
    stop("Pie settings do not contain an anchor.", call. = FALSE)
  }

  direction <- sector_trace$settings$direction
  anchor_node <- sector_trace$settings$anchor_node
  selected_node <- sector_trace$settings$selected_node
  solution_order <- sector_trace$settings$solution_order
  selected_ids <- sector_trace$selected_cell_ids

  if (!is.character(direction) ||
      length(direction) != 1L ||
      is.na(direction) ||
      !direction %in% c("both", "from", "to")) {
    stop(
      "Direction must be 'both', 'from' or 'to'.",
      call. = FALSE
    )
  }

  node_fields <- c("resolution", "cluster", "solution")

  if (!is.list(anchor_node) ||
      !all(node_fields %in% names(anchor_node))) {
    stop("Anchor-node settings are incomplete.", call. = FALSE)
  }

  if (!is.list(selected_node) ||
      !all(node_fields %in% names(selected_node))) {
    stop("Selected-node settings are incomplete.", call. = FALSE)
  }

  if (length(selected_ids) == 0L ||
      anyNA(selected_ids) ||
      anyDuplicated(selected_ids)) {
    stop("Selected cell IDs are invalid.", call. = FALSE)
  }

  if (!identical(
    as.character(anchor_node$solution),
    as.character(pie_data$settings$anchor)
  )) {
    stop(
      "The sector anchor must match the pie-colour anchor.",
      call. = FALSE
    )
  }

  if (!is.character(outline_colour) ||
      length(outline_colour) != 1L ||
      is.na(outline_colour) ||
      !nzchar(outline_colour)) {
    stop("`outline_colour` must be one colour.", call. = FALSE)
  }

  tryCatch(
grDevices::col2rgb(outline_colour),
    error = function(e) {
      stop("`outline_colour` is invalid.", call. = FALSE)
    }
  )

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

  # --------------------------------------------------
  # Match the anchor and selected sector to the pie data
  # --------------------------------------------------

  nodes <- pie_data$nodes
  wedges <- pie_data$wedges

  required_node_columns <- c(
    "resolution",
    "solution",
    "cluster",
    "x",
    "plot_y",
    "radius"
  )

  required_wedge_columns <- c(
    "solution",
    "cluster",
    "anchor_cluster",
    "n_cells"
  )

  if (!all(required_node_columns %in% names(nodes))) {
    stop("Pie nodes are missing required columns.", call. = FALSE)
  }

  if (!all(required_wedge_columns %in% names(wedges))) {
    stop("Pie wedges are missing required columns.", call. = FALSE)
  }

  find_pie_node <- function(node, label) {
    idx <- which(
      nodes$resolution == node$resolution &
        as.character(nodes$solution) ==
          as.character(node$solution) &
        as.character(nodes$cluster) ==
          as.character(node$cluster)
    )

    if (length(idx) != 1L) {
      stop(
        label,
        " was not uniquely found in the pie layout.",
        call. = FALSE
      )
    }

    nodes[idx, , drop = FALSE]
  }

  anchor_pie_node <- find_pie_node(
    anchor_node,
    "Anchor node"
  )

  # Check that the selected node also exists in this layout.
  find_pie_node(
    selected_node,
    "Selected node"
  )

  if (!is.numeric(anchor_pie_node$radius) ||
      !is.finite(anchor_pie_node$radius) ||
      anchor_pie_node$radius <= 0) {
    stop("Anchor node radius is invalid.", call. = FALSE)
  }

  selected_wedge <- wedges[
    as.character(wedges$solution) ==
      as.character(selected_node$solution) &
      as.character(wedges$cluster) ==
        as.character(selected_node$cluster) &
      as.character(wedges$anchor_cluster) ==
        as.character(anchor_node$cluster),
    ,
    drop = FALSE
  ]

  if (nrow(selected_wedge) != 1L) {
    stop(
      "The selected sector was not uniquely found in the pie data.",
      call. = FALSE
    )
  }

  if (selected_wedge$n_cells != length(selected_ids)) {
    stop(
      "The selected sector count does not match the trace.",
      call. = FALSE
    )
  }

  anchor_cluster <- as.character(
    anchor_node$cluster
  )

  if (!anchor_cluster %in% names(base_plot$colours)) {
    stop("The anchor cluster has no pie colour.", call. = FALSE)
  }

  trace_colour <- unname(
    base_plot$colours[anchor_cluster]
  )

  # --------------------------------------------------
  # Match trace edges and check direction
  # --------------------------------------------------

  if (!is.data.frame(sector_trace$edges) ||
      !is.data.frame(sector_trace$all_edges)) {
    stop("Trace edges must be data frames.", call. = FALSE)
  }

  if (!"pair_index" %in% names(sector_trace$edges)) {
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
  } else if (direction == "to") {
    expected_pairs <- if (selected_position > 1L) {
      seq_len(selected_position - 1L)
    } else {
      integer()
    }
  } else {
    expected_pairs <- seq_len(n_solutions - 1L)
  }

  if (!setequal(
    unique(sector_trace$edges$pair_index),
    expected_pairs
  )) {
    stop(
"Trace edges do not match the requested direction.",
      call. = FALSE
    )
  }

  if (nrow(sector_trace$edges) > 0L) {
    trace_edges <- get_tree_trace_geometry(
      trace = sector_trace,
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
    # At an endpoint there may be no edges in the chosen direction.
    complete_geometry <- get_tree_trace_geometry(
      trace = list(
        edges = sector_trace$all_edges,
        settings = sector_trace$settings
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
  # Draw trace, pies and anchor outline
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

  # Redraw pies above the trace so the lines do not obscure sectors.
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

  circle_angles <- seq(
    0,
    2 * pi,
    length.out = 97L
  )

  anchor_outline <- data.frame(
    x = anchor_pie_node$x +
      anchor_pie_node$radius * cos(circle_angles),
    y = anchor_pie_node$plot_y +
      anchor_pie_node$radius * sin(circle_angles)
  )

  p <- p +
    ggplot2::geom_path(
      data = anchor_outline,
      ggplot2::aes(x = x, y = y),
      colour = outline_colour,
      linewidth = 1,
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
        "| anchor: resolution", anchor_node$resolution,
        "cluster", anchor_node$cluster,
        "| selected sector: resolution", selected_node$resolution,
        "cluster", selected_node$cluster
      ),
      caption = paste(
        "Black outline: anchor node.",
        "Coloured edges: cells in the selected sector.",
        "Grey edges: all cells on displayed connections.",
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
      anchor_node = anchor_node,
      selected_node = selected_node,
      outline_colour = outline_colour,
      edge_fraction_threshold = edge_fraction_threshold
    )
  )
}
