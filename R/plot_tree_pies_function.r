#' Plot anchored cluster composition as pie nodes
#'
#' @param tree_layout Result from layout_cluster_tree().
#' @param pie_data Result from get_tree_pie_data().
#' @param colours Optional colours for the anchor clusters. Supply either
#'   an unnamed vector in anchor-cluster order or a named vector whose names
#'   match all anchor-cluster labels.
#' @param edge_fraction_threshold Minimum source or target fraction for an
#'   edge to be displayed.
#' @param edge_colour Colour for the tree edges.
#' @param label_colour Colour for node labels.
#' @param label_size Node-label text size.
#'
#' @return A list containing a ggplot, the colour mapping, visible edges,
#'   and plotting settings.
#'
#' @details Pie sectors show the composition of each node relative to the
#'   selected anchor. Node area is proportional to cell count. Edges show
#'   overlaps between adjacent solutions. The layout and pie data must be
#'   derived from the same assignments.
#'
#' @export
plot_tree_pies <- function(
    tree_layout,
    pie_data,
    colours = NULL,
    edge_fraction_threshold = 0.1,
    edge_colour = "grey65",
    label_colour = "black",
    label_size = 2.5
) {
  # --------------------------------------------------
  # Validate inputs
  # --------------------------------------------------

  if (!is.list(tree_layout) ||
      !all(c("nodes", "edges") %in% names(tree_layout))) {
    stop(
      "`tree_layout` must contain nodes and edges.",
      call. = FALSE
    )
  }

  if (!is.list(pie_data) ||
      !all(c("nodes", "polygons", "settings") %in% names(pie_data))) {
    stop(
      "`pie_data` must contain nodes, polygons and settings.",
      call. = FALSE
    )
  }

  if (!is.numeric(edge_fraction_threshold) ||
      length(edge_fraction_threshold) != 1L ||
      !is.finite(edge_fraction_threshold) ||
      edge_fraction_threshold < 0 ||
      edge_fraction_threshold > 1) {
    stop(
      "`edge_fraction_threshold` must be between 0 and 1.",
      call. = FALSE
    )
  }

  if (!is.numeric(label_size) ||
      length(label_size) != 1L ||
      !is.finite(label_size) ||
      label_size <= 0) {
    stop("`label_size` must be positive.", call. = FALSE)
  }

  layout_nodes <- tree_layout$nodes
  nodes <- pie_data$nodes
  polygons <- pie_data$polygons
  edges <- tree_layout$edges

  node_columns <- c(
    "resolution",
    "solution",
    "cluster",
    "n_cells",
    "x",
    "plot_y"
  )

  layout_node_columns <- c(
    "resolution",
    "cluster",
    "n_cells",
    "x",
    "plot_y"
  )

  polygon_columns <- c(
    "wedge_id",
    "anchor_cluster",
    "x",
    "y"
  )

  edge_columns <- c(
    "x",
    "y",
    "xend",
    "yend",
    "n_cells",
    "source_fraction",
    "target_fraction"
  )

  if (!all(layout_node_columns %in% names(layout_nodes)) ||
      !all(node_columns %in% names(nodes)) ||
      !all(polygon_columns %in% names(polygons)) ||
      !all(edge_columns %in% names(edges))) {
    stop("A node, polygon or edge table is incomplete.", call. = FALSE)
  }

  if (nrow(nodes) == 0L ||
      nrow(polygons) == 0L ||
      nrow(edges) == 0L) {
    stop("Node, polygon and edge tables must not be empty.", call. = FALSE)
  }

  if (anyNA(nodes[, node_columns, drop = FALSE]) ||
      anyNA(polygons[, polygon_columns, drop = FALSE]) ||
      anyNA(edges[, edge_columns, drop = FALSE])) {
    stop("Node, polygon or edge data contain missing values.", call. = FALSE)
  }

  if (!all(c("anchor", "anchor_clusters") %in% names(pie_data$settings))) {
    stop("Pie settings are missing the anchor information.", call. = FALSE)
  }

  # --------------------------------------------------
  # Check that geometry matches the supplied layout
  # --------------------------------------------------

  node_key <- function(resolution, cluster) {
    resolution <- as.character(resolution)
    cluster <- as.character(cluster)

paste0(
      nchar(resolution, type = "bytes"),
      ":",
      resolution,
      cluster
    )
  }

  layout_keys <- node_key(
    layout_nodes$resolution,
    layout_nodes$cluster
  )

  pie_keys <- node_key(
    nodes$resolution,
    nodes$cluster
  )

  if (anyDuplicated(layout_keys) ||
      anyDuplicated(pie_keys) ||
      !setequal(layout_keys, pie_keys)) {
    stop("Pie nodes do not match layout nodes.", call. = FALSE)
  }

  layout_index <- match(
    pie_keys,
    layout_keys
  )

  if (!isTRUE(all.equal(
    nodes$n_cells,
    layout_nodes$n_cells[layout_index],
    check.attributes = FALSE
  )) ||
      !isTRUE(all.equal(
        nodes$x,
        layout_nodes$x[layout_index],
        check.attributes = FALSE
      )) ||
      !isTRUE(all.equal(
        nodes$plot_y,
        layout_nodes$plot_y[layout_index],
        check.attributes = FALSE
      ))) {
    stop(
      "Pie node sizes or coordinates do not match the layout.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Set anchor-cluster colours
  # --------------------------------------------------

  anchor_clusters <- as.character(
    pie_data$settings$anchor_clusters
  )

  if (length(anchor_clusters) == 0L ||
      anyNA(anchor_clusters) ||
      anyDuplicated(anchor_clusters)) {
    stop("Anchor cluster labels are invalid.", call. = FALSE)
  }

  if (!all(as.character(polygons$anchor_cluster) %in% anchor_clusters)) {
    stop("A polygon has an unknown anchor cluster.", call. = FALSE)
  }

  if (is.null(colours)) {
    colours <- grDevices::hcl.colors(
      n = length(anchor_clusters),
      palette = "Dynamic"
    )

    names(colours) <- anchor_clusters
  } else {
    if (!is.character(colours) || anyNA(colours)) {
      stop("`colours` must be a character vector.", call. = FALSE)
    }

    if (is.null(names(colours))) {
      if (length(colours) != length(anchor_clusters)) {
        stop(
          "Supply one colour for every anchor cluster.",
          call. = FALSE
        )
      }

      names(colours) <- anchor_clusters
    } else {
      if (anyNA(names(colours)) ||
          anyDuplicated(names(colours)) ||
          !setequal(names(colours), anchor_clusters)) {
        stop(
          "Named colours must match the anchor cluster labels.",
          call. = FALSE
        )
      }

      colours <- colours[anchor_clusters]
    }
  }

  tryCatch(
    grDevices::col2rgb(colours),
    error = function(e) {
      stop("One or more colours are invalid.", call. = FALSE)
    }
  )

  polygons$anchor_cluster <- factor(
    as.character(polygons$anchor_cluster),
    levels = anchor_clusters
  )

  # --------------------------------------------------
  # Edge display and resolution axis
  # --------------------------------------------------

  visible_edges <- edges[
    edges$source_fraction >= edge_fraction_threshold |
      edges$target_fraction >= edge_fraction_threshold,
    ,
    drop = FALSE
  ]

  resolution_axis <- unique(
    nodes[, c("resolution", "plot_y"), drop = FALSE]
  )

  if (anyDuplicated(resolution_axis$resolution)) {
    stop(
      "A resolution has inconsistent axis coordinates.",
      call. = FALSE
    )
  }

  resolution_axis <- resolution_axis[
    order(resolution_axis$resolution),
    ,
    drop = FALSE
  ]

  anchor_resolution <- unique(
    nodes$resolution[
      nodes$solution == pie_data$settings$anchor
    ]
  )

  if (length(anchor_resolution) != 1L) {
    stop(
      "The anchor does not map to exactly one resolution.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Draw plot
  # --------------------------------------------------

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = visible_edges,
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
      values = colours,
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
      name = "Shared cells"
    ) +
    ggplot2::coord_equal(
      clip = "off"
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Clustering resolution",
      caption = paste(
        "Pie sectors show composition relative to the anchor.",
        "Node area is proportional to cell count."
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
    colours = colours,
    visible_edges = visible_edges,
    settings = list(
      anchor = pie_data$settings$anchor,
      anchor_resolution = anchor_resolution,
      edge_fraction_threshold = edge_fraction_threshold
    )
  )
}
