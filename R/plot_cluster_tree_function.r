#' Build a clustering-resolution tree
#'
#' @param seu A Seurat object containing clustering assignments in metadata.
#' @param prefix Prefix identifying clustering-resolution columns.
#' @param node_colour Colour of the nodes in the initial plot.
#' @param edge_colour Colour of the edges in the initial plot.
#' @param min_cells Minimum number of shared cells for an edge to be
#'   displayed. The returned edge table retains all non-zero overlaps.
#'
#' @return A list containing the initial plot, node and edge tables,
#'   displayed edges, clustering columns and resolutions.
#'
#' @details Edges represent shared cells between adjacent clustering
#'   solutions, not biological lineages or temporal transitions.
#'
#' @export
plot_cluster_tree <- function(
    seu,
    prefix = "SCT_snn_res.",
    node_colour = "#287D78",
    edge_colour = "grey45",
    min_cells = 1L
) {
  if (!inherits(seu, "Seurat")) {
    stop("`seu` must be a Seurat object.", call. = FALSE)
  }

  if (!is.character(prefix) ||
      length(prefix) != 1L ||
      is.na(prefix) ||
      !nzchar(prefix)) {
    stop("`prefix` must be a non-empty string.", call. = FALSE)
  }

  if (!is.numeric(min_cells) ||
      length(min_cells) != 1L ||
      is.na(min_cells) ||
      min_cells < 1 ||
      min_cells != floor(min_cells)) {
    stop("`min_cells` must be a positive whole number.", call. = FALSE)
  }

  meta <- seu[[]]

  columns <- names(meta)[startsWith(names(meta), prefix)]

  if (length(columns) < 2L) {
    stop(
      "At least two clustering columns are required.",
      call. = FALSE
    )
  }

  # Sort resolutions numerically, not alphabetically.
  suffixes <- substring(columns, nchar(prefix) + 1L)
  resolutions <- suppressWarnings(as.numeric(suffixes))

  if (anyNA(resolutions)) {
    stop(
      "All matching column names must end in a numeric resolution.",
      call. = FALSE
    )
  }

  if (anyDuplicated(resolutions)) {
    stop("Resolution values must be unique.", call. = FALSE)
  }

  resolution_order <- order(resolutions)

  columns <- columns[resolution_order]
  resolutions <- resolutions[resolution_order]

  assignments <- lapply(
    meta[, columns, drop = FALSE],
    as.character
  )

  if (any(vapply(assignments, anyNA, logical(1)))) {
    stop(
      "Clustering assignments contain missing values.",
      call. = FALSE
    )
  }

  if (any(vapply(
    assignments,
    function(x) any(!nzchar(x)),
    logical(1)
  ))) {
    stop(
      "Clustering assignments contain empty labels.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Nodes: one row per cluster at each resolution
  # --------------------------------------------------

  nodes <- do.call(
    rbind,
    lapply(seq_along(columns), function(i) {
      counts <- table(assignments[[i]])

      data.frame(
        step = i,
        resolution = resolutions[i],
        cluster = names(counts),
        n_cells = as.integer(counts),
        row.names = NULL
      )
    })
  )

  # Place clusters in numeric order when all labels are numeric;
  # otherwise use alphabetical order.
  nodes$y <- NA_real_

  for (i in seq_along(columns)) {
    idx <- which(nodes$step == i)
    labels <- nodes$cluster[idx]
    numeric_labels <- suppressWarnings(as.numeric(labels))

    if (all(!is.na(numeric_labels))) {
      label_order <- order(numeric_labels, labels)
    } else {
      label_order <- order(labels)
    }

    ordered_idx <- idx[label_order]

    nodes$y[ordered_idx] <- rev(seq_along(ordered_idx))
  }

  # --------------------------------------------------
  # Edges: overlap between adjacent resolutions
  # --------------------------------------------------

  edges <- do.call(
    rbind,
    lapply(seq_len(length(columns) - 1L), function(i) {
      overlap <- table(
        from = assignments[[i]],
        to = assignments[[i + 1L]]
      )

      edge <- as.data.frame(
        overlap,
        stringsAsFactors = FALSE
      )

      names(edge) <- c("from_cluster", "to_cluster", "n_cells")

      edge <- edge[edge$n_cells > 0L, , drop = FALSE]

      edge$from_cluster <- as.character(edge$from_cluster)
      edge$to_cluster <- as.character(edge$to_cluster)

      edge$from_step <- i
      edge$to_step <- i + 1L
      edge$from_resolution <- resolutions[i]
      edge$to_resolution <- resolutions[i + 1L]

source_nodes <- nodes[nodes$step == i, , drop = FALSE]
      target_nodes <- nodes[nodes$step == i + 1L, , drop = FALSE]

      source_match <- match(
        edge$from_cluster,
        source_nodes$cluster
      )

      target_match <- match(
        edge$to_cluster,
        target_nodes$cluster
      )

      edge$from_y <- source_nodes$y[source_match]
      edge$to_y <- target_nodes$y[target_match]

      edge$source_size <- source_nodes$n_cells[source_match]
      edge$target_size <- target_nodes$n_cells[target_match]

      edge$source_fraction <- edge$n_cells / edge$source_size
      edge$target_fraction <- edge$n_cells / edge$target_size

      edge
    })
  )

  rownames(nodes) <- NULL
  rownames(edges) <- NULL

  # Keep all edges in the returned data; filter only the display.
  shown_edges <- edges[
    edges$n_cells >= min_cells,
    ,
    drop = FALSE
  ]

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = shown_edges,
      ggplot2::aes(
        x = from_step,
        y = from_y,
        xend = to_step,
        yend = to_y,
        linewidth = n_cells,
        alpha = target_fraction
      ),
      colour = edge_colour
    ) +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(
        x = step,
        y = y,
        size = n_cells
      ),
      colour = node_colour
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(
        x = step,
        y = y,
        label = cluster
      ),
      colour = "black",
      size = 2.5
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_along(resolutions),
      labels = resolutions
    ) +
    ggplot2::scale_size_area(
      max_size = 9,
      name = "Cells in cluster"
    ) +
    ggplot2::scale_linewidth(
      range = c(0.15, 1.5),
      name = "Shared cells"
    ) +
    ggplot2::scale_alpha(
      range = c(0.15, 0.85),
      limits = c(0, 1),
      name = "Fraction of target"
    ) +
    ggplot2::labs(
      x = "Clustering resolution",
      y = NULL
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )

  list(
    plot = p,
    nodes = nodes,
    edges = edges,
    displayed_edges = shown_edges,
    columns = columns,
    resolutions = resolutions
  )
}
# usage
# cluster_tree <- plot_cluster_tree(
# seu,
# prefix = "SCT_snn_res."
# )
# cluster_tree$plot
#' Arrange a clustering-resolution tree
#'
#' @param tree Result from [plot_cluster_tree()].
#' @param min_cells Minimum number of shared cells for an edge to be displayed.
#' @param min_target_fraction Minimum fraction of the target node for an edge
#'   to be displayed.
#' @param node_colours Optional colours for the resolution levels.
#' @param edge_colours Colours used for the shared-cell gradient.
#'
#' @return A list containing the arranged plot, node and complete edge tables,
#'   displayed edges and core edges used to construct the layout.
#'
#' @details Display thresholds filter the plot, not the complete edge table.
#'   The largest incoming overlap for each target node is used to construct
#'   the layout; other overlaps remain available in the returned edge table.
#'
#' @export
layout_cluster_tree <- function(
    tree,
    min_cells = 1L,
    min_target_fraction = 0.1,
    node_colours = NULL,
    edge_colours = c("#258C9B", "#64C787", "#F4C86A", "#FC387E")
) {
  if (!is.list(tree)) {
    stop("`tree` must be the result of plot_cluster_tree().")
  }

  required <- c("nodes", "edges", "resolutions")

  if (!all(required %in% names(tree))) {
    stop(
      "`tree` must contain nodes, edges and resolutions."
    )
  }

  if (!is.numeric(min_cells) ||
      length(min_cells) != 1L ||
      is.na(min_cells) ||
      min_cells < 1 ||
      min_cells != floor(min_cells)) {
    stop("`min_cells` must be a positive whole number.")
  }
  if (!is.numeric(min_target_fraction) ||
      length(min_target_fraction) != 1L ||
      is.na(min_target_fraction) ||
      min_target_fraction < 0 ||
      min_target_fraction > 1) {
    stop("`min_target_fraction` must be between 0 and 1.")
  }

  nodes <- tree$nodes
  edges <- tree$edges
  resolutions <- tree$resolutions

  # Give every resolution-cluster combination a unique ID.
  nodes$id <- paste0("node_", seq_len(nrow(nodes)))

  node_key <- paste(
    nodes$step,
    nodes$cluster,
    sep = "\r"
  )

  if (anyDuplicated(node_key)) {
    stop("Duplicate resolution-cluster combinations found.")
  }

  from_key <- paste(
    edges$from_step,
    edges$from_cluster,
    sep = "\r"
  )

  to_key <- paste(
    edges$to_step,
    edges$to_cluster,
    sep = "\r"
  )

  from_index <- match(from_key, node_key)
  to_index <- match(to_key, node_key)

  if (anyNA(from_index) || anyNA(to_index)) {
    stop("Some edges could not be matched to nodes.")
  }

  edges$from_id <- nodes$id[from_index]
  edges$to_id <- nodes$id[to_index]

  # Choose the largest incoming overlap for each target node.
  # Ties are resolved consistently using the source node ID.
  core_order <- order(
    edges$to_id,
    -edges$n_cells,
    edges$from_id
  )

  core_edges <- edges[core_order, , drop = FALSE]
  core_edges <- core_edges[
    !duplicated(core_edges$to_id),
    ,
    drop = FALSE
  ]

  graph_edges <- data.frame(
    from = core_edges$from_id,
    to = core_edges$to_id
  )

  graph_nodes <- data.frame(
    name = nodes$id
  )

  graph <- igraph::graph_from_data_frame(
    d = graph_edges,
    directed = TRUE,
    vertices = graph_nodes
  )

  layout <- igraph::layout_with_sugiyama(
    graph,
    layers = nodes$step
  )$layout

  # igraph returns layout rows in graph vertex order.
  vertex_names <- igraph::vertex_attr(graph, "name")
  layout_index <- match(nodes$id, vertex_names)

  if (anyNA(layout_index)) {
    stop("Some nodes could not be matched to the graph layout.")
  }

  nodes$x <- layout[layout_index, 1]

  # Keep resolutions in their supplied numerical order,
  # with the lowest resolution at the top.
  nodes$plot_y <- -nodes$step

  edges$x <- nodes$x[from_index]
  edges$y <- nodes$plot_y[from_index]
  edges$xend <- nodes$x[to_index]
  edges$yend <- nodes$plot_y[to_index]

  # Filter the drawing only; retain the complete edge table.
  shown_edges <- edges[
    edges$n_cells >= min_cells &
      edges$target_fraction >= min_target_fraction,
    ,
    drop = FALSE
  ]


  nodes$resolution_label <- factor(
    as.character(nodes$resolution),
    levels = as.character(resolutions)
  )

   p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = shown_edges,
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        colour = n_cells,
        linewidth = n_cells
      ),
      alpha = 0.85,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(
        x = x,
        y = plot_y,
        size = n_cells,
        fill = resolution_label
      ),
      shape = 21,
      colour = "grey25",
      stroke = 0.3
    ) +
    ggplot2::geom_text(
      data = nodes,
      ggplot2::aes(
        x = x,
        y = plot_y,
        label = cluster
      ),
      colour = "black",
      size = 3
    ) +
    ggplot2::scale_y_continuous(
      breaks = -seq_along(resolutions),
      labels = resolutions
    ) +
    ggplot2::scale_size_area(
      max_size = 13,
      name = "Cells in cluster"
    ) +
    ggplot2::scale_colour_gradientn(
      colours = edge_colours,
      name = "Shared cells"
    ) +
    ggplot2::scale_linewidth(
      range = c(0.5, 2),
      name = "Shared cells"
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Clustering resolution",
      fill = "Resolution"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )

  if (!is.null(node_colours)) {
    if (length(node_colours) < length(resolutions)) {
      stop(
        "`node_colours` needs at least one colour per resolution."
      )
    }

    p <- p +
      ggplot2::scale_fill_manual(
        values = node_colours[seq_along(resolutions)]
      )
  }

  list(
    plot = p,
    nodes = nodes,
    edges = edges,
    displayed_edges = shown_edges,
    core_edges = core_edges
  )
}

# USAGE
# this runs on the result of plot_cluster_tree
# cluster_tree_layout <- layout_cluster_tree(
#  cluster_tree
#)
# cluster_tree_layout$plot
