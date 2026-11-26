#' Highlight changes in a clustering tree
#'
#' @param tree_layout Result from [layout_cluster_tree()].
#' @param major_branch_threshold Minimum source or target fraction used
#'   when identifying major split or merge branches.
#' @param display_edge_threshold Minimum source or target fraction for
#'   displaying a background edge. Highlighted edges remain visible.
#' @param split_colour Colour for split edges.
#' @param merge_colour Colour for merge edges.
#' @param both_colour Colour for edges classified as both split and merge.
#' @param background_edge_colour Colour for background edges.
#' @param node_fill Fill colour for nodes.
#' @param node_border Border colour for nodes.
#'
#' @return A list containing the plot, node and edge tables, visible and
#'   highlighted edges, and threshold settings.
#'
#' @details Splits and merges describe changes in cluster assignments
#'   between adjacent solutions; they are not biological lineages.
#'
#' @export
plot_cluster_tree_changes <- function(
    tree_layout,
    major_branch_threshold = 0.1,
    display_edge_threshold = 0.1,
    split_colour = "#D34186",
    merge_colour = "#118993",
    both_colour = "#8050A0",
    background_edge_colour = "grey75",
    node_fill = "grey75",
    node_border = "grey25"
) {
  # --------------------------------------------------
  # Validate inputs
  # --------------------------------------------------

  if (!is.list(tree_layout)) {
    stop("`tree_layout` must be a list.", call. = FALSE)
  }

  if (!all(c("nodes", "edges") %in% names(tree_layout))) {
    stop(
      "`tree_layout` must contain nodes and edges.",
      call. = FALSE
    )
  }

  valid_threshold <- function(x) {
    is.numeric(x) &&
      length(x) == 1L &&
      is.finite(x) &&
      x >= 0 &&
      x <= 1
  }

  if (!valid_threshold(major_branch_threshold)) {
    stop(
      "`major_branch_threshold` must be between 0 and 1.",
      call. = FALSE
    )
  }

  if (!valid_threshold(display_edge_threshold)) {
    stop(
      "`display_edge_threshold` must be between 0 and 1.",
      call. = FALSE
    )
  }

  nodes <- tree_layout$nodes
  edges <- tree_layout$edges

  node_columns <- c(
    "step",
    "resolution",
    "plot_y",
    "x",
    "cluster",
    "n_cells"
  )

  edge_columns <- c(
    "from_id",
    "to_id",
    "x",
    "y",
    "xend",
    "yend",
    "n_cells",
    "source_fraction",
    "target_fraction"
  )

  if (!all(node_columns %in% names(nodes))) {
    stop("The node table is missing required columns.", call. = FALSE)
  }

  if (!all(edge_columns %in% names(edges))) {
    stop("The edge table is missing required columns.", call. = FALSE)
  }

  if (nrow(nodes) == 0L || nrow(edges) == 0L) {
    stop("Node and edge tables must not be empty.", call. = FALSE)
  }

  if (anyNA(nodes[, node_columns])) {
    stop("The node table contains missing values.", call. = FALSE)
  }

  if (anyNA(edges[, edge_columns])) {
    stop("The edge table contains missing values.", call. = FALSE)
  }

  fractions <- c(
    edges$source_fraction,
    edges$target_fraction
  )

  if (any(!is.finite(fractions))) {
    stop("Edge fractions must be finite.", call. = FALSE)
  }

  if (any(fractions < 0 | fractions > 1)) {
    stop("Edge fractions must be between 0 and 1.", call. = FALSE)
  }

  # --------------------------------------------------
  # Classify changes using the complete edge table
  # --------------------------------------------------

  edges$n_major_targets <- stats::ave(
    as.integer(
      edges$source_fraction >= major_branch_threshold
    ),
    edges$from_id,
    FUN = sum
  )

  edges$n_major_sources <- stats::ave(
    as.integer(
      edges$target_fraction >= major_branch_threshold
    ),
    edges$to_id,
    FUN = sum
  )

  edges$highlight_split <- (
    edges$n_major_targets >= 2 &
      edges$source_fraction >= major_branch_threshold
  )

  edges$highlight_merge <- (
    edges$n_major_sources >= 2 &
      edges$target_fraction >= major_branch_threshold
  )

  edges$change_type <- NA_character_

  edges$change_type[
    edges$highlight_split & !edges$highlight_merge
  ] <- "Split"

  edges$change_type[
    !edges$highlight_split & edges$highlight_merge
  ] <- "Merge"

  edges$change_type[
    edges$highlight_split & edges$highlight_merge
  ] <- "Both"

  edges$change_type <- factor(
    edges$change_type,
    levels = c("Split", "Merge", "Both")
  )

  # Keep flagged edges visible even if the display threshold
  # is set higher than the branch threshold.
  visible <- (
    edges$source_fraction >= display_edge_threshold |
      edges$target_fraction >= display_edge_threshold |
      edges$highlight_split |
      edges$highlight_merge
  )

  visible_edges <- edges[
    visible,
    ,
    drop = FALSE
  ]

  highlighted_edges <- edges[
    edges$highlight_split | edges$highlight_merge,
    ,
    drop = FALSE
  ]

  # --------------------------------------------------
  # Resolution axis
  # --------------------------------------------------

  resolution_axis <- unique(
nodes[, c("step", "resolution", "plot_y"), drop = FALSE]
  )

  if (anyDuplicated(resolution_axis$step)) {
    stop(
      "A resolution step has inconsistent axis coordinates.",
      call. = FALSE
    )
  }

  resolution_axis <- resolution_axis[
    order(resolution_axis$step),
    ,
    drop = FALSE
  ]

  # --------------------------------------------------
  # Plot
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
      colour = background_edge_colour,
      alpha = 0.8,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"),
        type = "closed"
      )
    ) +
    ggplot2::geom_segment(
      data = highlighted_edges,
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linewidth = n_cells,
        colour = change_type
      ),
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
        size = n_cells
      ),
      shape = 21,
      fill = node_fill,
      colour = node_border,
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
    ggplot2::scale_colour_manual(
      values = c(
        Split = split_colour,
        Merge = merge_colour,
        Both = both_colour
      ),
      name = "Change to inspect"
    ) +
    ggplot2::scale_y_continuous(
      breaks = resolution_axis$plot_y,
      labels = resolution_axis$resolution
    ) +
    ggplot2::scale_size_area(
      max_size = 13,
      name = "Cells in cluster"
    ) +
    ggplot2::scale_linewidth(
      range = c(0.5, 2),
      name = "Shared cells"
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Clustering resolution"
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
    nodes = nodes,
    edges = edges,
    visible_edges = visible_edges,
    highlighted_edges = highlighted_edges,
    settings = list(
      major_branch_threshold = major_branch_threshold,
      display_edge_threshold = display_edge_threshold
    )
  )
}

# USAGE
# test_tree_change_plot()
# the result also retains
# tree_changes_initial$edges
# tree_changes_initial$visible_edges
# tree_changes_initial$highlighted_edges
# tree_changes_initial$settings
