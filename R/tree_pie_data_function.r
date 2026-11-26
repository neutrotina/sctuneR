#' Prepare pie geometry for an anchored clustering tree
#'
#' @param tree_layout Result from layout_cluster_tree().
#' @param composition Result from get_tree_anchor_composition().
#' @param solution_map Data frame containing solution and resolution columns.
#' @param max_radius Radius of the largest node in layout-coordinate units.
#' @param segments_per_circle Approximate polygon segments for a full circle.
#'
#' @return A list containing matched nodes, wedge information, polygon
#'   coordinates and geometry settings.
#'
#' @details Node area is proportional to cell count. The layout and
#'   composition should be created from the same cell assignments.
#'   Matching node totals is checked but cannot by itself prove that
#'   the two inputs came from identical assignments.
#'
#' @export
get_tree_pie_data <- function(
    tree_layout,
    composition,
    solution_map,
    max_radius = 0.35,
    segments_per_circle = 96L
) {
  # --------------------------------------------------
  # Validate inputs
  # --------------------------------------------------

  if (!is.list(tree_layout) || !"nodes" %in% names(tree_layout)) {
    stop("`tree_layout` must contain a node table.", call. = FALSE)
  }

  if (!is.list(composition) ||
      !all(c("data", "anchor", "anchor_clusters") %in% names(composition))) {
    stop("`composition` is missing required components.", call. = FALSE)
  }

  if (!is.data.frame(solution_map) ||
      !all(c("solution", "resolution") %in% names(solution_map))) {
    stop(
      "`solution_map` must contain solution and resolution columns.",
      call. = FALSE
    )
  }

  if (!is.numeric(max_radius) ||
      length(max_radius) != 1L ||
      !is.finite(max_radius) ||
      max_radius <= 0) {
    stop("`max_radius` must be positive.", call. = FALSE)
  }

  if (!is.numeric(segments_per_circle) ||
      length(segments_per_circle) != 1L ||
      !is.finite(segments_per_circle) ||
      segments_per_circle < 8 ||
      segments_per_circle != floor(segments_per_circle)) {
    stop(
      "`segments_per_circle` must be a whole number of at least 8.",
      call. = FALSE
    )
  }

  nodes <- tree_layout$nodes
  wedges <- composition$data

  if (!is.data.frame(nodes) || !is.data.frame(wedges)) {
    stop("Nodes and composition must be data frames.", call. = FALSE)
  }

  node_columns <- c(
    "resolution",
    "cluster",
    "n_cells",
    "x",
    "plot_y"
  )

  wedge_columns <- c(
    "solution",
    "cluster",
    "anchor_cluster",
    "n_cells",
    "node_size",
    "proportion"
  )

  if (!all(node_columns %in% names(nodes))) {
    stop("The node table is missing required columns.", call. = FALSE)
  }

  if (!all(wedge_columns %in% names(wedges))) {
    stop(
      "The composition table is missing required columns.",
      call. = FALSE
    )
  }

  if (nrow(nodes) == 0L || nrow(wedges) == 0L) {
    stop("Nodes and composition must not be empty.", call. = FALSE)
  }

  if (anyNA(nodes[, node_columns, drop = FALSE]) ||
      anyNA(wedges[, wedge_columns, drop = FALSE])) {
    stop("Nodes or composition contain missing values.", call. = FALSE)
  }

  if (!is.numeric(solution_map$resolution) ||
      any(!is.finite(solution_map$resolution))) {
    stop("Solution-map resolutions must be finite numbers.", call. = FALSE)
  }

  solution_map$solution <- as.character(solution_map$solution)

  if (anyNA(solution_map$solution) ||
      any(!nzchar(trimws(solution_map$solution))) ||
      anyDuplicated(solution_map$solution) ||
      anyDuplicated(solution_map$resolution)) {
    stop(
      "Solution names and resolutions must each be unique.",
      call. = FALSE
    )
  }

  if (!setequal(
unique(nodes$resolution),
    solution_map$resolution
  )) {
    stop(
      "The solution map does not match the layout resolutions.",
      call. = FALSE
    )
  }

  if (!is.numeric(nodes$x) ||
      !is.numeric(nodes$plot_y) ||
      !is.numeric(nodes$n_cells) ||
      any(!is.finite(nodes$x)) ||
      any(!is.finite(nodes$plot_y)) ||
      any(!is.finite(nodes$n_cells)) ||
      any(nodes$n_cells <= 0)) {
    stop("Node coordinates and sizes are invalid.", call. = FALSE)
  }

  numeric_wedge_columns <- c(
    "n_cells",
    "node_size",
    "proportion"
  )

  if (!all(vapply(
    wedges[, numeric_wedge_columns, drop = FALSE],
    is.numeric,
    logical(1)
  ))) {
    stop("Wedge counts and proportions must be numeric.", call. = FALSE)
  }

  if (any(!is.finite(as.matrix(
    wedges[, numeric_wedge_columns, drop = FALSE]
  )))) {
    stop("Wedge counts and proportions must be finite.", call. = FALSE)
  }

  if (any(wedges$n_cells <= 0) ||
      any(wedges$node_size <= 0) ||
      any(wedges$proportion <= 0) ||
      any(wedges$proportion > 1)) {
    stop("Wedge counts or proportions are invalid.", call. = FALSE)
  }

  # --------------------------------------------------
  # Match nodes and composition
  # --------------------------------------------------

  nodes$cluster <- as.character(nodes$cluster)

  nodes$solution <- solution_map$solution[
    match(
      nodes$resolution,
      solution_map$resolution
    )
  ]

  wedges$solution <- as.character(wedges$solution)
  wedges$cluster <- as.character(wedges$cluster)
  wedges$anchor_cluster <- as.character(wedges$anchor_cluster)

  anchor_clusters <- as.character(
    composition$anchor_clusters
  )

  if (length(anchor_clusters) == 0L ||
      anyNA(anchor_clusters) ||
      anyDuplicated(anchor_clusters)) {
    stop("Anchor cluster labels are invalid.", call. = FALSE)
  }

  if (!all(wedges$anchor_cluster %in% anchor_clusters)) {
    stop("A wedge has an unknown anchor cluster.", call. = FALSE)
  }

  # Length-prefixing makes solution/cluster keys unambiguous.
  node_key <- function(solution, cluster) {
    paste0(
      nchar(solution, type = "bytes"),
      ":",
      solution,
      cluster
    )
  }

  node_keys <- node_key(
    nodes$solution,
    nodes$cluster
  )

  wedge_keys <- node_key(
    wedges$solution,
    wedges$cluster
  )

  if (anyDuplicated(node_keys)) {
    stop("Layout contains duplicate nodes.", call. = FALSE)
  }

  if (!setequal(node_keys, unique(wedge_keys))) {
    stop(
      "Layout nodes and composition nodes do not match.",
      call. = FALSE
    )
  }

  if (anyDuplicated(
    wedges[, c("solution", "cluster", "anchor_cluster")]
  )) {
    stop(
      "Composition contains duplicate node-anchor entries.",
      call. = FALSE
    )
  }

  wedge_node_index <- match(
    wedge_keys,
    node_keys
  )

  if (any(wedges$node_size != nodes$n_cells[wedge_node_index])) {
    stop(
      "Composition node sizes do not match the layout.",
      call. = FALSE
    )
  }

  if (!isTRUE(all.equal(
    wedges$proportion,
    wedges$n_cells / wedges$node_size,
    tolerance = 1e-10,
    check.attributes = FALSE
  ))) {
    stop(
      "Wedge proportions do not match their counts.",
      call. = FALSE
    )
  }

  wedge_totals <- vapply(
    seq_len(nrow(nodes)),
    function(i) {
      sum(wedges$n_cells[wedge_node_index == i])
    },
    numeric(1)
  )

  if (any(wedge_totals != nodes$n_cells)) {
    stop(
      "Wedge counts do not sum to every node size.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Set node radii and wedge angles
  # --------------------------------------------------

  nodes$pie_node_id <- paste0(
    "pie_node_",
    seq_len(nrow(nodes))
  )

  nodes$radius <- max_radius * sqrt(
    nodes$n_cells / max(nodes$n_cells)
  )

  wedges$node_index <- wedge_node_index
  wedges$anchor_order <- match(
    wedges$anchor_cluster,
    anchor_clusters
  )

  wedges <- wedges[
    order(wedges$node_index, wedges$anchor_order),
    ,
    drop = FALSE
  ]

rownames(wedges) <- NULL

  wedges$pie_node_id <- nodes$pie_node_id[wedges$node_index]
  wedges$x <- nodes$x[wedges$node_index]
  wedges$y <- nodes$plot_y[wedges$node_index]
  wedges$radius <- nodes$radius[wedges$node_index]

  wedges$angle_start <- NA_real_
  wedges$angle_end <- NA_real_

  for (i in seq_len(nrow(nodes))) {
    idx <- which(wedges$node_index == i)

    ends <- pi / 2 + 2 * pi * cumsum(
      wedges$proportion[idx]
    )

    wedges$angle_start[idx] <- c(
      pi / 2,
      ends[-length(ends)]
    )

    wedges$angle_end[idx] <- ends
  }

  wedges$wedge_id <- paste0(
    "wedge_",
    seq_len(nrow(wedges))
  )

  # --------------------------------------------------
  # Generate polygon coordinates
  # --------------------------------------------------

  polygons <- lapply(seq_len(nrow(wedges)), function(i) {
    wedge <- wedges[i, ]

    n_arc <- max(
      2L,
      as.integer(
        ceiling(segments_per_circle * wedge$proportion)
      )
    ) + 1L

    angles <- seq(
      wedge$angle_start,
      wedge$angle_end,
      length.out = n_arc
    )

    data.frame(
      wedge_id = wedge$wedge_id,
      pie_node_id = wedge$pie_node_id,
      solution = wedge$solution,
      cluster = wedge$cluster,
      anchor_cluster = wedge$anchor_cluster,
      x = c(
        wedge$x,
        wedge$x + wedge$radius * cos(angles)
      ),
      y = c(
        wedge$y,
        wedge$y + wedge$radius * sin(angles)
      ),
      row.names = NULL
    )
  })

  polygons <- do.call(rbind, polygons)
  rownames(polygons) <- NULL

  list(
    nodes = nodes,
    wedges = wedges,
    polygons = polygons,
    settings = list(
      anchor = composition$anchor,
      anchor_clusters = anchor_clusters,
      max_radius = max_radius,
      segments_per_circle = as.integer(segments_per_circle)
    )
  )
}
