#' Match anchor-trace edges to tree coordinates
#'
#' @param trace Result from get_tree_anchor_trace().
#' @param tree_layout Result from layout_cluster_tree().
#' @param solution_map Data frame containing solution and resolution columns.
#'
#' @return A data frame containing the trace counts, corresponding
#'   resolutions and tree-edge coordinates.
#'
#' @details All non-zero trace edges are returned, including edges
#'   hidden by the ordinary plot's display threshold. Matching edge
#'   totals are checked, but they do not by themselves prove that
#'   the inputs were generated from identical cell assignments.
#'
#' @export
get_tree_trace_geometry <- function(
    trace,
    tree_layout,
    solution_map
) {
  # --------------------------------------------------
  # Validate inputs
  # --------------------------------------------------

  if (!is.list(trace) ||
      !all(c("edges", "settings") %in% names(trace))) {
    stop("`trace` must contain edges and settings.", call. = FALSE)
  }

  if (!is.list(trace$settings) ||
      !"solution_order" %in% names(trace$settings)) {
    stop("Trace settings must contain solution_order.", call. = FALSE)
  }

  if (!is.list(tree_layout) ||
      !"edges" %in% names(tree_layout)) {
    stop("`tree_layout` must contain edges.", call. = FALSE)
  }

  if (!is.data.frame(solution_map) ||
      !all(c("solution", "resolution") %in% names(solution_map))) {
    stop(
      "`solution_map` must contain solution and resolution columns.",
      call. = FALSE
    )
  }

  trace_edges <- trace$edges
  layout_edges <- tree_layout$edges

  if (!is.data.frame(trace_edges) ||
      !is.data.frame(layout_edges)) {
    stop("Trace and layout edges must be data frames.", call. = FALSE)
  }

  trace_columns <- c(
    "from_solution",
    "from_cluster",
    "to_solution",
    "to_cluster",
    "trace_cells",
    "total_cells"
  )

  layout_columns <- c(
    "from_resolution",
    "from_cluster",
    "to_resolution",
    "to_cluster",
    "n_cells",
    "x",
    "y",
    "xend",
    "yend"
  )

  if (!all(trace_columns %in% names(trace_edges))) {
    stop("The trace edge table is incomplete.", call. = FALSE)
  }

  if (!all(layout_columns %in% names(layout_edges))) {
    stop("The layout edge table is incomplete.", call. = FALSE)
  }

  if (nrow(trace_edges) == 0L || nrow(layout_edges) == 0L) {
    stop("Trace and layout edges must not be empty.", call. = FALSE)
  }

  if (anyNA(trace_edges[, trace_columns, drop = FALSE]) ||
      anyNA(layout_edges[, layout_columns, drop = FALSE])) {
    stop("Trace or layout edges contain missing values.", call. = FALSE)
  }

  solution_map$solution <- as.character(solution_map$solution)

  if (anyNA(solution_map$solution) ||
      any(!nzchar(trimws(solution_map$solution))) ||
      anyDuplicated(solution_map$solution)) {
    stop("Solution names must be unique and non-empty.", call. = FALSE)
  }

  if (!is.numeric(solution_map$resolution) ||
      any(!is.finite(solution_map$resolution)) ||
      anyDuplicated(solution_map$resolution)) {
    stop("Resolutions must be unique finite numbers.", call. = FALSE)
  }

  solution_order <- as.character(
    trace$settings$solution_order
  )

  if (length(solution_order) < 2L ||
      anyNA(solution_order) ||
      anyDuplicated(solution_order) ||
      !setequal(solution_order, solution_map$solution)) {
    stop(
      "Trace solution order and solution map do not match.",
      call. = FALSE
    )
  }

  numeric_trace_columns <- c("trace_cells", "total_cells")

  if (!all(vapply(
    trace_edges[, numeric_trace_columns, drop = FALSE],
    is.numeric,
    logical(1)
  ))) {
    stop("Trace counts must be numeric.", call. = FALSE)
  }

  if (any(!is.finite(as.matrix(
    trace_edges[, numeric_trace_columns, drop = FALSE]
  )))) {
stop("Trace counts must be finite.", call. = FALSE)
  }

  if (any(trace_edges$trace_cells <= 0) ||
      any(trace_edges$total_cells <= 0) ||
      any(trace_edges$trace_cells > trace_edges$total_cells)) {
    stop("Trace counts are invalid.", call. = FALSE)
  }

  coordinate_columns <- c("x", "y", "xend", "yend", "n_cells")

  if (!all(vapply(
    layout_edges[, coordinate_columns, drop = FALSE],
    is.numeric,
    logical(1)
  ))) {
    stop("Layout coordinates and counts must be numeric.", call. = FALSE)
  }

  if (any(!is.finite(as.matrix(
    layout_edges[, coordinate_columns, drop = FALSE]
  )))) {
    stop("Layout coordinates and counts must be finite.", call. = FALSE)
  }

  # --------------------------------------------------
  # Map solution names to resolutions
  # --------------------------------------------------

  trace_edges$from_solution <- as.character(
    trace_edges$from_solution
  )

  trace_edges$to_solution <- as.character(
    trace_edges$to_solution
  )

  trace_edges$from_cluster <- as.character(
    trace_edges$from_cluster
  )

  trace_edges$to_cluster <- as.character(
    trace_edges$to_cluster
  )

  from_position <- match(
    trace_edges$from_solution,
    solution_order
  )

  to_position <- match(
    trace_edges$to_solution,
    solution_order
  )

  if (anyNA(from_position) || anyNA(to_position)) {
    stop("A trace edge has an unknown solution.", call. = FALSE)
  }

  if (any(to_position != from_position + 1L)) {
    stop(
      "Trace edges must connect adjacent ordered solutions.",
      call. = FALSE
    )
  }

  trace_edges$from_resolution <- solution_map$resolution[
    match(trace_edges$from_solution, solution_map$solution)
  ]

  trace_edges$to_resolution <- solution_map$resolution[
    match(trace_edges$to_solution, solution_map$solution)
  ]

  # --------------------------------------------------
  # Match each trace edge to the complete layout table
  # --------------------------------------------------

  encode_key_part <- function(x) {
    x <- as.character(x)

    paste0(
      nchar(x, type = "bytes"),
      ":",
      x
    )
  }

  edge_key <- function(from_res, from_cluster, to_res, to_cluster) {
    paste0(
      encode_key_part(from_res),
      encode_key_part(from_cluster),
      encode_key_part(to_res),
      encode_key_part(to_cluster)
    )
  }

  trace_keys <- edge_key(
    trace_edges$from_resolution,
    trace_edges$from_cluster,
    trace_edges$to_resolution,
    trace_edges$to_cluster
  )

  layout_keys <- edge_key(
    layout_edges$from_resolution,
    layout_edges$from_cluster,
    layout_edges$to_resolution,
    layout_edges$to_cluster
  )

  if (anyDuplicated(trace_keys) || anyDuplicated(layout_keys)) {
    stop("Trace or layout contains duplicate edges.", call. = FALSE)
  }

  layout_index <- match(
    trace_keys,
    layout_keys
  )

  if (anyNA(layout_index)) {
    stop(
      "Some traced edges were not found in the complete layout.",
      call. = FALSE
    )
  }

  if (any(
    trace_edges$total_cells !=
      layout_edges$n_cells[layout_index]
  )) {
    stop(
      "Trace edge totals do not match the layout edge totals.",
      call. = FALSE
    )
  }

  trace_edges$x <- layout_edges$x[layout_index]
  trace_edges$y <- layout_edges$y[layout_index]
  trace_edges$xend <- layout_edges$xend[layout_index]
  trace_edges$yend <- layout_edges$yend[layout_index]

  rownames(trace_edges) <- NULL

  trace_edges
}
