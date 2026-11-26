#' Trace cells from or to a selected tree node
#'
#' @param assignments Matrix or data frame of cell-by-solution assignments.
#' @param solution_order Solution names in displayed order.
#' @param solution_map Data frame mapping solution names to resolutions.
#' @param trace_from Optional list containing resolution and cluster.
#'   Traces from the selected node towards later solutions.
#' @param trace_to Optional list containing resolution and cluster.
#'   Traces from earlier solutions towards the selected node.
#'
#' @return A list containing the directional edges, the complete trace,
#'   selected cell IDs and settings.
#'
#' @details Supply exactly one of `trace_from` or `trace_to`. Direction
#'   refers to solution order, not biological time. At an endpoint with
#'   no adjacent solutions in the requested direction, `edges` is empty.
#'
#' @export
get_tree_node_trace <- function(
    assignments,
    solution_order,
    solution_map,
    trace_from = NULL,
    trace_to = NULL
) {
  # --------------------------------------------------
  # Select direction and node
  # --------------------------------------------------

  if (is.null(trace_from) == is.null(trace_to)) {
    stop(
      "Supply exactly one of `trace_from` or `trace_to`.",
      call. = FALSE
    )
  }

  if (!is.null(trace_from)) {
    direction <- "from"
    selected_node <- trace_from
  } else {
    direction <- "to"
    selected_node <- trace_to
  }

  if (!is.list(selected_node)) {
    stop(
      "The selected node must be a list.",
      call. = FALSE
    )
  }

  if (!all(c("resolution", "cluster") %in% names(selected_node))) {
    stop(
      "The selected node must contain resolution and cluster.",
      call. = FALSE
    )
  }

  if (anyDuplicated(names(selected_node))) {
    stop(
      "Selected-node names must be unique.",
      call. = FALSE
    )
  }

  resolution <- selected_node$resolution
  cluster <- selected_node$cluster

  if (!is.numeric(resolution) ||
      length(resolution) != 1L ||
      !is.finite(resolution)) {
    stop(
      "Selected resolution must be one finite number.",
      call. = FALSE
    )
  }

  if (!is.atomic(cluster) ||
      length(cluster) != 1L ||
      is.na(cluster)) {
    stop(
      "Selected cluster must be one non-missing label.",
      call. = FALSE
    )
  }

  cluster <- as.character(cluster)

  if (!nzchar(trimws(cluster))) {
    stop(
      "Selected cluster must not be empty.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Match the selected resolution to a solution
  # --------------------------------------------------

  if (!is.data.frame(solution_map)) {
    stop("`solution_map` must be a data frame.", call. = FALSE)
  }

  if (!all(c("solution", "resolution") %in% names(solution_map))) {
    stop(
      "`solution_map` must contain solution and resolution columns.",
      call. = FALSE
    )
  }

  map_solutions <- as.character(
    solution_map$solution
  )

  map_resolutions <- solution_map$resolution

  if (anyNA(map_solutions) ||
      any(!nzchar(trimws(map_solutions))) ||
      anyDuplicated(map_solutions)) {
    stop(
      "Solution names in the map must be unique and non-empty.",
      call. = FALSE
    )
  }

  if (!is.numeric(map_resolutions) ||
      any(!is.finite(map_resolutions)) ||
      anyDuplicated(map_resolutions)) {
    stop(
      "Resolutions in the map must be unique finite numbers.",
      call. = FALSE
    )
  }

  if (!is.character(solution_order) ||
      length(solution_order) < 2L ||
      anyNA(solution_order) ||
      anyDuplicated(solution_order)) {
    stop(
      "`solution_order` must contain unique solution names.",
      call. = FALSE
    )
  }

  if (!setequal(solution_order, map_solutions)) {
    stop(
"`solution_order` and `solution_map` must contain the same solutions.",
      call. = FALSE
    )
  }

  map_index <- match(
    resolution,
    map_resolutions
  )

  if (is.na(map_index)) {
    stop(
      "Selected resolution was not found in the solution map.",
      call. = FALSE
    )
  }

  selected_solution <- map_solutions[map_index]

  selected_position <- match(
    selected_solution,
    solution_order
  )

  # --------------------------------------------------
  # Trace the selected cells through every solution
  # --------------------------------------------------

  full_trace <- get_tree_anchor_trace(
    assignments = assignments,
    anchor = selected_solution,
    anchor_cluster = cluster,
    solution_order = solution_order
  )

  # Pair i connects solution i to solution i + 1.
  if (direction == "from") {
    keep <- full_trace$edges$pair_index >= selected_position
  } else {
    keep <- full_trace$edges$pair_index < selected_position
  }

  directional_edges <- full_trace$edges[
    keep,
    ,
    drop = FALSE
  ]

  rownames(directional_edges) <- NULL

  list(
    edges = directional_edges,
    all_edges = full_trace$edges,
    selected_cell_ids = full_trace$anchor_cell_ids,
    settings = list(
      direction = direction,
      selected_node = list(
        resolution = resolution,
        cluster = cluster,
        solution = selected_solution
      ),
      solution_order = solution_order,
      n_selected_cells = length(full_trace$anchor_cell_ids)
    )
  )
}
