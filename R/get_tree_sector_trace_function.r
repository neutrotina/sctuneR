#' Trace a pie sector through a clustering tree
#'
#' @param assignments Matrix or data frame of cell-by-solution assignments.
#' @param solution_order Solution names in displayed order.
#' @param solution_map Data frame mapping solutions to resolutions.
#' @param anchor_node List containing the anchor resolution and cluster.
#' @param selected_node List containing the selected resolution and cluster.
#' @param direction One of "both", "from" or "to", relative to the
#'   selected node's position in solution_order.
#'
#' @return A list containing directional edges, the complete trace,
#'   selected cell IDs and settings.
#'
#' @details The selected cells are the intersection of the two nodes.
#'   Direction refers to solution order, not biological time. If no
#'   observed cells occur in the selected sector, the function stops.
#'   At an endpoint, a direction with no adjacent solutions returns
#'   an empty edge table.
#'
#' @export
get_tree_sector_trace <- function(
    assignments,
    solution_order,
    solution_map,
    anchor_node,
    selected_node,
    direction = "both"
) {
  # --------------------------------------------------
  # Validate assignments and solution order
  # --------------------------------------------------

  if (!is.matrix(assignments) &&
      !is.data.frame(assignments)) {
    stop(
      "`assignments` must be a matrix or data frame.",
      call. = FALSE
    )
  }

  assignments <- as.matrix(assignments)

  if (!is.atomic(assignments)) {
    stop(
      "`assignments` must contain atomic cluster labels.",
      call. = FALSE
    )
  }

  if (nrow(assignments) == 0L || ncol(assignments) < 2L) {
    stop(
      "At least one cell and two solutions are required.",
      call. = FALSE
    )
  }

  cell_ids <- rownames(assignments)
  solution_names <- colnames(assignments)

  if (is.null(cell_ids) || is.null(solution_names)) {
    stop(
      "Assignments must have cell and solution names.",
      call. = FALSE
    )
  }

  if (anyNA(cell_ids) ||
      any(!nzchar(trimws(cell_ids))) ||
      anyDuplicated(cell_ids)) {
    stop(
      "Cell IDs must be unique and non-empty.",
      call. = FALSE
    )
  }

  if (anyNA(solution_names) ||
      any(!nzchar(trimws(solution_names))) ||
      anyDuplicated(solution_names)) {
    stop(
      "Solution names must be unique and non-empty.",
      call. = FALSE
    )
  }

  if (anyNA(assignments) ||
      any(!nzchar(trimws(as.character(assignments))))) {
    stop(
      "Cluster assignments must not be missing or empty.",
      call. = FALSE
    )
  }

  if (!is.character(solution_order) ||
      length(solution_order) != ncol(assignments) ||
      anyNA(solution_order) ||
      any(!nzchar(trimws(solution_order))) ||
      anyDuplicated(solution_order)) {
    stop(
      "`solution_order` must contain unique solution names.",
      call. = FALSE
    )
  }

  if (!setequal(solution_order, solution_names)) {
    stop(
      "`solution_order` must match the assignment columns.",
      call. = FALSE
    )
  }

  if (!is.character(direction) ||
      length(direction) != 1L ||
      is.na(direction) ||
      !direction %in% c("both", "from", "to")) {
    stop(
      "`direction` must be 'both', 'from' or 'to'.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Validate the solution map
  # --------------------------------------------------

  if (!is.data.frame(solution_map) ||
      !all(c("solution", "resolution") %in% names(solution_map))) {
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

  if (!setequal(solution_order, map_solutions)) {
    stop(
      "`solution_map` must match the ordered solutions.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Resolve each node to a solution and cluster label
  # --------------------------------------------------

  resolve_node <- function(node, node_name) {
    if (!is.list(node) ||
        !all(c("resolution", "cluster") %in% names(node))) {
      stop(
        node_name,
        " must be a list containing resolution and cluster.",
        call. = FALSE
      )
    }

    if (anyDuplicated(names(node))) {
      stop(
        node_name,
        " contains duplicate field names.",
        call. = FALSE
      )
    }

    resolution <- node$resolution
    cluster <- node$cluster

    if (!is.numeric(resolution) ||
        length(resolution) != 1L ||
        !is.finite(resolution)) {
      stop(
        node_name,
        " resolution must be one finite number.",
        call. = FALSE
      )
    }

    if (!is.atomic(cluster) ||
        length(cluster) != 1L ||
        is.na(cluster)) {
      stop(
        node_name,
        " cluster must be one non-missing label.",
        call. = FALSE
      )
    }

    cluster <- as.character(cluster)

    if (!nzchar(trimws(cluster))) {
      stop(
        node_name,
        " cluster must not be empty.",
        call. = FALSE
      )
    }

    map_index <- match(
      resolution,
      map_resolutions
    )

    if (is.na(map_index)) {
      stop(
        node_name,
        " resolution was not found in the solution map.",
        call. = FALSE
      )
    }

    solution <- map_solutions[map_index]

    if (!cluster %in% as.character(assignments[, solution])) {
      stop(
        node_name,
        " cluster was not found in its solution.",
        call. = FALSE
      )
    }

    list(
      resolution = resolution,
      cluster = cluster,
      solution = solution
    )
  }

  anchor <- resolve_node(
    anchor_node,
    "`anchor_node`"
  )

  selected <- resolve_node(
    selected_node,
    "`selected_node`"
  )

  # --------------------------------------------------
  # Select the cells in both nodes
  # --------------------------------------------------

  in_anchor <- (
    as.character(assignments[, anchor$solution]) ==
      anchor$cluster
  )

  in_selected <- (
    as.character(assignments[, selected$solution]) ==
      selected$cluster
  )

  sector_cell_ids <- cell_ids[
    in_anchor & in_selected
  ]

  if (length(sector_cell_ids) == 0L) {
    stop(
      "The selected sector contains no observed cells.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Trace the sector and apply the requested direction
  # --------------------------------------------------

  full_trace <- get_tree_cell_trace(
    assignments = assignments,
    cell_ids = sector_cell_ids,
    solution_order = solution_order
  )

  selected_position <- match(
    selected$solution,
    solution_order
  )

  if (direction == "from") {
    keep <- full_trace$edges$pair_index >= selected_position
  } else if (direction == "to") {
    keep <- full_trace$edges$pair_index < selected_position
  } else {
    keep <- rep(TRUE, nrow(full_trace$edges))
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
    selected_cell_ids = full_trace$selected_cell_ids,
    settings = list(
      direction = direction,
      anchor_node = anchor,
      selected_node = selected,
      solution_order = solution_order,
      n_selected_cells = length(full_trace$selected_cell_ids)
    )
  )
}
