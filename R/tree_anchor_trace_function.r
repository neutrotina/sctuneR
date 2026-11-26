#' Trace an anchor cluster through clustering solutions
#'
#' @param assignments Matrix or data frame of cluster assignments.
#'   Rows are cells; columns are clustering solutions.
#' @param anchor Name of the anchor solution.
#' @param anchor_cluster Cluster label to trace at the anchor.
#' @param solution_order Solution names in their displayed order.
#'
#' @return A list containing:
#'   - `edges`: traced and total counts for adjacent solution pairs;
#'   - `anchor_cell_ids`: IDs of cells in the selected anchor cluster;
#'   - `settings`: anchor and solution-order information.
#'
#' @details Traced cells are counted directly using their assignments
#'   at each adjacent pair. Counts are not inferred by multiplying
#'   proportions along edges. These are clustering overlaps, not
#'   biological lineages or temporal transitions.
#'
#' @export
get_tree_anchor_trace <- function(
    assignments,
    anchor,
    anchor_cluster,
    solution_order
) {
  # --------------------------------------------------
  # Validate assignments
  # --------------------------------------------------

  if (!is.matrix(assignments) &&
      !is.data.frame(assignments)) {
    stop(
      "`assignments` must be a matrix or data frame.",
      call. = FALSE
    )
  }

  assignments <- as.matrix(assignments)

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
    stop("Cell names must be unique and non-empty.", call. = FALSE)
  }

  if (anyNA(solution_names) ||
      any(!nzchar(trimws(solution_names))) ||
      anyDuplicated(solution_names)) {
    stop("Solution names must be unique and non-empty.", call. = FALSE)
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
      "`solution_order` must contain each solution once.",
      call. = FALSE
    )
  }

  if (!setequal(solution_order, solution_names)) {
    stop(
      "`solution_order` must match the assignment columns.",
      call. = FALSE
    )
  }

  if (!is.character(anchor) ||
      length(anchor) != 1L ||
      is.na(anchor) ||
      !nzchar(trimws(anchor))) {
    stop("`anchor` must be one solution name.", call. = FALSE)
  }

  if (!anchor %in% solution_names) {
    stop("Anchor solution not found: ", anchor, call. = FALSE)
  }

  if (!is.atomic(anchor_cluster) ||
      length(anchor_cluster) != 1L ||
      is.na(anchor_cluster)) {
    stop("`anchor_cluster` must be one cluster label.", call. = FALSE)
  }

  anchor_cluster <- as.character(anchor_cluster)

  if (!nzchar(trimws(anchor_cluster))) {
    stop("`anchor_cluster` must not be empty.", call. = FALSE)
  }

  assignments <- assignments[
    ,
    solution_order,
    drop = FALSE
  ]

  anchor_labels <- as.character(
    assignments[, anchor]
  )

  in_anchor <- anchor_labels == anchor_cluster

  if (!any(in_anchor)) {
    stop(
      "Anchor cluster not found: ",
      anchor_cluster,
      call. = FALSE
    )
  }

  anchor_cell_ids <- cell_ids[in_anchor]

  # --------------------------------------------------
  # Count trace and total overlaps at each adjacent pair
# --------------------------------------------------

  edge_tables <- lapply(
    seq_len(length(solution_order) - 1L),
    function(i) {
      from_solution <- solution_order[i]
      to_solution <- solution_order[i + 1L]

      from <- as.character(
        assignments[, from_solution]
      )

      to <- as.character(
        assignments[, to_solution]
      )

      from_levels <- unique(from)
      to_levels <- unique(to)

      total <- table(
        from_cluster = factor(from, levels = from_levels),
        to_cluster = factor(to, levels = to_levels)
      )

      traced <- table(
        from_cluster = factor(
          from[in_anchor],
          levels = from_levels
        ),
        to_cluster = factor(
          to[in_anchor],
          levels = to_levels
        )
      )

      from_sizes <- rowSums(total)
      to_sizes <- colSums(total)

      result <- as.data.frame(
        traced,
        responseName = "trace_cells",
        stringsAsFactors = FALSE
      )

      result$from_cluster <- as.character(result$from_cluster)
      result$to_cluster <- as.character(result$to_cluster)

      # Match by cluster labels, rather than relying on table order.
      total_index <- cbind(
        match(result$from_cluster, rownames(total)),
        match(result$to_cluster, colnames(total))
      )

      result$total_cells <- as.integer(
        total[total_index]
      )

      result$from_node_size <- unname(
        from_sizes[result$from_cluster]
      )

      result$to_node_size <- unname(
        to_sizes[result$to_cluster]
      )

      result <- result[
        result$trace_cells > 0L,
        ,
        drop = FALSE
      ]

      result$trace_fraction_of_edge <- (
        result$trace_cells / result$total_cells
      )

      result$trace_fraction_of_source <- (
        result$trace_cells / result$from_node_size
      )

      result$trace_fraction_of_target <- (
        result$trace_cells / result$to_node_size
      )

      result$from_solution <- from_solution
      result$to_solution <- to_solution
      result$pair_index <- i

      result[
        ,
        c(
          "pair_index",
          "from_solution",
          "from_cluster",
          "to_solution",
          "to_cluster",
          "trace_cells",
          "total_cells",
          "from_node_size",
          "to_node_size",
          "trace_fraction_of_edge",
          "trace_fraction_of_source",
          "trace_fraction_of_target"
        ),
        drop = FALSE
      ]
    }
  )

  edges <- do.call(rbind, edge_tables)
  rownames(edges) <- NULL

  list(
    edges = edges,
    anchor_cell_ids = anchor_cell_ids,
    settings = list(
      anchor = anchor,
      anchor_cluster = anchor_cluster,
      solution_order = solution_order,
      n_anchor_cells = length(anchor_cell_ids)
    )
  )
}
