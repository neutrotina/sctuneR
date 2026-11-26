#' Trace a selected set of cells through clustering solutions
#'
#' @param assignments Matrix or data frame of cluster assignments.
#'   Rows are cells and columns are clustering solutions.
#' @param cell_ids Unique cell IDs to trace.
#' @param solution_order Solution names in displayed order.
#'
#' @return A list containing:
#'   - `edges`: traced and full overlap counts for adjacent solutions;
#'   - `selected_cell_ids`: selected cells in assignment-row order;
#'   - `settings`: solution order and cell counts.
#'
#' @details The full assignment matrix is used for edge and node totals.
#'   Trace counts are calculated directly from the selected cell IDs at
#'   each adjacent solution pair. Direction refers to solution order,
#'   not biological time.
#'
#' @export
get_tree_cell_trace <- function(
    assignments,
    cell_ids,
    solution_order
) {
  # --------------------------------------------------
  # Validate the assignment matrix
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

  assignment_cells <- rownames(assignments)
  solution_names <- colnames(assignments)

  if (is.null(assignment_cells) || is.null(solution_names)) {
    stop(
      "Assignments must have cell and solution names.",
      call. = FALSE
    )
  }

  if (anyNA(assignment_cells) ||
      any(!nzchar(trimws(assignment_cells))) ||
      anyDuplicated(assignment_cells)) {
    stop(
      "Assignment cell IDs must be unique and non-empty.",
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

  if (anyNA(assignments)) {
    stop(
      "Cluster assignments contain missing values.",
      call. = FALSE
    )
  }

  if (any(!nzchar(trimws(as.character(assignments))))) {
    stop(
      "Cluster assignments contain empty labels.",
      call. = FALSE
    )
  }

  # --------------------------------------------------
  # Validate the selected cells and solution order
  # --------------------------------------------------

  if (!is.character(cell_ids) ||
      length(cell_ids) == 0L ||
      anyNA(cell_ids) ||
      any(!nzchar(trimws(cell_ids))) ||
      anyDuplicated(cell_ids)) {
    stop(
      "`cell_ids` must contain unique, non-empty cell IDs.",
      call. = FALSE
    )
  }

  missing_cells <- setdiff(
    cell_ids,
    assignment_cells
  )

  if (length(missing_cells) > 0L) {
    stop(
      "Some selected cell IDs are missing from assignments.",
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

  assignments <- assignments[
    ,
    solution_order,
    drop = FALSE
  ]

  selected <- assignment_cells %in% cell_ids

  selected_cell_ids <- assignment_cells[
    selected
  ]

# --------------------------------------------------
  # Count selected and total cells for adjacent pairs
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

      # Full overlap: all cells in the assignment matrix.
      total <- table(
        from_cluster = factor(from, levels = from_levels),
        to_cluster = factor(to, levels = to_levels)
      )

      # Trace overlap: selected cells only, with the same levels.
      traced <- table(
        from_cluster = factor(
          from[selected],
          levels = from_levels
        ),
        to_cluster = factor(
          to[selected],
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

  # Every selected cell must be represented once at each pair.
  pair_totals <- vapply(
    seq_len(length(solution_order) - 1L),
    function(i) {
      sum(edges$trace_cells[edges$pair_index == i])
    },
    numeric(1)
  )

  if (any(pair_totals != length(selected_cell_ids))) {
    stop(
      "Trace counts do not conserve the selected cells.",
      call. = FALSE
    )
  }

  list(
    edges = edges,
    selected_cell_ids = selected_cell_ids,
    settings = list(
      solution_order = solution_order,
      n_selected_cells = length(selected_cell_ids),
      n_total_cells = length(assignment_cells),
      selection = "explicit_cell_ids"
    )
  )
}
