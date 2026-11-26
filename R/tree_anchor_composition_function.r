#' Calculate cluster composition relative to an anchor solution
#'
#' @param assignments Matrix or data frame of cluster assignments.
#'   Rows are cells and columns are clustering solutions. Both must
#'   have unique, non-empty names.
#' @param anchor Name of the solution to use as the composition anchor.
#'
#' @return A list containing:
#'   - `data`: observed anchor contributions to each node;
#'   - `anchor`: the selected anchor solution;
#'   - `anchor_clusters`: anchor cluster labels;
#'   - `solutions`: solution names;
#'   - `cell_ids`: the cell IDs included.
#'
#' @details `proportion` is the fraction of a node's cells assigned
#'   to an anchor cluster. Zero-count combinations are omitted.
#'   An anchor node therefore has one contribution with proportion 1.
#'
#' @export
get_tree_anchor_composition <- function(
    assignments,
    anchor
) {
  # --------------------------------------------------
  # Validate assignments and identifiers
  # --------------------------------------------------

  if (!is.matrix(assignments) &&
      !is.data.frame(assignments)) {
    stop(
      "`assignments` must be a matrix or data frame.",
      call. = FALSE
    )
  }

  assignments <- as.matrix(assignments)

  if (nrow(assignments) == 0L || ncol(assignments) == 0L) {
    stop("`assignments` must not be empty.", call. = FALSE)
  }

  cell_ids <- rownames(assignments)
  solutions <- colnames(assignments)

  if (is.null(cell_ids) || is.null(solutions)) {
    stop(
      "`assignments` must have cell and solution names.",
      call. = FALSE
    )
  }

  if (anyNA(cell_ids) ||
      any(!nzchar(trimws(cell_ids))) ||
      anyDuplicated(cell_ids)) {
    stop(
      "Cell names must be unique and non-empty.",
      call. = FALSE
    )
  }

  if (anyNA(solutions) ||
      any(!nzchar(trimws(solutions))) ||
      anyDuplicated(solutions)) {
    stop(
      "Solution names must be unique and non-empty.",
      call. = FALSE
    )
  }

  if (!is.character(anchor) ||
      length(anchor) != 1L ||
      is.na(anchor) ||
      !nzchar(trimws(anchor))) {
    stop("`anchor` must be one solution name.", call. = FALSE)
  }

  if (!anchor %in% solutions) {
    stop("Anchor solution not found: ", anchor, call. = FALSE)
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
  # Calculate direct node-to-anchor composition
  # --------------------------------------------------

  anchor_assignment <- as.character(
    assignments[, anchor]
  )

  anchor_clusters <- unique(anchor_assignment)

  pieces <- lapply(solutions, function(solution) {
    current <- as.character(
      assignments[, solution]
    )

    current_clusters <- unique(current)

    counts <- table(
      cluster = factor(
        current,
        levels = current_clusters
      ),
      anchor_cluster = factor(
        anchor_assignment,
        levels = anchor_clusters
      )
    )

    node_sizes <- rowSums(counts)

    result <- as.data.frame(
      counts,
      responseName = "n_cells",
      stringsAsFactors = FALSE
    )

    result$cluster <- as.character(result$cluster)
    result$anchor_cluster <- as.character(result$anchor_cluster)

    result$node_size <- unname(
      node_sizes[result$cluster]
    )

    result$proportion <- (
      result$n_cells / result$node_size
    )

    result$solution <- solution

    result <- result[
      result$n_cells > 0L,
      c(
        "solution",
        "cluster",
        "anchor_cluster",
        "n_cells",
        "node_size",
        "proportion"
      ),
      drop = FALSE
    ]

    rownames(result) <- NULL
result
  })

  composition <- do.call(rbind, pieces)
  rownames(composition) <- NULL

  list(
    data = composition,
    anchor = anchor,
    anchor_clusters = anchor_clusters,
    solutions = solutions,
    cell_ids = cell_ids
  )
}
