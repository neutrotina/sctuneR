test_that("a sector trace selects the intersection of two nodes", {
  assignments <- cbind(
    coarse = c("A", "A", "A", "B", "B", "B"),
    middle = c("X", "X", "Y", "X", "Y", "Y"),
    fine = c("P", "Q", "P", "Q", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  solution_map <- data.frame(
    solution = c("coarse", "middle", "fine"),
    resolution = c(0.2, 0.4, 0.6)
  )

  result <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.4, cluster = "X"),
    direction = "both"
  )

  # cell_4 is in X, but not in anchor cluster A.
  expect_setequal(
    result$selected_cell_ids,
    c("cell_1", "cell_2")
  )

  pair_totals <- aggregate(
    trace_cells ~ pair_index,
    data = result$edges,
    FUN = sum
  )

  expect_equal(pair_totals$trace_cells, c(2L, 2L))
  expect_true(
    all(result$edges$trace_cells <= result$edges$total_cells)
  )
})

test_that("sector trace respects the requested direction", {
  assignments <- cbind(
    coarse = c("A", "A", "B"),
    middle = c("X", "X", "X"),
    fine = c("P", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  solution_map <- data.frame(
    solution = c("coarse", "middle", "fine"),
    resolution = c(0.2, 0.4, 0.6)
  )

  trace_from <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.4, cluster = "X"),
    direction = "from"
  )

  trace_to <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.4, cluster = "X"),
    direction = "to"
  )

  expect_setequal(trace_from$edges$pair_index, 2L)
  expect_setequal(trace_to$edges$pair_index, 1L)
  expect_setequal(
    trace_from$selected_cell_ids,
    trace_to$selected_cell_ids
  )
})

test_that("a sector trace can have no edges at an endpoint", {
  assignments <- cbind(
    coarse = c("A", "A", "B"),
    middle = c("X", "X", "X"),
    fine = c("P", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  solution_map <- data.frame(
    solution = c("coarse", "middle", "fine"),
    resolution = c(0.2, 0.4, 0.6)
  )

  result <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.6, cluster = "P"),
    direction = "from"
  )

  expect_equal(nrow(result$edges), 0L)
  expect_setequal(result$selected_cell_ids, "cell_1")
  expect_true(nrow(result$all_edges) > 0L)
})
