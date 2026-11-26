test_that("node trace follows all cells in the selected node", {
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

  result <- get_tree_node_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    trace_from = list(resolution = 0.4, cluster = "X")
  )

  # All three cells are in middle cluster X.
  expect_setequal(
    result$selected_cell_ids,
    c("cell_1", "cell_2", "cell_3")
  )

  # Only the middle-to-fine pair is returned.
  expect_setequal(result$edges$pair_index, 2L)
  expect_equal(sum(result$edges$trace_cells), 3L)

  # The complete trace still includes both pairs.
  expect_setequal(result$all_edges$pair_index, c(1L, 2L))
})

test_that("node trace has no directional edges at an endpoint", {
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

  result <- get_tree_node_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    trace_from = list(resolution = 0.6, cluster = "P")
  )

  expect_equal(nrow(result$edges), 0L)
  expect_setequal(
    result$selected_cell_ids,
    c("cell_1", "cell_3")
  )
  expect_true(nrow(result$all_edges) > 0L)
})
