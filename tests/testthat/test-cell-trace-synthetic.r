test_that("selected cells are traced across every solution pair", {
  assignments <- cbind(
    coarse = c("A", "A", "A", "B", "B", "B"),
    middle = c("X", "X", "Y", "X", "Y", "Y"),
    fine = c("P", "Q", "P", "Q", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  # Cells in both coarse cluster A and middle cluster X.
  selected_cells <- c("cell_1", "cell_2")

  result <- get_tree_cell_trace(
    assignments = assignments,
    cell_ids = selected_cells,
    solution_order = colnames(assignments)
  )

  expect_setequal(
    result$selected_cell_ids,
    selected_cells
  )

  # Both selected cells travel from A to X.
  incoming <- result$edges[
    result$edges$from_solution == "coarse" &
      result$edges$from_cluster == "A" &
      result$edges$to_cluster == "X",
    ,
    drop = FALSE
  ]

  expect_equal(nrow(incoming), 1L)
  expect_equal(incoming$trace_cells, 2L)

  # They then split between P and Q.
  outgoing <- result$edges[
    result$edges$from_solution == "middle" &
      result$edges$from_cluster == "X",
    ,
    drop = FALSE
  ]

  expect_setequal(outgoing$to_cluster, c("P", "Q"))
  expect_equal(outgoing$trace_cells, c(1L, 1L))

  # Each solution pair accounts for both selected cells.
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
