test_that("a node trace can be plotted at an endpoint", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  assignments <- cbind(
    coarse = c("A", "A", "B"),
    middle = c("X", "X", "X"),
    fine = c("P", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  counts <- Matrix::Matrix(
    matrix(
      1,
      nrow = 2,
      ncol = nrow(assignments),
      dimnames = list(
        c("gene1", "gene2"),
        rownames(assignments)
      )
    ),
    sparse = TRUE
  )

  seu <- Seurat::CreateSeuratObject(counts = counts)

  seu[["tree_res.0.2"]] <- assignments[, "coarse"]
  seu[["tree_res.0.4"]] <- assignments[, "middle"]
  seu[["tree_res.0.6"]] <- assignments[, "fine"]

  tree <- plot_cluster_tree(
    seu,
    prefix = "tree_res."
  )

  tree_layout <- layout_cluster_tree(tree)

  solution_map <- data.frame(
    solution = colnames(assignments),
    resolution = c(0.2, 0.4, 0.6)
  )

  composition <- get_tree_anchor_composition(
    assignments = assignments,
    anchor = "coarse"
  )

  pie_data <- get_tree_pie_data(
    tree_layout = tree_layout,
    composition = composition,
    solution_map = solution_map
  )

  # Trace from the final solution: no later edges exist.
  node_trace <- get_tree_node_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    trace_from = list(resolution = 0.6, cluster = "P")
  )

  result <- plot_tree_node_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    node_trace = node_trace,
    solution_map = solution_map
  )

  expect_s3_class(result$plot, "ggplot")
  expect_equal(nrow(result$trace_edges), 0L)
  expect_setequal(
    result$selected_cell_ids,
    c("cell_1", "cell_3")
  )
  expect_identical(result$settings$direction, "from")
  expect_no_error(ggplot2::ggplot_build(result$plot))

    # Trace from the middle node towards the fine solution.
  middle_trace <- get_tree_node_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    trace_from = list(resolution = 0.4, cluster = "X")
  )

  middle_plot <- plot_tree_node_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    node_trace = middle_trace,
    solution_map = solution_map,
    trace_colour = "#CC0044"
  )

  expect_s3_class(middle_plot$plot, "ggplot")
  expect_identical(middle_plot$trace_colour, "#CC0044")
  expect_equal(nrow(middle_plot$trace_edges), 2L)
  expect_equal(sum(middle_plot$trace_edges$trace_cells), 3L)
  expect_setequal(middle_plot$trace_edges$to_cluster, c("P", "Q"))
  expect_no_error(ggplot2::ggplot_build(middle_plot$plot))

})
