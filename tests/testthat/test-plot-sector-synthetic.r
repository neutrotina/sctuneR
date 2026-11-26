test_that("a sector plot retains the selected cells and anchor colour", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  assignments <- cbind(
    coarse = c("A", "A", "A", "B", "B", "B"),
    middle = c("X", "X", "Y", "X", "Y", "Y"),
    fine = c("P", "Q", "P", "Q", "Q", "P")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  # Minimal sparse counts for the synthetic Seurat object.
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

  sector_trace <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.4, cluster = "X"),
    direction = "both"
  )

  colours <- c(
    A = "#CC0044",
    B = "#287D78"
  )

  result <- plot_tree_sector_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    sector_trace = sector_trace,
    solution_map = solution_map,
    colours = colours
  )

  expect_s3_class(result$plot, "ggplot")
  expect_identical(result$trace_colour, unname(colours["A"]))
  expect_identical(result$settings$outline_colour, "black")
  expect_equal(nrow(result$trace_edges), nrow(sector_trace$edges))
  expect_setequal(result$selected_cell_ids, c("cell_1", "cell_2"))

  incoming <- result$trace_edges[
    result$trace_edges$from_solution == "coarse" &
      result$trace_edges$from_cluster == "A" &
      result$trace_edges$to_solution == "middle" &
      result$trace_edges$to_cluster == "X",
    ,
    drop = FALSE
  ]

  expect_equal(nrow(incoming), 1L)
  expect_equal(incoming$trace_cells, 2L)

    # Trace from the last solution: there are no later edges.
  endpoint_trace <- get_tree_sector_trace(
    assignments = assignments,
    solution_order = colnames(assignments),
    solution_map = solution_map,
    anchor_node = list(resolution = 0.2, cluster = "A"),
    selected_node = list(resolution = 0.6, cluster = "P"),
    direction = "from"
  )

  endpoint_plot <- plot_tree_sector_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    sector_trace = endpoint_trace,
    solution_map = solution_map,
    colours = colours
  )

  expect_s3_class(endpoint_plot$plot, "ggplot")
  expect_equal(nrow(endpoint_plot$trace_edges), 0L)
expect_setequal(
  endpoint_plot$selected_cell_ids,
  c("cell_1", "cell_3")
)


  # Building the plot exercises its ggplot layers.
  expect_no_error(
    ggplot2::ggplot_build(endpoint_plot$plot)
  )
  # Hide the A-to-X background edge using a strict threshold.
  filtered_plot <- plot_tree_sector_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    sector_trace = sector_trace,
    solution_map = solution_map,
    colours = colours,
    edge_fraction_threshold = 1
  )

  background_ax <- filtered_plot$background_edges[
    filtered_plot$background_edges$from_resolution == 0.2 &
      filtered_plot$background_edges$from_cluster == "A" &
      filtered_plot$background_edges$to_resolution == 0.4 &
      filtered_plot$background_edges$to_cluster == "X",
    ,
    drop = FALSE
  ]

  trace_ax <- filtered_plot$trace_edges[
    filtered_plot$trace_edges$from_solution == "coarse" &
      filtered_plot$trace_edges$from_cluster == "A" &
      filtered_plot$trace_edges$to_solution == "middle" &
      filtered_plot$trace_edges$to_cluster == "X",
    ,
    drop = FALSE
  ]

  expect_equal(nrow(background_ax), 0L)
  expect_equal(nrow(trace_ax), 1L)
  expect_equal(trace_ax$trace_cells, 2L)
  expect_equal(trace_ax$total_cells, 2L)

})
