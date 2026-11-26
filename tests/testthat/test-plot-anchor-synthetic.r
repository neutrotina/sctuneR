test_that("an anchor cluster can be traced across the tree", {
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

  anchor_trace <- get_tree_anchor_trace(
    assignments = assignments,
    anchor = "coarse",
    anchor_cluster = "A",
    solution_order = colnames(assignments)
  )

  colours <- c(
    A = "#CC0044",
    B = "#287D78"
  )

  result <- plot_tree_anchor_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    trace = anchor_trace,
    solution_map = solution_map,
    colours = colours
  )

  expect_s3_class(result$plot, "ggplot")
  expect_identical(result$trace_colour, unname(colours["A"]))
  expect_identical(result$settings$anchor, "coarse")
  expect_identical(result$settings$anchor_cluster, "A")

  # All three anchor cells must appear at each solution pair.
  pair_totals <- aggregate(
    trace_cells ~ pair_index,
    data = result$trace_edges,
    FUN = sum
  )

  expect_equal(pair_totals$trace_cells, c(3L, 3L))
  expect_no_error(ggplot2::ggplot_build(result$plot))
})
