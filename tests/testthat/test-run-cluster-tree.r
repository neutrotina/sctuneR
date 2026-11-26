test_that("the default workflow returns the tree plots", {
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

  result <- run_cluster_tree(
    seu = seu,
    prefix = "tree_res.",
    show_plots = FALSE
  )

  expect_type(result, "list")
  expect_identical(
    result$composition$anchor,
    "tree_res.0.6"
  )

  expect_s3_class(result$layout$plot, "ggplot")
  expect_s3_class(result$changes$plot, "ggplot")
  expect_s3_class(result$pies$plot, "ggplot")
  expect_s3_class(result$anchor_trace_plot$plot, "ggplot")

  expect_null(result$node_trace)
  expect_null(result$sector_trace)
    traced <- run_cluster_tree(
    seu = seu,
    prefix = "tree_res.",
    anchor = "highest",
    anchor_cluster = "P",
    node_trace = list(
      direction = "from",
      resolution = 0.4,
      cluster = "X"
    ),
    sector_trace = list(
      anchor_cluster = "P",
      resolution = 0.4,
      cluster = "X",
      direction = "both"
    ),
    show_plots = FALSE
  )

  # The whole node contains all three cells.
  expect_setequal(
    traced$node_trace$selected_cell_ids,
    c("cell_1", "cell_2", "cell_3")
  )

  # The P sector contains only the two cells shared with P.
  expect_setequal(
    traced$sector_trace$selected_cell_ids,
    c("cell_1", "cell_3")
  )

  expect_s3_class(traced$node_trace_plot$plot, "ggplot")
  expect_s3_class(traced$sector_trace_plot$plot, "ggplot")

})
