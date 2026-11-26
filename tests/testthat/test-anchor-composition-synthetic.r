test_that("node composition is calculated relative to the anchor", {
  assignments <- cbind(
    coarse = c("A", "A", "B", "B"),
    anchor = c("X", "Y", "X", "Y")
  )

  rownames(assignments) <- paste0(
    "cell_",
    seq_len(nrow(assignments))
  )

  result <- get_tree_anchor_composition(
    assignments = assignments,
    anchor = "anchor"
  )

  cluster_a <- result$data[
    result$data$solution == "coarse" &
      result$data$cluster == "A",
    ,
    drop = FALSE
  ]

  expect_equal(nrow(cluster_a), 2L)
  expect_setequal(cluster_a$anchor_cluster, c("X", "Y"))
  expect_equal(cluster_a$n_cells, c(1L, 1L))
  expect_equal(cluster_a$node_size, c(2, 2))
  expect_equal(cluster_a$proportion, c(0.5, 0.5))

  anchor_nodes <- result$data[
  result$data$solution == "anchor",
  ,
  drop = FALSE
]

expect_equal(nrow(anchor_nodes), 2L)
expect_identical(
  anchor_nodes$cluster,
  anchor_nodes$anchor_cluster
)
expect_equal(anchor_nodes$proportion, c(1, 1))

})
