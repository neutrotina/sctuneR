#' Build and explore a clustering-resolution tree
#'
#' @param seu A Seurat object with clustering-resolution metadata columns.
#' @param prefix Prefix shared by the clustering-resolution column names.
#' @param anchor Use the "lowest" or "highest" resolution as the pie anchor.
#' @param anchor_cluster Anchor cluster to trace. If NULL, the first
#'   available anchor cluster is used.
#' @param node_trace Optional list containing direction ("from" or "to"),
#'   resolution and cluster for a whole-node trace.
#' @param sector_trace Optional list containing anchor_cluster, resolution
#'   and cluster for a sector trace. It may also contain direction: "both",
#'   "from" or "to"; the default is "both".
#' @param show_plots Whether to print the plots as they are created.
#'
#' @return A named list containing the tree, layout, composition, pie data,
#'   trace data and plot results. Optional trace components are NULL when
#'   not requested.
#'
#' @details The sector's anchor cluster belongs to the resolution selected
#'   by `anchor`. Trace directions refer to clustering-solution order, not
#'   biological time. The Seurat object must already contain clustering
#'   assignments at two or more resolutions.
#'
#' @export
run_cluster_tree <- function(
    seu,
    prefix = "SCT_snn_res.",
    anchor = "highest",
    anchor_cluster = NULL,
    node_trace = NULL,
    sector_trace = NULL,
    show_plots = TRUE
) {
  # --------------------------------------------------
  # Validate workflow options
  # --------------------------------------------------

  if (!inherits(seu, "Seurat")) {
    stop("`seu` must be a Seurat object.", call. = FALSE)
  }

  if (!requireNamespace("sctuneR", quietly = TRUE)) {
    stop("Install sctuneR before running this workflow.", call. = FALSE)
  }

  if (!is.character(anchor) ||
      length(anchor) != 1L ||
      is.na(anchor) ||
      !anchor %in% c("lowest", "highest")) {
    stop("`anchor` must be 'lowest' or 'highest'.", call. = FALSE)
  }

  if (!is.logical(show_plots) ||
      length(show_plots) != 1L ||
      is.na(show_plots)) {
    stop("`show_plots` must be TRUE or FALSE.", call. = FALSE)
  }

  # --------------------------------------------------
  # Build the tree
  # --------------------------------------------------

  tree <- sctuneR::plot_cluster_tree(
    seu = seu,
    prefix = prefix
  )

  tree_layout <- sctuneR::layout_cluster_tree(
    tree = tree
  )

  tree_changes <- sctuneR::plot_cluster_tree_changes(
    tree_layout = tree_layout
  )

  # --------------------------------------------------
  # Prepare anchor composition and pies
  # --------------------------------------------------

  assignments <- seu[[]][
    ,
    tree$columns,
    drop = FALSE
  ]

  solution_order <- tree$columns

  solution_map <- data.frame(
    solution = solution_order,
    resolution = tree$resolutions
  )

  anchor_solution <- if (anchor == "lowest") {
    solution_order[1]
  } else {
    utils::tail(solution_order, 1)
  }

  composition <- sctuneR::get_tree_anchor_composition(
    assignments = assignments,
    anchor = anchor_solution
  )

  pie_data <- sctuneR::get_tree_pie_data(
    tree_layout = tree_layout,
    composition = composition,
    solution_map = solution_map
  )

  tree_pies <- sctuneR::plot_tree_pies(
    tree_layout = tree_layout,
    pie_data = pie_data
  )

  # --------------------------------------------------
  # Trace an anchor cluster
  # --------------------------------------------------

  if (is.null(anchor_cluster)) {
    anchor_cluster <- composition$anchor_clusters[1]
  }

  anchor_trace_data <- sctuneR::get_tree_anchor_trace(
    assignments = assignments,
    anchor = anchor_solution,
    anchor_cluster = anchor_cluster,
    solution_order = solution_order
  )

  anchor_trace_plot <- sctuneR::plot_tree_anchor_trace(
    tree_layout = tree_layout,
    pie_data = pie_data,
    trace = anchor_trace_data,
    solution_map = solution_map,
    colours = tree_pies$colours
  )

  # --------------------------------------------------
  # Optional: trace all cells in a selected node
  # --------------------------------------------------

  node_trace_data <- NULL
  node_trace_plot <- NULL

  if (!is.null(node_trace)) {
    if (!is.list(node_trace) ||
        !all(c("direction", "resolution", "cluster") %in%
          names(node_trace))) {
      stop(
        "`node_trace` must contain direction, resolution and cluster.",
        call. = FALSE
      )
    }

    direction <- node_trace$direction

    if (!is.character(direction) ||
        length(direction) != 1L ||
        is.na(direction) ||
        !direction %in% c("from", "to")) {
      stop(
        "Node trace direction must be 'from' or 'to'.",
        call. = FALSE
      )
    }

    selected_node <- list(
      resolution = node_trace$resolution,
cluster = node_trace$cluster
    )

    node_trace_data <- sctuneR::get_tree_node_trace(
      assignments = assignments,
      solution_order = solution_order,
      solution_map = solution_map,
      trace_from = if (direction == "from") selected_node else NULL,
      trace_to = if (direction == "to") selected_node else NULL
    )

    node_trace_plot <- sctuneR::plot_tree_node_trace(
      tree_layout = tree_layout,
      pie_data = pie_data,
      node_trace = node_trace_data,
      solution_map = solution_map,
      colours = tree_pies$colours
    )
  }

  # --------------------------------------------------
  # Optional: trace a selected pie sector
  # --------------------------------------------------

  sector_trace_data <- NULL
  sector_trace_plot <- NULL

  if (!is.null(sector_trace)) {
    if (!is.list(sector_trace) ||
        !all(
          c("anchor_cluster", "resolution", "cluster") %in%
            names(sector_trace)
        )) {
      stop(
        paste(
          "`sector_trace` must contain anchor_cluster,",
          "resolution and cluster."
        ),
        call. = FALSE
      )
    }

    direction <- sector_trace$direction

    if (is.null(direction)) {
      direction <- "both"
    }

    anchor_resolution <- solution_map$resolution[
      match(anchor_solution, solution_map$solution)
    ]

    sector_trace_data <- sctuneR::get_tree_sector_trace(
      assignments = assignments,
      solution_order = solution_order,
      solution_map = solution_map,
      anchor_node = list(
        resolution = anchor_resolution,
        cluster = sector_trace$anchor_cluster
      ),
      selected_node = list(
        resolution = sector_trace$resolution,
        cluster = sector_trace$cluster
      ),
      direction = direction
    )

    sector_trace_plot <- sctuneR::plot_tree_sector_trace(
      tree_layout = tree_layout,
      pie_data = pie_data,
      sector_trace = sector_trace_data,
      solution_map = solution_map,
      colours = tree_pies$colours
    )
  }

  # --------------------------------------------------
  # Display and return results
  # --------------------------------------------------

  message("Anchor solution: ", anchor_solution)
  message(
    "Available anchor clusters: ",
    paste(composition$anchor_clusters, collapse = ", ")
  )
  message("Tracing anchor cluster: ", anchor_cluster)

  if (show_plots) {
    print(tree_layout$plot)
    print(tree_changes$plot)
    print(tree_pies$plot)
    print(anchor_trace_plot$plot)

    if (!is.null(node_trace_plot)) {
      print(node_trace_plot$plot)
    }

    if (!is.null(sector_trace_plot)) {
      print(sector_trace_plot$plot)
    }
  }

  list(
    tree = tree,
    layout = tree_layout,
    changes = tree_changes,
    assignments = assignments,
    solution_map = solution_map,
    composition = composition,
    pie_data = pie_data,
    pies = tree_pies,
    anchor_trace = anchor_trace_data,
    anchor_trace_plot = anchor_trace_plot,
    node_trace = node_trace_data,
    node_trace_plot = node_trace_plot,
    sector_trace = sector_trace_data,
    sector_trace_plot = sector_trace_plot
  )
}
