# allow (idx, dist) or (index, distance): convert the latter to the former
normalize_nn_graph <- function(graph) {
  if (is.null(graph[["idx"]]) && is.matrix(graph[["index"]])) {
    graph[["idx"]] <- graph[["index"]]
    graph[["index"]] <- NULL
  }
  if (is.null(graph[["dist"]]) && is.matrix(graph[["distance"]])) {
    graph[["dist"]] <- graph[["distance"]]
    graph[["distance"]] <- NULL
  }
  # Allow small negative roundoff from older HNSW cosine searches.
  d <- graph[["dist"]]
  if (is.double(d) && length(d)) {
    low <- min(d)
    if (isTRUE(low < 0 && low >= -1e-6)) {
      graph$dist <- pmax(d, 0)
    }
  }
  graph
}

# in the knn graph case we will allow (idx, dist) or (index, distance)
# for compatibility with BiocNeighbors
normalize_nn_method <- function(nn_method) {
  if (is.null(nn_method) || !is.list(nn_method) || !is.null(nn_method$type)) {
    return(nn_method)
  }

  # the case where we have a single list with (idx, dist) or (index, distance)
  if (
    !is.null(nn_method[["idx"]]) ||
      !is.null(nn_method[["dist"]]) ||
      !is.null(nn_method[["index"]]) ||
      !is.null(nn_method[["distance"]])
  ) {
    nn_method <- normalize_nn_graph(nn_method)
    return(nn_method)
  }

  # the case where we have a list of knn graphs
  for (i in seq_along(nn_method)) {
    graph <- nn_method[[i]]
    if (is.list(graph) && is.null(graph$type)) {
      nn_method[[i]] <- normalize_nn_graph(graph)
    }
  }
  nn_method
}

# an nn graph not in a list
nn_is_single <- function(nn) {
  (is.list(nn) && !is.null(nn$idx)) || is_sparse_matrix(nn)
}

# TRUE if nn is a sparse matrix or an untagged list. This covers passing in
# a single nn graph, sparse distance matrix or list thereof, but excludes a
# tagged annoy index or a string like "euclidean"
nn_is_precomputed <- function(nn) {
  (is.list(nn) && is.null(nn$type)) || is_sparse_matrix(nn)
}

check_graph <- function(
  graph,
  expected_rows = NULL,
  expected_cols = NULL,
  n_reference = NULL,
  block = 1L
) {
  idx <- graph$idx
  dist <- graph$dist
  if (!methods::is(idx, "matrix")) {
    stop("neighbor graph must contain an 'idx' matrix")
  }
  if (!methods::is(dist, "matrix")) {
    stop("neighbor graph must contain a 'dist' matrix")
  }
  if (!all(dim(idx) == dim(dist))) {
    stop("'idx' and 'dist' matrices must have identical dimensions")
  }
  min_neighbors <- if (is.null(n_reference)) 2L else 1L
  if (!nrow(idx) || ncol(idx) < min_neighbors) {
    stop("neighbor graph has too few observations or neighbors")
  }
  # graph may be our only source of input data, in which case no other source
  # to validate from
  if (!is.null(expected_rows)) {
    if (nrow(idx) != expected_rows) {
      stop("idx matrix has unexpected number of rows")
    }
  }
  if (!is.null(expected_cols) && !is.na(expected_cols)) {
    if (ncol(idx) != expected_cols) {
      stop("idx matrix has unexpected number of columns")
    }
  }
  # graph should not contain missing data
  if (anyNA(idx) || anyNA(dist)) {
    stop("neighbor graph contains missing data")
  }

  if (!is.numeric(idx)) {
    stop("neighbor indices must be positive integers")
  }
  if (!is.numeric(dist)) {
    stop("neighbor distances must be numeric")
  }
  if (is.null(n_reference) && ncol(idx) > nrow(idx)) {
    stop("Invalid neighbors: number exceeds number of observations")
  }
  check_neighbor_rows(idx, dist, n_reference, block)
}

check_sparse_distances <- function(graph) {
  if ("x" %in% methods::slotNames(graph) && length(graph@x)) {
    minimum <- min(graph@x)
    if (is.na(minimum)) {
      stop("Missing values found in sparse distances")
    }
    if (minimum < 0 || !is.finite(max(graph@x))) {
      stop("Sparse neighbor distances must be finite and non-negative")
    }
  }
}

check_sparse_graph <- function(
  graph,
  expected_rows = NULL,
  expected_cols = NULL,
  bipartite = FALSE
) {
  if (!is.null(expected_rows)) {
    if (nrow(graph) != expected_rows) {
      stop("Sparse distance matrix has unexpected number of rows")
    }
  }
  if (!is.null(expected_cols)) {
    if (ncol(graph) != expected_cols) {
      stop("Sparse distance matrix has unexpected number of cols")
    }
  }
  if (!bipartite) {
    if (nrow(graph) != ncol(graph)) {
      stop("Sparse distance matrix must have same number of rows and cols")
    }
  }
  check_sparse_distances(graph)
}

check_graph_list <- function(
  graph_list,
  expected_rows = NULL,
  expected_cols = NULL
) {
  if (nn_is_single(graph_list)) {
    graph_list <- list(graph_list)
  }
  num_nns <- length(graph_list)
  if (num_nns == 0) {
    stop("precalculated graph list is empty")
  }
  for (i in 1:num_nns) {
    graph <- graph_list[[i]]
    if (is.list(graph)) {
      check_graph(graph, expected_rows, expected_cols, block = i)
    } else if (is_sparse_matrix(graph)) {
      check_sparse_graph(
        graph,
        expected_rows,
        expected_cols
      )
    } else {
      stop("Unknown neighbor data format")
    }
  }
  num_nns
}

nn_graph_row_names_list <- function(graph_list) {
  if (nn_is_single(graph_list)) {
    graph_list <- list(graph_list)
  }
  xnames <- NULL
  for (i in 1:length(graph_list)) {
    graph <- graph_list[[i]]
    if (is.list(graph)) {
      xnames <- nn_graph_row_names(graph)
    } else if (is_sparse_matrix(graph)) {
      xnames <- row.names(graph)
    } else {
      stop("Unknown neighbor data format")
    }
    if (!is.null(xnames)) {
      break
    }
  }
  xnames
}

# from a nn graph (or list) get the first non-NULL row names
nn_graph_row_names <- function(graph) {
  xnames <- NULL
  if (!is.null(row.names(graph$idx))) {
    xnames <- row.names(graph$idx)
  }
  if (is.null(xnames) && !is.null(row.names(graph$dist))) {
    xnames <- row.names(graph$dist)
  }
  xnames
}

nn_graph_nbrs_list <- function(graph_list) {
  if (nn_is_single(graph_list)) {
    graph_list <- list(graph_list)
  }
  sapply(graph_list, nn_graph_nbrs)
}

# from a nn graph (or list) get the number of neighbors
nn_graph_nbrs <- function(graph) {
  if (is.list(graph)) {
    ncol(graph$idx)
  } else if (is_sparse_matrix(graph)) {
    NA
  } else {
    stop("Unknown neighbor data format")
  }
}

# Expand implied entries and put weights in the order used by native code.
as_neighbor_graph <- function(X) {
  X <- methods::as(
    methods::as(Matrix::drop0(X), "generalMatrix"),
    "CsparseMatrix"
  )
  if (methods::is(X, "dMatrix")) X else methods::as(X, "dMatrix")
}

# One zero-based column index for each stored edge, in CSC order.
edge_columns <- function(graph) {
  rep.int(seq_len(ncol(graph)) - 1L, diff(graph@p))
}
