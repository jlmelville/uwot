find_nn <- function(
  X,
  k,
  method = "fnn",
  metric = "euclidean",
  n_trees = 50,
  search_k = 2 * k * n_trees,
  nn_args = nn_args,
  tmpdir = tempdir(),
  n_threads = NULL,
  n_build_threads = NULL,
  grain_size = 1,
  ret_index = FALSE,
  sparse_is_distance = TRUE,
  verbose = FALSE
) {
  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  if (is.null(n_build_threads)) {
    n_build_threads <- n_threads
  }

  if (inherits(X, "dist")) {
    res <- dist_nn(X, k, verbose = verbose)
  } else if (sparse_is_distance && is_sparse_matrix(X)) {
    # sparse distance matrix
    if (Matrix::isTriangular(X)) {
      res <- sparse_tri_nn(X, k, verbose = verbose)
    } else {
      res <- sparse_nn(X, k, verbose = verbose)
    }
  } else {
    if (is_sparse_matrix(X) && method != "nndescent") {
      stop("Sparse matrix input only supported for nndescent method.")
    }
    # normal matrix
    switch(
      method,
      "fnn" = {
        res <- FNN_nn(X, k = k)
      },
      "annoy" = {
        nn_args_names <- names(nn_args)

        if ("n_trees" %in% nn_args_names) {
          n_trees <- nn_args$n_trees
        }

        res <- annoy_nn(
          X,
          k = k,
          metric = metric,
          n_trees = n_trees,
          search_k = annoy_search_k(nn_args, search_k),
          tmpdir = tmpdir,
          n_threads = n_threads,
          ret_index = ret_index,
          verbose = verbose
        )
      },
      "hnsw" = {
        nn_args$X <- X
        nn_args$k <- k
        nn_args$metric <- metric
        nn_args$n_threads <- n_threads
        nn_args$n_build_threads <- n_build_threads
        nn_args$verbose <- verbose
        nn_args$ret_index <- ret_index

        res <- do.call(hnsw_nn, nn_args)
      },
      "nndescent" = {
        res <- nndescent_nn(
          X,
          k = k,
          metric = metric,
          nn_args = nn_args,
          n_threads = n_threads,
          n_build_threads = n_build_threads,
          ret_index = ret_index,
          verbose = verbose
        )
      },
      stop("Unknown method: ", method)
    )
    if (method != "fnn") {
      res <- self_first(res)
    }
  }
  res
}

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

# Training searches can return a duplicate observation before the query itself,
# or omit self at the cutoff. Keep the backend's ordering among other ties.
self_first <- function(nn) {
  ids <- seq_len(nrow(nn$idx))
  k <- ncol(nn$idx)
  misplaced <- which(nn$idx[, 1] != ids)
  if (!length(misplaced) && all(nn$dist[, 1] == 0)) {
    return(nn)
  }
  for (i in misplaced) {
    other <- which(nn$idx[i, ] != i)[seq_len(k - 1L)]
    nn$idx[i, ] <- c(i, nn$idx[i, other])
    nn$dist[i, ] <- c(0, nn$dist[i, other])
  }
  nn$dist[, 1] <- 0
  nn
}

FNN_nn <- function(X, k = 10) {
  # An explicit query returns k distinct candidates even for tied duplicates.
  # get.knn's implicit removal of self can discard a different observation.
  fnn <- FNN::get.knnx(X, X, k = k)
  self_first(list(idx = fnn$nn.index, dist = fnn$nn.dist))
}

dist_nn <- function(X, k, verbose = FALSE) {
  tsmessage("Finding nearest neighbors from distance matrix")
  X <- as.matrix(X)
  # Sort self before every other observation, including exact duplicates.
  diag(X) <- -Inf
  idx <- t(apply(X, 2, order))[, seq_len(k), drop = FALSE]
  diag(X) <- 0
  dist <- matrix(0, nrow(X), ncol(idx))
  for (i in seq_len(nrow(X))) {
    dist[i, ] <- X[i, idx[i, ]]
  }
  dimnames(idx) <- NULL
  list(idx = idx, dist = dist)
}

sparse_nn <- function(X, k, verbose = FALSE) {
  tsmessage("Finding nearest neighbors from sparse matrix")
  X <- as_neighbor_graph(X)
  n <- nrow(X)
  k_other <- k - 1L
  idx <- matrix(0L, n, k_other)
  dist <- matrix(0, n, k_other)
  for (i in seq_len(n)) {
    start <- X@p[i]
    entries <- start + seq_len(X@p[i + 1L] - start)
    # The self-neighbor is added separately.
    entries <- entries[X@i[entries] != i - 1L]
    degree <- length(entries)
    if (degree < k_other) {
      stop(
        "Row ",
        i,
        " of distance matrix has only ",
        degree,
        " defined distances"
      )
    }
    selected <- entries[order(X@x[entries])[seq_len(k_other)]]
    idx[i, ] <- X@i[selected] + 1L
    dist[i, ] <- X@x[selected]
  }
  list(idx = cbind(seq_len(n), idx), dist = cbind(rep(0, n), dist))
}

sparse_tri_nn <- function(X, k, verbose = FALSE) {
  uplo <- if (Matrix::isTriangular(X, upper = TRUE)) "U" else "L"
  sparse_nn(Matrix::forceSymmetric(X, uplo), k, verbose = verbose)
}

is_binary_metric <- function(metric) {
  metric %in%
    c(
      "dice",
      "hamming",
      "jaccard",
      "kulsinski",
      "matching",
      "rogerstanimoto",
      "russellrao",
      "sokalmichener",
      "sokalsneath",
      "yule"
    )
}
