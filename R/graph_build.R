# Get the number of vertices in X
x2nv <- function(X) {
  if (is.list(X)) {
    if (!is.null(X$idx)) {
      n_vertices <- x2nv(X$idx)
    } else {
      if (length(X) > 0) {
        n_vertices <- x2nv(X[[1]])
      } else {
        stop("Can't find n_vertices for list X")
      }
    }
  } else if (inherits(X, "dist")) {
    n_vertices <- attr(X, "Size")
  } else if (is_sparse_matrix(X)) {
    # older code path where distance matrix was part of X rather than nn_method
    # used nrow, but transform was not supported so nrow == ncol
    n_vertices <- ncol(X)
  } else if (methods::is(X, "data.frame") || methods::is(X, "matrix")) {
    n_vertices <- nrow(X)
  } else if (is.numeric(X)) {
    n_vertices <- length(X)
  } else {
    stop("Can't find number of vertices for X of type '", class(X)[1], "'")
  }
  n_vertices
}

data2set <- function(
  X,
  Xcat,
  n_neighbors,
  metrics,
  nn_method,
  n_trees,
  search_k,
  method,
  set_op_mix_ratio,
  local_connectivity,
  bandwidth,
  perplexity,
  kernel,
  ret_sigma,
  n_threads,
  n_build_threads,
  grain_size,
  ret_model,
  n_vertices = x2nv(X),
  tmpdir = tempdir(),
  pca = NULL,
  pca_center = TRUE,
  pca_method = "irlba",
  nn_args = list(),
  sparse_is_distance = TRUE,
  verbose = FALSE,
  direct = FALSE
) {
  V <- NULL
  nns <- list()
  nblocks <- length(metrics)
  sigma <- NULL
  # Check for precalculated NN data in nn_method
  if (is.list(nn_method)) {
    if (is.null(nn_method$idx)) {
      nblocks <- length(nn_method)
      if (nblocks == 0) {
        stop("Incorrect format for precalculated neighbor data")
      }
    } else {
      nblocks <- 1
      # wrap nn data in a list so data is always a list of lists
      nn_method <- list(nn_method)
    }
    metrics <- replicate(nblocks, NULL, simplify = FALSE)
    names(metrics) <- rep("precomputed", nblocks)
  }

  if (nblocks > 1) {
    tsmessage("Found ", nblocks, " blocks of data")
  }
  mnames <- tolower(names(metrics))
  if (is.null(nn_method)) {
    if (methods::is(X, "matrix")) {
      if (
        n_vertices < 4096 &&
          !ret_model &&
          all(mnames == "euclidean")
      ) {
        tsmessage("Using FNN for neighbor search, n_neighbors = ", n_neighbors)
        nn_method <- "fnn"
      } else {
        tsmessage(
          "Using Annoy for neighbor search, n_neighbors = ",
          n_neighbors
        )
        nn_method <- "annoy"
      }
    } else {
      # It's a dist, or an actual distance matrix (sparse or triangular)
      nn_method <- "matrix"
    }
  }

  pca_models <- list()
  for (i in 1:nblocks) {
    metric <- mnames[[i]]
    if (is.character(nn_method) && nn_method == "annoy") {
      metric <- match.arg(metric, c(annoy_metrics, "precomputed"))
    }
    # Defaults for this block which can be overridden
    pca_i <- pca
    pca_center_i <- pca_center

    subset <- metrics[[i]]
    if (is.null(subset)) {
      Xsub <- X
    } else if (is.list(subset)) {
      # e.g. "euclidean" = list(1:10, pca_center = FALSE),
      lsres <- lsplit_unnamed(subset)
      if (is.null(lsres$unnamed)) {
        stop("Error: no subset provided for block ", i)
      }
      if (length(lsres$unnamed) != 1) {
        stop("Error: only one unnamed item should be provided for block ", i)
      }
      subset <- lsres$unnamed[[1]]

      # possible overrides
      if (!is.null(lsres$named)) {
        lsnamed <- lsres$named
        lsnames <- names(lsnamed)
        if (!is.null(lsnamed$pca_center)) {
          pca_center_i <- lsnamed$pca_center
        }
        # PCA argument can be NULL, so need to check if it was explicitly provided
        if ("pca" %in% lsnames) {
          pca_i <- lsnamed$pca
          if (!is.null(pca_i)) {
            check_dimension(pca_i, "pca")
          }
        }
      }
      Xsub <- X[, subset, drop = FALSE]
    } else {
      Xsub <- X[, subset, drop = FALSE]
    }

    if (!is.null(X) && is.matrix(X)) {
      block_size <- ncol(Xsub)
      if (block_size == 0) {
        stop("Block ", i, " has zero size")
      }
      if (nblocks > 1) {
        tsmessage(
          "Processing block ",
          i,
          " of ",
          nblocks,
          " with size ",
          block_size,
          " using metric '",
          metric,
          "'"
        )
      }
    } else {
      # X is NULL or dist or something like that
      if (nblocks > 1) {
        tsmessage(
          "Processing block ",
          i,
          " of ",
          nblocks,
          " using metric '",
          metric,
          "'"
        )
      }
    }

    if (
      !is.null(pca_i) &&
        (is.matrix(X) ||
          (!sparse_is_distance &&
            metric != "precomputed" &&
            is_sparse_matrix(X))) &&
        !is_binary_metric(metric) &&
        ncol(X) > pca_i &&
        (ncol(Xsub) > pca_i || (nblocks > 1 && ncol(Xsub) == pca_i)) &&
        nrow(Xsub) > pca_i
    ) {
      if (is_sparse_matrix(X)) {
        stop(
          "PCA preprocessing is unavailable for sparse features (block ",
          i,
          "). Set pca = NULL or supply a dense matrix."
        )
      }
      tsmessage("Reducing column dimension to ", pca_i, " via PCA")
      pca_res <- pca_init(
        Xsub,
        pca_i,
        ret_extra = ret_model,
        center = pca_center_i,
        pca_method = pca_method,
        verbose = verbose
      )
      if (ret_model) {
        Xsub <- pca_res$scores
        pca_models[[as.character(i)]] <- pca_res[c("center", "rotation")]
        pca_res <- NULL
      } else {
        Xsub <- pca_res
      }
    }

    nn_sub <- nn_method
    # Extract this block of nn data from list of lists
    if (metric == "precomputed") {
      nn_sub <- nn_method[[i]]
      n_neighbors <- NULL
    }

    x2set_res <- x2set(
      X = Xsub,
      n_neighbors = n_neighbors,
      metric = metric,
      nn_method = nn_sub,
      n_trees = n_trees,
      search_k = search_k,
      method = method,
      set_op_mix_ratio = set_op_mix_ratio,
      local_connectivity = local_connectivity,
      bandwidth = bandwidth,
      perplexity = perplexity,
      kernel = kernel,
      ret_sigma = ret_sigma,
      n_threads = n_threads,
      n_build_threads = n_build_threads,
      grain_size = grain_size,
      ret_model = ret_model,
      n_vertices = n_vertices,
      nn_args = nn_args,
      tmpdir = tmpdir,
      sparse_is_distance = sparse_is_distance,
      verbose = verbose,
      direct = direct
    )
    Vblock <- x2set_res$V
    nn <- x2set_res$nn
    nns[[i]] <- nn
    names(nns)[[i]] <- metric
    if (is.null(V)) {
      V <- Vblock
    } else {
      # TODO: should at least offer the option to reset the local metric here
      # TODO: make , reset_local_metric = TRUE the default (breaking change)
      V <- set_intersect(V, Vblock, weight = 0.5, reset_connectivity = TRUE)
    }
    if (ret_sigma && is.null(sigma)) {
      # No idea how to combine different neighborhood sizes so just return the
      # first set
      sigma <- x2set_res$sigma
      rho <- x2set_res$rho
      dint <- x2set_res$dint
    }
  }

  if (!is.null(Xcat)) {
    V <- categorical_intersection_df(Xcat, V, weight = 0.5, verbose = verbose)
  }

  res <- list(V = V, nns = nns, pca_models = pca_models)
  if (ret_model && is.character(nn_method)) {
    res$nn_method <- nn_method
  }
  if (!is.null(sigma)) {
    res$sigma <- sigma
    res$rho <- rho
    res$dint <- dint
  }
  res
}

x2nn <- function(
  X,
  n_neighbors,
  metric,
  nn_method,
  n_trees,
  search_k,
  tmpdir = tempdir(),
  n_threads,
  n_build_threads,
  grain_size,
  ret_model,
  nn_args = list(),
  sparse_is_distance = TRUE,
  verbose = FALSE
) {
  if (is.list(nn_method)) {
    return(nn_method)
  }
  if (nn_method == "fnn" && metric != "euclidean") {
    stop(
      "nn_method = 'FNN' is only compatible with distance metric ",
      "'euclidean'"
    )
  }
  if (nn_method == "fnn" && ret_model) {
    stop("nn_method = 'FNN' is incompatible with ret_model = TRUE")
  }
  find_nn(
    X = X,
    k = n_neighbors,
    method = nn_method,
    metric = metric,
    n_trees = n_trees,
    search_k = search_k,
    nn_args = nn_args,
    tmpdir = tmpdir,
    n_threads = n_threads,
    n_build_threads = n_build_threads,
    grain_size = grain_size,
    ret_index = ret_model,
    sparse_is_distance = sparse_is_distance,
    verbose = verbose
  )
}

nn2set <- function(
  method,
  nn,
  set_op_mix_ratio,
  local_connectivity,
  bandwidth,
  perplexity,
  kernel,
  ret_sigma,
  n_threads,
  grain_size,
  verbose = FALSE,
  direct = FALSE
) {
  sigma <- NULL
  res <- list()
  if (method == "largevis") {
    if (kernel == "gauss" && perplexity > ncol(nn$dist) - 1) {
      stop(
        "perplexity cannot exceed the number of neighbors excluding self (",
        ncol(nn$dist) - 1,
        ")"
      )
    }
    if (kernel == "knn" && perplexity >= nrow(nn$dist)) {
      stop("perplexity can be no larger than ", nrow(nn$dist) - 1)
    }
    Vres <- perplexity_similarities(
      nn = nn,
      perplexity = perplexity,
      ret_sigma = ret_sigma,
      n_threads = n_threads,
      grain_size = grain_size,
      kernel = kernel,
      verbose = verbose,
      direct = direct
    )
    res$V <- Vres$matrix
    if (ret_sigma && !is.null(Vres$sigma)) {
      res$sigma <- Vres$sigma
      res$dint <- Vres$dint
    }
  } else {
    Vres <- fuzzy_simplicial_set(
      nn = nn,
      set_op_mix_ratio = set_op_mix_ratio,
      local_connectivity = local_connectivity,
      bandwidth = bandwidth,
      ret_sigma = ret_sigma,
      n_threads = n_threads,
      grain_size = grain_size,
      verbose = verbose,
      direct = direct
    )
    if (ret_sigma) {
      res$V <- Vres$matrix
      res$sigma <- Vres$sigma
      res$rho <- Vres$rho
    } else {
      res$V <- Vres
    }
  }
  res
}

x2set <- function(
  X,
  n_neighbors,
  metric,
  nn_method,
  n_trees,
  search_k,
  method,
  set_op_mix_ratio,
  local_connectivity,
  bandwidth,
  perplexity,
  kernel,
  ret_sigma,
  n_threads,
  n_build_threads,
  grain_size,
  ret_model,
  n_vertices = x2nv(X),
  tmpdir = tempdir(),
  nn_args = list(),
  sparse_is_distance = TRUE,
  verbose = FALSE,
  direct = FALSE
) {
  if (is_sparse_matrix(nn_method)) {
    nn <- nn_method
    if (nrow(nn) != ncol(nn)) {
      stop("Sparse distance matrix must have same number of rows and cols")
    }
    if (nrow(nn) != n_vertices) {
      stop("Sparse distance matrix must have same dimensions as input data")
    }
  } else {
    nn <- x2nn(
      X = X,
      n_neighbors = n_neighbors,
      metric = metric,
      nn_method = nn_method,
      n_trees = n_trees,
      search_k = search_k,
      tmpdir = tmpdir,
      n_threads = n_threads,
      n_build_threads = n_build_threads,
      grain_size = grain_size,
      ret_model = ret_model,
      nn_args = nn_args,
      sparse_is_distance = sparse_is_distance,
      verbose = verbose
    )
    if (any(is.infinite(nn$dist))) {
      stop("Infinite distances found in nearest neighbors")
    }
  }
  gc(full = FALSE)

  nn2set_res <- nn2set(
    method = method,
    nn = nn,
    set_op_mix_ratio = set_op_mix_ratio,
    local_connectivity = local_connectivity,
    bandwidth = bandwidth,
    perplexity = perplexity,
    kernel = kernel,
    ret_sigma = ret_sigma,
    n_threads = n_threads,
    grain_size = grain_size,
    verbose = verbose,
    direct = direct
  )
  V <- nn2set_res$V

  if (anyNA(V)) {
    stop("Non-finite entries in the input matrix")
  }
  gc(full = FALSE)

  res <- list(
    nn = nn,
    V = V
  )
  if (ret_sigma && !is.null(nn2set_res$sigma)) {
    res$sigma <- nn2set_res$sigma
    res$rho <- nn2set_res$rho
    res$dint <- nn2set_res$dint
  }
  res
}
