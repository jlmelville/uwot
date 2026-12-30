validate_target <- function(y, target_weight) {
  if (is.null(y)) {
    return(NULL)
  }
  if (
    !is_finite_scalar(target_weight) || target_weight < 0 || target_weight > 1
  ) {
    stop("target_weight must be a finite number between 0 and 1")
  }
  if ((is.data.frame(y) || is.matrix(y)) && !ncol(y)) {
    stop("y must have at least one column")
  }
  if (is.data.frame(y)) {
    # Column selection below relies on base data frame subsetting.
    y <- as.data.frame(y)
    for (i in seq_along(y)) {
      check_target_values(y[[i]], paste0("y column '", names(y)[i], "'"))
    }
  } else if (!nn_is_precomputed(y)) {
    check_target_values(y, "y")
  }
  y
}

check_target_values <- function(x, name) {
  if (is.factor(x)) {
    return(invisible(NULL))
  }
  if (!is.numeric(x)) {
    stop(name, " must be numeric or a factor. Convert labels with factor().")
  }
  if (anyNA(x)) {
    stop("numeric ", name, " cannot contain NA")
  }
  if (has_infinite_values(x)) {
    stop("numeric ", name, " must be finite")
  }
}

supervise_graph <- function(
  V,
  y,
  n_vertices,
  target_metric,
  target_n_neighbors,
  target_weight,
  nn_method,
  n_trees,
  search_k,
  method,
  perplexity,
  kernel,
  n_threads,
  n_build_threads,
  grain_size,
  pca,
  pca_method,
  tmpdir,
  direct,
  verbose
) {
  if ((is.atomic(y) || is.data.frame(y)) && NROW(y) != n_vertices) {
    stop("target data must have one row per training observation")
  }
  # Supplied input neighbors do not describe the target space.
  target_nn_method <- if (is.character(nn_method)) nn_method else NULL
  tsmessage("Processing y data")

  if (!is.list(target_metric)) {
    target_metrics <- list(c())
    names(target_metrics) <- target_metric
  } else {
    blocks <- find_categoricals(target_metric)
    target_metrics <- blocks$metrics
    columns <- unique(blocks$categoricals)
    if (length(columns) && (is.data.frame(y) || is.numeric(y))) {
      # Encode class identity before passing integer labels to the intersection.
      y <- as.data.frame(y)
      y[columns] <- lapply(y[columns], as.factor)
    }
  }

  ycat <- NULL
  if (is.data.frame(y)) {
    categorical <- vapply(y, is.factor, logical(1))
    if (any(categorical)) {
      ycat <- y[categorical]
    }
    if (length(target_metrics) && any(!categorical)) {
      y <- as.matrix(y[!categorical])
    } else {
      y <- NULL
    }
  } else if (is.list(y)) {
    target_nn_method <- normalize_nn_method(y)
    check_graph_list(target_nn_method, n_vertices)
  } else if (is.numeric(y)) {
    y <- as.matrix(y)
  } else if (is.factor(y)) {
    ycat <- data.frame(y)
    y <- NULL
  }

  if (!is.null(y)) {
    if (!nn_is_precomputed(target_nn_method)) {
      check_n_neighbors(target_n_neighbors, n_vertices, "target_n_neighbors")
    }
    yd2sr <- data2set(
      X = y,
      Xcat = ycat,
      n_neighbors = target_n_neighbors,
      metrics = target_metrics,
      nn_method = target_nn_method,
      n_trees = n_trees,
      search_k = search_k,
      method = method,
      set_op_mix_ratio = 1.0,
      local_connectivity = 1.0,
      bandwidth = 1.0,
      perplexity = perplexity,
      kernel = kernel,
      ret_sigma = FALSE,
      n_threads = n_threads,
      n_build_threads = n_build_threads,
      grain_size = grain_size,
      ret_model = FALSE,
      pca = pca,
      pca_center = TRUE,
      pca_method = pca_method,
      n_vertices = n_vertices,
      tmpdir = tmpdir,
      verbose = verbose,
      direct = direct
    )

    tsmessage(
      "Intersecting X and Y sets with target weight = ",
      formatC(target_weight)
    )
    # behavior for supervised UMAP: do reset local connectivity
    # don't reset metric (same as Python UMAP as of 0.5.3)
    V <- set_intersect(V, yd2sr$V, target_weight, reset_connectivity = TRUE)
  } else if (!is.null(ycat)) {
    V <- categorical_intersection_df(
      ycat,
      V,
      weight = target_weight,
      verbose = verbose
    )
  }
  V
}

# Combine a fuzzy simplicial set with another fuzzy simplicial set
# generated from categorical data using categorical distances. The target
# data is assumed to be categorical label data (a vector of labels),
# and this will update the fuzzy simplicial set to respect that label data.
# TODO: optional category cardinality based weighting of distance
# simplicial_set The input fuzzy simplicial set.
# target The categorical labels to use in the intersection.
# unknown_dist Distance from an unknown label (NA) to any point.
# far_dist The distance between unmatched labels.
# Return The resulting intersected fuzzy simplicial set.
categorical_simplicial_set_intersection <- function(
  simplicial_set,
  target,
  unknown_dist = 1.0,
  far_dist = 5.0,
  verbose = FALSE
) {
  # Convert to dgTMatrix to get to the j indices
  simplicial_set <- methods::as(simplicial_set, "TsparseMatrix")
  simplicial_set@x <- fast_intersection_cpp(
    simplicial_set@i,
    simplicial_set@j,
    simplicial_set@x,
    target,
    unknown_dist,
    far_dist
  )

  # drop0 converts back to dgCMatrix
  reset_local_connectivity(Matrix::drop0(simplicial_set))
}

# Reset the local connectivity requirement -- each data sample should
# have complete confidence in at least one 1-simplex in the simplicial set.
# We can enforce this by locally rescaling confidences, and then remerging the
# different local simplicial sets together.
reset_local_connectivity <-
  function(
    simplicial_set,
    reset_local_metric = FALSE,
    num_local_metric_neighbors = 15,
    n_threads = NULL,
    verbose = FALSE
  ) {
    # Python UMAP stores graph as CSR uwot uses CSC so need to be careful about
    # which axis to normalize
    simplicial_set <- col_max_normalize(simplicial_set)
    if (reset_local_metric) {
      if (is.null(n_threads)) {
        n_threads <- default_num_threads()
      }
      n_threads <- resolve_search_threads(n_threads, "n_threads", verbose)
      tsmessage(
        "Resetting local metric",
        pluralize("thread", n_threads, " using")
      )
      metric_res <-
        reset_local_metrics_parallel(
          simplicial_set@p,
          simplicial_set@x,
          num_local_metric_neighbors = num_local_metric_neighbors,
          n_threads = n_threads
        )
      simplicial_set@x <- metric_res$values
      # TODO: at least some failures are very typical and it doesn't seem to
      # affect results, so not worth reporting this for now.
      # if (metric_res$n_failures > 0) {
      #   tsmessage(metric_res$n_failures, " local metric reset failures")
      # }
    }
    fuzzy_set_union(simplicial_set)
  }

general_simplicial_set_intersection <- function(left, right, weight) {
  left <- as_neighbor_graph(left)
  right <- as_neighbor_graph(right)
  result <- methods::as(left + right, "TsparseMatrix")

  result@x <- general_sset_intersection_cpp(
    left@p,
    left@i,
    left@x,
    right@p,
    right@i,
    right@x,
    result@i,
    result@j,
    result@x,
    weight
  )

  result
}

# Sparse Matrix functions -------------------------------------------------

# normalize each column of a dgCMatrix by its maximum
# https://stackoverflow.com/questions/39284774/column-rescaling-for-a-very-large-sparse-matrix-in-r
col_max_normalize <- function(X) {
  X@x <- X@x / rep.int(colMaxs(X), diff(X@p))
  X
}

# column maximums of a dgCMatrix
colMaxs <- function(X) {
  ptr <- X@p
  xs <- X@x
  vapply(
    1:ncol(X),
    function(i) {
      if (ptr[i + 1] > ptr[i]) {
        max(xs[(ptr[i] + 1):ptr[i + 1]])
      } else {
        0
      }
    },
    numeric(1)
  )
}

set_intersect <- function(
  A,
  B,
  weight = 0.5,
  reset_connectivity = TRUE,
  reset_local_metric = FALSE,
  n_threads = NULL,
  verbose = FALSE
) {
  A <- general_simplicial_set_intersection(
    A,
    B,
    weight
  )
  A <- Matrix::drop0(A)
  # https://github.com/lmcinnes/umap/issues/58#issuecomment-437633658
  # For now always reset
  if (reset_connectivity) {
    A <- reset_local_connectivity(
      A,
      reset_local_metric = reset_local_metric,
      n_threads = n_threads,
      verbose = verbose
    )
  }
  A
}

categorical_intersection_df <- function(X, V, weight = 0.5, verbose = FALSE) {
  tsmessage(
    "Carrying out categorical intersection for ",
    pluralize("column", ncol(X))
  )
  for (i in 1:ncol(X)) {
    V <- categorical_intersection(
      X[, i],
      V,
      weight = weight,
      verbose = (verbose && i == 1)
    )
  }
  V
}

categorical_intersection <- function(x, V, weight, verbose = FALSE) {
  if (is.null(V)) {
    stop("V cannot be null for categorical intersection")
  }
  if (weight < 1.0) {
    far_dist <- 2.5 * (1.0 / (1.0 - weight))
  } else {
    far_dist <- 1.0e12
  }
  tsmessage(
    "Applying categorical set intersection, weight = ",
    formatC(weight),
    " far distance = ",
    formatC(far_dist)
  )

  V <- categorical_simplicial_set_intersection(
    V,
    x,
    far_dist = far_dist,
    verbose = verbose
  )
  V
}
