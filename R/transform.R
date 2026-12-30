#' Add New Points to an Existing Embedding
#'
#' Carry out an embedding of new data using an existing embedding. Requires
#' using the result of calling \code{\link{umap}} or \code{\link{tumap}} with
#' \code{ret_model = TRUE}.
#'
#' If the model was fitted with precomputed neighbors, supply neighbors from
#' each query to the training observations via \code{nn_method}. If the fitted
#' metric included factor columns, projection uses only the numeric columns.
#'
#' @param X The new data to be transformed, either a matrix or a data frame with
#'   the same number of columns as the training data. When both inputs are data
#'   frames and the model records the fitted numeric column names, uniquely
#'   named columns can be supplied in any order. Each fitted numeric column
#'   must be present and numeric. For matrices or models without saved column
#'   names, supply the columns in their original order. If you fitted a
#'   numeric matrix, all query columns must be numeric. Numeric features must
#'   be finite. When searching an NN-Descent index, use the same storage
#'   format (dense or sparse) as the training features.
#' @param model Data associated with an existing embedding. Projection uses
#'   the model's \code{bandwidth_solver}, defaulting to \code{"compatible"}
#'   for models saved without that setting.
#' @param nn_method Optional pre-calculated nearest neighbor data. There are
#'   two supported formats. The first is a list consisting of two elements:
#'   \itemize{
#'     \item \code{"idx"}. A \code{n_vertices x n_neighbors} matrix where
#'     \code{n_vertices} is the number of observations in \code{X}. The contents
#'     of the matrix should be the integer indexes of the data used to generate
#'     the \code{model}, which are the \code{n_neighbors}-nearest neighbors of
#'     the data to be transformed.
#'     \item \code{"dist"}. A \code{n_vertices x n_neighbors} matrix
#'     containing the distances of the nearest neighbors.
#'     Each row must have distinct neighbor IDs and finite, non-negative
#'     distances in non-decreasing order. Ties are allowed.
#'     Distances down to \code{-1e-6} are rounded up to zero for compatibility
#'     with older cosine searches.
#'   }
#'   The second supported format is a sparse distance matrix of type
#'   \code{dgCMatrix}, with dimensions \code{n_model_vertices x n_vertices},
#'   where \code{n_model_vertices} is the number of observations in the original
#'   data that generated the model. Distances should be arranged by column, i.e.
#'   a non-zero entry in row \code{j} of the \code{i}th column indicates that
#'   the \code{j}th observation in the original data used to generate the
#'   \code{model} is a nearest neighbor of the \code{i}th observation in the new
#'   data, with the distance given by the value of that element. In this format,
#'   a different number of neighbors is allowed for each observation, i.e.
#'   each column can contain a different number of non-zero values.
#'   For multiple metrics, supply one graph per block in fitting order.
#'   Each dense query graph must match the neighbor count of its training
#'   block if that block used a fixed count. For a model fitted with a
#'   search index, you can also supply a single graph for the whole model.
#'   Supplying graphs skips the index search and its package dependencies.
#' @param init_weighted If \code{TRUE}, then initialize the embedded coordinates
#'   of \code{X} using a weighted average of the coordinates of the nearest
#'   neighbors from the original embedding in \code{model}, where the weights
#'   used are the edge weights from the UMAP smoothed knn distances. Otherwise,
#'   use an un-weighted average.
#'   This parameter will be deprecated and removed at version 1.0 of this
#'   package. Use the \code{init} parameter as a replacement, replacing
#'   \code{init_weighted = TRUE} with \code{init = "weighted"} and
#'   \code{init_weighted = FALSE} with \code{init = "average"}.
#' @param search_k Number of nodes to search during the neighbor retrieval. The
#'   larger k, the more the accurate results, but the longer the search takes.
#'   Default is the value used in building the \code{model} is used.
#' @param tmpdir Directory for temporary Annoy index files when
#'   \code{n_threads > 0}. Defaults to \code{\link{tempdir}}.
#'   A saved or loaded model can reuse its existing index file.
#'   On Windows, a model can keep one temporary file per live Annoy index until
#'   you save or unload the model, or R garbage-collects the index.
#' @param n_epochs Non-negative integer number of optimization epochs. Use
#'   zero to return the initial coordinates. The default is one third of the
#'   training count, rounded to the nearest integer with a minimum of two.
#'   If the model
#'   has no epoch count, the default is 100 for up to 10,000 query observations
#'   and 30 for larger queries.
#' @param n_threads Number of threads to use, (except during stochastic gradient
#'   descent). Default is half the number of concurrent threads supported by the
#'   system.
#' @param n_sgd_threads A non-negative integer giving the number of threads for
#'   stochastic gradient descent. Set to \code{"auto"} to use the same value as
#'   \code{n_threads}. With \code{batch = FALSE}, requesting more than one
#'   thread assigns each query to a single worker. Each query has its own
#'   random stream, so results can differ from serial projection.
#' @param grain_size Minimum batch size for multithreading. If the number of
#'   items to process in a thread falls below this number, then no threads will
#'   be used. Used in conjunction with \code{n_threads} and
#'   \code{n_sgd_threads}.
#' @param verbose If \code{TRUE}, log details to the console.
#' @param init how to initialize the transformed coordinates. One of:
#'   \itemize{
#'     \item \code{"weighted"} (The default). Use a weighted average of the
#'     coordinates of the nearest neighbors from the original embedding in
#'     \code{model}, where the weights used are the edge weights from the UMAP
#'     smoothed knn distances. If all weights for a query are zero, use the
#'     unweighted mean of its neighbors. Equivalent to
#'     \code{init_weighted = TRUE}.
#'     \item \code{"average"}. Use the mean average of the coordinates of
#'     the nearest neighbors from the original embedding in \code{model}.
#'     Equivalent to \code{init_weighted = FALSE}.
#'     \item A matrix of user-specified input coordinates, which must have
#'     dimensions the same as \code{(nrow(X), ncol(model$embedding))}.
#'   }
#' An explicitly supplied initialization overrides \code{init_weighted}.
#' @param batch If \code{TRUE}, update coordinates at the end of each epoch.
#'   On the same installation, batch projection is repeatable across thread
#'   counts for fixed neighbors, initialization and random seed. Batch updates
#'   use slightly more memory. You may also have to modify
#'   \code{learning_rate} and increase \code{n_epochs}, so whether this provides
#'   a speed increase over the single-threaded optimization is likely to be
#'   dataset and hardware-dependent. If \code{NULL}, the transform will use the
#'   value provided in the \code{model}, if available. Default: \code{FALSE}.
#' @param learning_rate Initial learning rate used in optimization of the
#'   coordinates. This overrides the value associated with the \code{model}.
#'   This should be left unspecified under most circumstances.
#' @param opt_args A list of optimizer parameters, used when
#'   \code{batch = TRUE}. The default optimization method used is Adam (Kingma
#'   and Ba, 2014). The bounds below apply in single precision.
#'   \itemize{
#'     \item \code{method} The optimization method to use. Either \code{"adam"}
#'     or \code{"sgd"} (stochastic gradient descent). Default: \code{"adam"}.
#'     \item \code{beta1} (Adam only). The weighting parameter for the
#'     exponential moving average of the first moment estimator. Effectively the
#'     momentum parameter. Must be at least zero and less than one.
#'     Higher values can smooth oscillatory updates in poorly-conditioned
#'     situations and may allow for a larger \code{learning_rate} to be
#'     specified, but too high can cause divergence. Default: \code{0.5}.
#'     \item \code{beta2} (Adam only). The weighting parameter for the
#'     exponential moving average of the uncentered second moment estimator.
#'     Must be at least zero and less than one. Controls the degree of
#'     adaptivity in the step-size. Higher values put more weight on previous
#'     time steps. Default: \code{0.9}.
#'     \item \code{eps} (Adam only). A small positive value to prevent
#'     division by zero. It can also affect convergence through its
#'     interaction with \code{beta2}. Higher values reduce the effect of the
#'     step-size adaptivity and bring the behavior closer to stochastic gradient
#'     descent with momentum. Typical values are between 1e-8 and 1e-3. Default:
#'     \code{1e-7}.
#'     \item \code{alpha} The non-negative initial learning rate. Defaults to
#'     \code{learning_rate}.
#'   }
#'   If \code{NULL}, the transform will use the value provided in the
#'   \code{model}, if available.
#' @param epoch_callback A function which will be invoked at the end of every
#'   epoch. Its signature should be:
#'   \code{(epoch, n_epochs, coords, fixed_coords)}, where:
#'   \itemize{
#'     \item \code{epoch} The current epoch number (between \code{1} and
#'     \code{n_epochs}).
#'     \item \code{n_epochs} Number of epochs to use during the optimization of
#'     the embedded coordinates.
#'     \item \code{coords} The embedded coordinates as of the end of the current
#'     epoch, as a matrix with dimensions (N, \code{n_components}).
#'     \item \code{fixed_coords} The originally embedded coordinates from the
#'     \code{model}. These are fixed and do not change. A matrix with dimensions
#'     (Nmodel, \code{n_components}) where \code{Nmodel} is the number of
#'     observations in the original data.
#'   }
#' @param ret_extra A character vector of additional outputs. Unknown or
#'   unavailable names are ignored with a warning. Choose any combination
#'   of the following values.
#'   \itemize{
#'     \item \code{"fgraph"} the high dimensional fuzzy graph (i.e. the fuzzy
#'       simplicial set of the merged local views of the input data). The graph
#'       is returned as a sparse matrix of class \link[Matrix]{dgCMatrix-class}
#'       with dimensions \code{NX} x \code{Nmodel}, where \code{NX} is the number
#'       of items in the data to transform in \code{X}, and \code{NModel} is
#'       the number of items in the data used to build the UMAP \code{model}.
#'       A non-zero entry (i, j) gives the membership strength of the edge
#'       connecting the vertex representing the ith item in \code{X} to the
#'       jth item in the data used to build the \code{model}. Note that the
#'       graph is further sparsified by removing edges with sufficiently low
#'       membership strength that they would not be sampled by the probabilistic
#'       edge sampling employed for optimization and therefore the number of
#'       non-zero elements in the matrix is dependent on \code{n_epochs}. If you
#'       are only interested in the fuzzy input graph (e.g. for clustering),
#'       setting \code{n_epochs = 0} will avoid any further sparsifying.
#'    \item \code{"sigma"} the local bandwidths and offsets, returned as
#'      \code{sigma} and \code{rho}, from the first neighbor block.
#'    \item \code{"localr"} the local radii (\code{sigma + rho}) from that
#'      block.
#'    \item \code{"nn"} a list of query graphs in block order, suitable for
#'      reuse as \code{nn_method}. Each search returns \code{idx} and
#'      \code{dist} matrices with one row per query. Indices refer to rows
#'      of the training data. Supplied sparse graphs retain their format.
#'   }
#' @param seed Integer seed to use to initialize the random number generator
#'   state. For reproducible projection on a given installation, repeat the
#'   same search or supply the same neighbors on each call. An NN-Descent
#'   search can advance R's random number stream, so skipping the search
#'   can change the optimized coordinates even with identical neighbors
#'   and seed. For in-place updates, keep \code{n_sgd_threads} either
#'   serial (zero or one) or parallel (greater than one) across runs.
#'   By default, each call resets R's random number stream with
#'   \code{\link[base]{set.seed}} if the model stores a seed. An integer
#'   supplied here overrides the stored seed. The previous state is not
#'   restored, so random draws after repeated projections can repeat too.
#'   Use \code{seed = FALSE} to draw from the current stream without
#'   resetting it. This is also the default when the model has no seed.
#' @return A matrix of coordinates for \code{X} transformed into the space
#'   of the \code{model}. A non-empty \code{ret_extra} returns a list
#'   containing the embedding and any available requested outputs.
#'   \itemize{
#'     \item \code{embedding} the matrix of optimized coordinates.
#'     \item if \code{ret_extra} contains \code{"fgraph"}, an item of the same
#'     name containing the high-dimensional fuzzy graph as a sparse matrix, of
#'     type \link[Matrix]{dgCMatrix-class}.
#'     \item if \code{ret_extra} contains \code{"sigma"}, returns a vector of
#'     the smooth knn distance normalization terms for each observation as
#'     \code{"sigma"} and a vector \code{"rho"} containing the largest
#'     distance to the locally connected neighbors of each observation.
#'     \item if \code{ret_extra} contains \code{"localr"}, an item of the same
#'     name containing a vector of the estimated local radii, the sum of
#'     \code{"sigma"} and \code{"rho"}.
#'     \item if \code{ret_extra} contains \code{"nn"}, an item of the same name
#'     containing the nearest neighbors of each item in \code{X} (with respect
#'     to the items that created the \code{model}).
#'   }
#' @examples
#'
#' iris_train <- iris[1:100, ]
#' iris_test <- iris[101:150, ]
#'
#' # You must set ret_model = TRUE to return extra data needed
#' iris_train_umap <- umap(iris_train, ret_model = TRUE)
#' iris_test_umap <- umap_transform(iris_test, iris_train_umap)
#' @export
umap_transform <- function(
  X = NULL,
  model = NULL,
  nn_method = NULL,
  init_weighted = TRUE,
  search_k = NULL,
  tmpdir = tempdir(),
  n_epochs = NULL,
  n_threads = NULL,
  n_sgd_threads = 0,
  grain_size = 1,
  verbose = FALSE,
  init = "weighted",
  batch = NULL,
  learning_rate = NULL,
  opt_args = NULL,
  epoch_callback = NULL,
  ret_extra = NULL,
  seed = NULL
) {
  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  n_threads <- resolve_search_threads(n_threads, "n_threads", verbose)
  n_sgd_threads <- resolve_sgd_threads(n_sgd_threads, n_threads)
  nn_method <- normalize_nn_method(nn_method)
  if (is.null(nn_method)) {
    if (is.null(X)) {
      stop('argument "X" is missing, with no default')
    }
    if (is.null(model)) {
      stop('argument "model" is missing, with no default')
    }
    if (!all_nn_indices_are_loaded(model)) {
      stop(
        "cannot use model: NN index is unloaded.",
        " Try reloading with `load_uwot`"
      )
    }
  } else {
    if (!is.null(X)) {
      tsmessage('argument "nn_method" is provided, ignoring argument "X"')
      X <- NULL
    }
  }

  # Handle setting the random number seed internally:
  # 1. If the user specifies seed = FALSE, definitely don't set the seed, even
  # if the model has a seed.
  # 2. If the user specifies seed = integer, then use that seed, even if the
  # model has a seed.
  # 3. If the user does not specify a seed, then use the model seed, if it
  # exists. Otherwise don't set a seed. Also use this code path if the user
  # sets seed = TRUE
  if (is.logical(seed) && !seed) {
    # do nothing
  } else if (is.logical(seed) || is.null(seed)) {
    # handle the seed = TRUE case in this clause too
    if (!is.null(model$seed)) {
      tsmessage("Setting model random seed ", model$seed)
      set.seed(model$seed)
    }
    # otherwise no model seed, so do nothing
  } else {
    tsmessage("Setting random seed ", seed)
    set.seed(seed)
  }

  if (is.null(search_k)) {
    # Older models stored the top-level value before the Annoy override.
    search_k <- annoy_search_k(model$nn_args, model$search_k)
  }

  nn_index <- model$nn_index
  n_neighbors <- model$n_neighbors
  local_connectivity <- model$local_connectivity

  train_embedding <- model$embedding
  if (!is.matrix(train_embedding)) {
    # this should only happen if the user set
    # `n_epochs = 0, init = NULL, ret_model = TRUE`
    stop(
      "Invalid embedding coordinates: should be a matrix, but got ",
      paste0(class(train_embedding), collapse = " ")
    )
  }
  if (any(!is.finite(train_embedding))) {
    stop("Model embedding coordinates must be finite")
  }
  n_train_vertices <- nrow(train_embedding)
  ndim <- ncol(train_embedding)
  row.names(train_embedding) <- NULL
  # uwot model format should be changed so train embedding is stored transposed
  train_embedding <- t(train_embedding)

  method <- model$method
  scale_info <- model$scale_info
  metric <- model$metric
  nblocks <- length(metric)
  pca_models <- model$pca_models

  if (method == "leopold") {
    dens_scale <- model$dens_scale
    aj <- model$ai
    rad_coeff <- model$rad_coeff
  }

  if (is.null(batch)) {
    if (!is.null(model$batch)) {
      batch <- model$batch
    } else {
      batch <- FALSE
    }
  }

  if (is.null(opt_args)) {
    if (!is.null(model$opt_args)) {
      opt_args <- model$opt_args
      if (!is.null(learning_rate)) {
        opt_args$alpha <- NULL
      }
    } else {
      opt_args <- list()
    }
  }

  a <- model$a
  b <- model$b
  if (method %in% c("umap", "leopold")) {
    check_positive_scalar(a, "a")
    check_positive_scalar(b, "b")
  }
  gamma <- model$gamma
  if (is.null(learning_rate)) {
    alpha <- model$alpha
  } else {
    alpha <- learning_rate
  }
  check_nonnegative_scalar(alpha, "learning_rate")
  check_nonnegative_scalar(gamma, "repulsion_strength")
  negative_sample_rate <- model$negative_sample_rate
  check_positive_scalar(negative_sample_rate, "negative_sample_rate")
  bandwidth <- model[["bandwidth"]]
  if (is.null(bandwidth)) {
    bandwidth <- 1
  }
  check_positive_scalar(bandwidth, "bandwidth")
  solver <- model[["bandwidth_solver"]]
  direct <- !is.null(solver) && use_direct_newton(solver)
  approx_pow <- model$approx_pow
  norig_col <- model$norig_col

  rng_type <- model$rng_type
  if (is.null(rng_type)) {
    pcg_rand <- model$pcg_rand
    if (is.null(pcg_rand)) {
      rng_type <- "pcg"
    } else {
      if (pcg_rand) {
        rng_type <- "pcg"
      } else {
        rng_type <- "tausworthe"
      }
    }
  }
  binary_edge_weights <- model$binary_edge_weights
  if (is.null(binary_edge_weights)) {
    binary_edge_weights <- FALSE
  }

  # the number of model vertices
  n_vertices <- NULL
  Xnames <- NULL
  if (!is.null(X)) {
    check_n_neighbors(n_neighbors, n_train_vertices)
    if (
      !(methods::is(X, "data.frame") ||
        methods::is(X, "matrix") ||
        is_sparse_matrix(X))
    ) {
      stop("Unknown input data format")
    }
    if (!is.null(norig_col) && ncol(X) != norig_col) {
      stop("Incorrect dimensions: X must have ", norig_col, " columns")
    }
    columns <- model$numeric_columns
    if (methods::is(X, "data.frame")) {
      is_numeric <- vapply(X, is.numeric, logical(1))
      fitted_names <- names(columns)
      if (is.null(columns)) {
        # Matrix fits use every column. Older models without this field
        # relied on the query to identify the numeric columns.
        columns <- if ("numeric_columns" %in% names(model)) {
          seq_len(ncol(X))
        } else {
          which(is_numeric)
        }
      } else if (
        !is.null(fitted_names) && !identical(names(X)[columns], fitted_names)
      ) {
        columns <- match(fitted_names, names(X))
        if (anyNA(columns)) {
          stop(
            "Missing fitted numeric column: ",
            paste(fitted_names[is.na(columns)], collapse = ", ")
          )
        }
        if (
          anyDuplicated(fitted_names) ||
            anyDuplicated(names(X)) ||
            anyNA(fitted_names) ||
            any(!nzchar(fitted_names))
        ) {
          stop("Reordering data frame columns requires unique column names")
        }
      }
      if (!length(columns)) {
        stop("No numeric columns found")
      }
      if (!all(is_numeric[columns])) {
        stop("Expected numeric data in the fitted numeric columns")
      }
      X <- as.matrix(X[, columns, drop = FALSE])
    } else if (!is.null(columns) && length(columns) < ncol(X)) {
      X <- X[, columns, drop = FALSE]
    }
    n_vertices <- nrow(X)
    if (n_vertices < 1) {
      stop("Not enough rows in X")
    }
    if (!is.null(row.names(X))) {
      Xnames <- row.names(X)
    }
    check_input_values(X)
  } else if (nn_is_precomputed(nn_method)) {
    if (nn_is_single(nn_method)) {
      nn_method <- list(nn_method)
    }
    if (isTRUE(model$num_precomputed_nns > 0)) {
      nblocks <- model$num_precomputed_nns
    } else {
      # An indexed fit accepts a single override (#97) or all metric blocks.
      if (length(nn_method) == 1L) {
        nblocks <- 1L
      }
      n_neighbors <- rep(n_neighbors, nblocks)
    }
    if (length(nn_method) != nblocks) {
      stop(
        "Wrong # pre-computed neighbor data blocks, expected: ",
        nblocks,
        " but got: ",
        length(nn_method)
      )
    }
    if (length(n_neighbors) != nblocks) {
      stop(
        "Wrong # n_neighbor values (one per neighbor block), expected: ",
        nblocks,
        " but got: ",
        length(n_neighbors)
      )
    }
    for (i in seq_len(nblocks)) {
      graph <- nn_method[[i]]

      if (is.list(graph)) {
        check_graph(
          graph,
          expected_rows = n_vertices,
          expected_cols = n_neighbors[[i]],
          n_reference = n_train_vertices,
          block = i
        )
        if (is.null(n_vertices)) {
          n_vertices <- nrow(graph$idx)
        }
        if (is.null(Xnames)) {
          Xnames <- nn_graph_row_names(graph)
        }
      } else if (is_sparse_matrix(graph)) {
        # nn graph should have dims n_train_obs x n_test_obs
        check_sparse_graph(
          graph,
          n_train_vertices,
          n_vertices,
          bipartite = TRUE
        )
        if (ncol(graph) == 0) {
          stop("sparse query graph has no observations")
        }
        if (is.null(n_vertices)) {
          n_vertices <- ncol(graph)
        }
        if (is.null(Xnames)) {
          Xnames <- colnames(graph)
        }
      } else {
        stop("Error: unknown neighbor graph format")
      }
    }
  }

  if (!missing(init) && !is.null(init)) {
    if (is.logical(init)) {
      init_weighted <- init
    } else if (is.character(init)) {
      init <- tolower(init)
      if (init == "average") {
        init_weighted <- FALSE
      } else if (init == "weighted") {
        init_weighted <- TRUE
      } else {
        stop("Unknown option for init: '", init, "'")
      }
    } else if (is.matrix(init)) {
      check_initial_embedding(init, n_vertices, ndim)
      if (is.null(Xnames) && !is.null(row.names(init))) {
        Xnames <- row.names(init)
      }
      init_weighted <- NULL
    } else {
      stop("Invalid input format for 'init'")
    }
  }
  if (is.null(n_vertices)) {
    stop("Failed to read input correctly: invalid input format")
  }

  if (is.null(n_epochs)) {
    n_epochs <- if (is.null(model$n_epochs)) {
      if (n_vertices <= 10000) 100 else 30
    } else {
      max(2, round(model$n_epochs / 3))
    }
  }
  if (!is_integer_scalar(n_epochs) || n_epochs < 0) {
    stop("n_epochs must be a non-negative integer")
  }

  if (verbose) {
    x_is_matrix <- methods::is(X, "matrix")
    tsmessage("Read ", n_vertices, " rows", appendLF = !x_is_matrix)
    if (x_is_matrix) {
      tsmessage(" and found ", ncol(X), " numeric columns", time_stamp = FALSE)
    }
  }

  if (!is.null(X) && !is.null(scale_info)) {
    X <- apply_scaling(X, scale_info = scale_info, verbose = verbose)
  }

  adjusted_local_connectivity <- max(0, local_connectivity - 1.0)

  graph <- NULL
  embedding <- NULL
  localr <- NULL
  sigma <- NULL
  rho <- NULL
  export_nns <- NULL
  extras <- select_extras(
    ret_extra,
    c("nn", "fgraph", "sigma", "localr"),
    "umap_transform()"
  )
  ret_nn <- "nn" %in% extras
  if (ret_nn) {
    export_nns <- list()
  }
  # Older multi-block density models used the radii from the first block.
  need_sigma <- method == "leopold" || any(c("sigma", "localr") %in% extras)
  # Keep search and calibration buffers local to one block. Only requested
  # neighbors and the graph, initialization and radii survive this call.
  query_block <- function(i) {
    tsmessage("Processing block ", i, " of ", nblocks)
    result <- list()
    if (!is.null(X)) {
      ann <- if (nblocks == 1) nn_index else nn_index[[i]]
      subset <- metric[[i]]
      if (is.list(subset)) {
        # A named ndim alone describes an all-feature index in saved models.
        subset <- lsplit_unnamed(subset)$unnamed
        if (length(subset)) subset <- subset[[1]]
      }
      Xsub <- if (length(subset)) X[, subset, drop = FALSE] else X

      pca_res <- pca_models[[as.character(i)]]
      if (!is.null(pca_res)) {
        if (nrow(pca_res$rotation) == ncol(Xsub)) {
          Xsub <- apply_pca(Xsub, pca_res, verbose = verbose)
        } else {
          # Older single-block models selected columns from the PCA scores.
          Xsub <- apply_pca(X, pca_res, verbose = verbose)[,
            subset,
            drop = FALSE
          ]
        }
      }
      width <- nn_index_width(ann)
      if (ncol(Xsub) != width) {
        stop(
          "Incorrect dimensions for block ",
          i,
          ": expected ",
          width,
          " columns after preprocessing, got ",
          ncol(Xsub)
        )
      }
      if (!is.list(ann) || nn_is_annoy(ann)) {
        nn <- annoy_search(
          Xsub,
          k = n_neighbors,
          ann = ann,
          search_k = search_k,
          prep_data = TRUE,
          tmpdir = tmpdir,
          n_threads = n_threads,
          grain_size = grain_size,
          verbose = verbose,
          index_file = if (!is.null(model$mod_dir)) {
            file.path(model$mod_dir, "uwot", paste0("nn", i))
          }
        )
      } else if (startsWith(ann$type, "hnsw")) {
        if (!is_installed("RcppHNSW")) {
          stop("This model requires the RcppHNSW package to be installed.")
        }
        nn <- hnsw_search(
          Xsub,
          k = n_neighbors,
          ann = ann,
          ef = model$nn_args[["ef"]],
          n_threads = n_threads,
          verbose = verbose
        )

        # We use the L2 HNSW index for Euclidean so we need to process the
        # distances
        if (ann$metric == "euclidean") {
          nn$dist <- sqrt(nn$dist)
        }
      } else if (startsWith(ann$type, "nndescent")) {
        if (!is_installed("rnndescent")) {
          stop("This model requires the rnndescent package to be installed.")
        }
        nn <-
          nndescent_search(
            Xsub,
            k = n_neighbors,
            ann = ann,
            nn_args = model$nn_args,
            n_threads = n_threads,
            verbose = verbose
          )
      } else {
        stop("Unknown nn method: ", ann$type)
      }
    } else if (is.list(nn_method)) {
      # otherwise we expect a list of NN graphs
      nn <- nn_method[[i]]
    } else {
      stop(
        "Can't transform new data if X is NULL ",
        "and no sparse distance matrix available"
      )
    }

    if (ret_nn) {
      result$nn <- nn
      result$metric <- if (is.null(X)) {
        "precomputed"
      } else if (is.list(ann)) {
        ann$metric
      } else {
        names(metric)[i]
      }
    }

    osparse <- NULL
    if (is_sparse_matrix(nn)) {
      nn <- Matrix::drop0(nn)
      osparse <- order_sparse(nn)
      nn_idxv <- osparse$i + 1
      nn_distv <- osparse$x
      nn_ptr <- osparse$p
      n_nbrs <- diff(nn_ptr)
      if (any(n_nbrs < 1)) {
        stop("All observations need at least one neighbor")
      }
    } else {
      # The native routines read the transposed matrices in column order.
      nn <- nn_graph_t(nn)
      n_nbrs <- nrow(nn$idx)
      nn_ptr <- n_nbrs
      nn_distv <- nn$dist
      nn_idxv <- nn$idx
    }

    first_sigma <- need_sigma && i == 1L
    sknn_res <- smooth_knn(
      nn_dist = nn_distv,
      nn_ptr = nn_ptr,
      skip_first = TRUE,
      target = log2(n_nbrs) * bandwidth,
      local_connectivity = adjusted_local_connectivity,
      n_threads = n_threads,
      grain_size = grain_size,
      verbose = verbose,
      ret_sigma = first_sigma,
      direct = direct
    )
    if (first_sigma) {
      result$sigma <- sknn_res$sigma
      result$rho <- sknn_res$rho
    }

    graph_blockv <- sknn_res$matrix
    result$graph <- if (!is.null(osparse)) {
      Matrix::sparseMatrix(
        j = osparse$i,
        p = osparse$p,
        x = graph_blockv,
        dims = rev(osparse$dims),
        index1 = FALSE
      )
    } else {
      nn_to_sparse(
        nn_idxv,
        n_vertices,
        graph_blockv,
        self_nbr = FALSE,
        max_nbr_id = n_train_vertices,
        by_row = FALSE
      )
    }

    if (is.logical(init_weighted)) {
      result$embedding <-
        init_new_embedding(
          train_embedding = train_embedding,
          nn_idx = nn_idxv,
          nn_ptr = nn_ptr,
          n_test_vertices = n_vertices,
          graph = graph_blockv,
          weighted = init_weighted,
          n_threads = n_threads,
          grain_size = grain_size,
          verbose = verbose
        )
    }
    result
  }

  for (i in seq_len(nblocks)) {
    block <- query_block(i)
    if (ret_nn) {
      export_nns[[i]] <- block$nn
      names(export_nns)[[i]] <- block$metric
    }
    if (!is.null(block$sigma)) {
      sigma <- block$sigma
      rho <- block$rho
      # Adjusting local connectivity can underestimate the training radius.
      localr <- sigma + rho
    }
    if (is.logical(init_weighted)) {
      if (is.null(embedding)) {
        embedding <- block$embedding
      } else {
        embedding <- embedding + block$embedding
      }
    }

    if (is.null(graph)) {
      graph <- block$graph
    } else {
      graph <- set_intersect(
        graph,
        block$graph,
        weight = 0.5,
        reset_connectivity = FALSE
      )
    }
    block <- NULL
  }

  if (is.logical(init_weighted)) {
    if (nblocks > 1) {
      embedding <- embedding / nblocks
    }
    check_initial_embedding(embedding, ndim, n_vertices)
  } else {
    tsmessage("Initializing from user-supplied matrix")
    embedding <- t(init)
  }

  if (binary_edge_weights) {
    tsmessage("Using binary edge weights")
    graph@x <- rep(1, length(graph@x))
  }

  if (batch) {
    # This is the same arrangement as Python UMAP
    graph <- Matrix::t(graph)
  }

  if (n_epochs > 0) {
    graph@x[graph@x < max(graph@x) / n_epochs] <- 0
    graph <- Matrix::drop0(graph)

    # Edges are (i->j) where i (head) is from the new data and j (tail) is
    # in the model data
    # Unlike embedding of initial data, the edge list is therefore NOT symmetric
    # i.e. the presence of (i->j) does NOT mean (j->i) is also present because
    # i and j now come from different data
    if (batch) {
      # Column pointers identify the query for each batch of edges.
      positive_head <- integer()
      # unordered indices of the model nodes (some may not have any incoming
      # edges), these coordinates will NOT update during the optimization
      positive_tail <- graph@i
    } else {
      # unordered indices of the new data nodes. Coordinates are updated
      # during optimization
      positive_head <- graph@i
      # ordered indices of the model nodes (some may not have any incoming edges)
      # these coordinates will NOT update during the optimization
      positive_tail <- edge_columns(graph)
    }

    n_head_vertices <- ncol(embedding)
    n_tail_vertices <- n_train_vertices

    # Column pointers group edges by query in batch mode and by training
    # observation in the in-place optimizer.
    positive_ptr <- graph@p

    epochs_per_sample <- make_epochs_per_sample(graph@x, n_epochs)

    tsmessage(
      "Commencing optimization for ",
      n_epochs,
      " epochs, with ",
      length(positive_tail),
      " positive edges",
      pluralize("thread", n_sgd_threads, " using")
    )

    method <- tolower(method)
    if (method == "leopold") {
      # Use the linear model 2 log ai = -m log(localr) + c
      ai <- if (rad_coeff[2] == 0) {
        rep(exp(0.5 * rad_coeff[1]), length(localr))
      } else {
        exp(0.5 * ((-log(localr) * rad_coeff[2]) + rad_coeff[1]))
      }
      # Prevent too-small/large aj
      min_ai <- min(sqrt(a * 10^(-2 * dens_scale)), 0.1)
      ai[ai < min_ai] <- min_ai
      max_ai <- sqrt(a * 10^(2 * dens_scale))
      ai[ai > max_ai] <- max_ai
      method <- "leopold2"
    }

    method_args <- switch(
      method,
      umap = list(a = a, b = b, gamma = gamma, approx_pow = approx_pow),
      tumap = list(gamma = gamma),
      leopold2 = list(ai = ai, aj = aj, b = b, ndim = ndim, gamma = gamma),
      list()
    )

    full_opt_args <- get_opt_args(opt_args, alpha)

    embedding <- optimize_layout_r(
      head_embedding = embedding,
      tail_embedding = train_embedding,
      positive_head = positive_head,
      positive_tail = positive_tail,
      positive_ptr = positive_ptr,
      n_epochs = n_epochs,
      n_head_vertices = n_head_vertices,
      n_tail_vertices = n_tail_vertices,
      epochs_per_sample = epochs_per_sample,
      method = tolower(method),
      method_args = method_args,
      initial_alpha = alpha / 4.0,
      opt_args = full_opt_args,
      negative_sample_rate = negative_sample_rate,
      rng_type = rng_type,
      batch = batch,
      n_threads = n_sgd_threads,
      grain_size = grain_size,
      move_other = FALSE,
      verbose = verbose,
      epoch_callback = epoch_callback
    )
  }
  embedding <- t(embedding)
  tsmessage("Finished")
  if (!is.null(Xnames)) {
    row.names(embedding) <- Xnames
  }
  if (length(ret_extra) > 0) {
    res <- list(embedding = embedding)
    for (name in extras) {
      if (name == "fgraph") {
        if (batch) {
          # #129: we transposed graph in the batch=TRUE case (#118) but need to
          # transpose back for export
          graph <- Matrix::t(graph)
        }
        res$fgraph <- graph
      }
      if (name == "sigma") {
        res$sigma <- sigma
        res$rho <- rho
      }
      if (name == "localr" && !is.null(localr)) {
        res$localr <- localr
      }
      if (name == "nn") {
        res$nn <- if (is.null(X)) {
          export_nns
        } else {
          export_neighbors(export_nns, Xnames)
        }
      }
    }
  } else {
    res <- embedding
  }

  res
}

init_new_embedding <-
  function(
    train_embedding,
    nn_idx,
    n_test_vertices,
    graph,
    weighted = TRUE,
    n_threads = NULL,
    grain_size = 1,
    verbose = FALSE,
    nn_ptr = length(nn_idx) / n_test_vertices
  ) {
    if (is.null(n_threads)) {
      n_threads <- default_num_threads()
    }
    avtype <- ifelse(weighted, "weighted ", "")
    tsmessage(
      "Initializing by ",
      avtype,
      "average of neighbor coordinates",
      pluralize("thread", n_threads, " using")
    )
    nn_weights <- NULL
    if (weighted) {
      nn_weights <- graph
    }
    init_transform_parallel(
      train_embedding = train_embedding,
      nn_index = nn_idx,
      nn_ptr = nn_ptr,
      n_test_vertices = n_test_vertices,
      nn_weights = nn_weights,
      n_threads = n_threads,
      grain_size = grain_size
    )
  }
