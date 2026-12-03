# Function that does all the real work
uwot <- function(
  X,
  n_neighbors = 15,
  n_components = 2,
  metric = "euclidean",
  n_epochs = NULL,
  alpha = 1,
  scale = FALSE,
  init = "spectral",
  init_sdev = NULL,
  spread = 1,
  min_dist = 0.01,
  set_op_mix_ratio = 1.0,
  local_connectivity = 1.0,
  bandwidth = 1.0,
  gamma = 1.0,
  negative_sample_rate = 5.0,
  a = NULL,
  b = NULL,
  nn_method = NULL,
  n_trees = 50,
  search_k = 2 * n_neighbors * n_trees,
  method = "umap",
  perplexity = 50,
  approx_pow = FALSE,
  y = NULL,
  target_n_neighbors = n_neighbors,
  target_metric = "euclidean",
  target_weight = 0.5,
  n_threads = NULL,
  n_build_threads = NULL,
  n_sgd_threads = 0,
  grain_size = 1,
  kernel = "gauss",
  ret_model = FALSE,
  ret_nn = FALSE,
  ret_fgraph = FALSE,
  ret_sigma = FALSE,
  ret_localr = FALSE,
  pca = NULL,
  pca_center = TRUE,
  pca_method = NULL,
  pcg_rand = TRUE,
  fast_sgd = FALSE,
  batch = FALSE,
  opt_args = NULL,
  tmpdir = tempdir(),
  verbose = getOption("verbose", TRUE),
  epoch_callback = NULL,
  binary_edge_weights = FALSE,
  dens_scale = NULL,
  is_similarity_graph = FALSE,
  seed = NULL,
  nn_args = list(),
  sparse_X_is_distance_matrix = TRUE,
  rng_type = "pcg"
) {
  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  method <- match.arg(tolower(method), c("umap", "tumap", "largevis"))
  nn_method <- normalize_nn_method(nn_method)
  if (method == "umap") {
    if (is.null(a) || is.null(b)) {
      ab_res <- find_ab_params(spread = spread, min_dist = min_dist)
      a <- ab_res[1]
      b <- ab_res[2]
      tsmessage(
        "UMAP embedding parameters a = ",
        formatC(a),
        " b = ",
        formatC(b)
      )
    } else {
      # set min_dist and spread to NULL so if ret_model = TRUE, their default
      # values are not mistaken for having been used for anything
      min_dist <- NULL
      spread <- NULL
    }
  }

  check_negative_sample_rate(negative_sample_rate)

  if (n_neighbors < 2) {
    stop("n_neighbors must be >= 2")
  }

  if (set_op_mix_ratio < 0.0 || set_op_mix_ratio > 1.0) {
    stop("set_op_mix_ratio must be between 0.0 and 1.0")
  }

  if (local_connectivity < 1.0) {
    stop("local_connectivity cannot be < 1.0")
  }

  if (!is.null(y) && is.numeric(y) && any(is.na(y))) {
    stop("numeric y cannot contain NA")
  }

  if (!is.numeric(n_components) || n_components < 1) {
    stop("'n_components' must be a positive integer")
  }

  if (!is.null(pca)) {
    if (!is.numeric(pca) || pca < 1) {
      stop("'pca' must be a positive integer")
    }
    if (pca < n_components) {
      stop("'pca' must be >= n_components")
    }
    if (pca > min(nrow(X), ncol(X))) {
      tsmessage(
        "pca = ",
        pca,
        " is greater than the number of rows or columns in X, ",
        "ignoring pca"
      )
      pca <- NULL
    }
  }
  if (is.null(pca_method)) {
    pca_method <- "auto"
  }
  pca_method <-
    match.arg(
      pca_method,
      choices = c("irlba", "svdr", "bigstatsr", "svd", "auto")
    )

  if (fast_sgd) {
    n_sgd_threads <- "auto"
    pcg_rand <- FALSE
    approx_pow <- TRUE
  }

  if (n_threads < 0) {
    stop("n_threads cannot be < 0")
  }
  if (n_threads %% 1 != 0) {
    n_threads <- round(n_threads)
    tsmessage("Non-integer 'n_threads' provided. Setting to ", n_threads)
  }
  n_threads <- as.integer(n_threads)
  if (is.null(n_build_threads)) {
    n_build_threads <- n_threads
  }
  if (n_build_threads < 0) {
    stop("n_build_threads cannot be < 0")
  }
  if (n_build_threads %% 1 != 0) {
    n_build_threads <- round(n_build_threads)
    tsmessage(
      "Non-integer 'n_build_threads' provided. Setting to ",
      n_build_threads
    )
  }
  n_build_threads <- as.integer(n_build_threads)
  if (n_sgd_threads == "auto") {
    n_sgd_threads <- n_threads
  }
  if (n_sgd_threads < 0) {
    stop("n_sgd_threads cannot be < 0")
  }
  if (n_sgd_threads %% 1 != 0) {
    n_sgd_threads <- round(n_sgd_threads)
    tsmessage(
      "Non-integer 'n_sgd_threads' provided. Setting to ",
      n_sgd_threads
    )
  }
  if (!is.null(dens_scale) && approx_pow) {
    warning("approx_pow parameter is ignored when using dens_scale")
    approx_pow <- FALSE
  }
  # 110: for more consistent reproducibility set a user-supplied seed
  if (!is.null(seed)) {
    tsmessage("Setting random seed ", seed)
    set.seed(seed)
  }

  if (is.null(rng_type)) {
    rng_type <- ifelse(pcg_rand, "pcg", "tausworthe")
  }
  rng_type <- match.arg(rng_type, c("pcg", "tausworthe", "deterministic"))

  if (is.character(nn_method) && nn_method == "hnsw") {
    if (!is_installed("RcppHNSW")) {
      stop("RcppHNSW is required for nn_method = 'hnsw', please install it")
    }
    if (!is_ok_hnsw_metric(metric)) {
      stop(
        "bad metric: hnsw only supports 'euclidean', 'cosine' or ",
        "'correlation' metrics"
      )
    }
    if (!is_ok_hnsw_metric(target_metric)) {
      stop(
        "bad target_metric: hnsw only supports 'euclidean', 'cosine' or ",
        "'correlation' metrics"
      )
    }
  }

  if (is.character(nn_method) && nn_method == "nndescent") {
    if (!is_installed("rnndescent")) {
      stop(
        "rnndescent is required for nn_method = 'nndescent',",
        " please install it"
      )
    }
  }

  ret_extra <- ret_model || ret_nn || ret_fgraph || ret_sigma || ret_localr

  # Store categorical columns to be used to generate the graph
  Xcat <- NULL
  # number of original columns in data frame (or matrix)
  # will be used only if using df or matrix and ret_model = TRUE
  norig_col <- NULL
  numeric_columns <- NULL
  # row names for the input data, which we will apply to the embedding if
  # needed
  Xnames <- NULL
  num_precomputed_nns <- 0
  if (is.null(X)) {
    if (!nn_is_precomputed(nn_method)) {
      stop("If X is NULL, must provide NN data in nn_method")
    }
    if (is.character(init) && tolower(init) %in% c("spca", "pca")) {
      stop("init = 'pca' and 'spca' can't be used with X = NULL")
    }
    if (length(nn_method) == 0) {
      stop("Incorrect format for precalculated neighbor data")
    }
    n_vertices <- x2nv(nn_method)
    stopifnot(n_vertices > 0)
    num_precomputed_nns <- check_graph_list(
      nn_method,
      n_vertices,
      bipartite = FALSE
    )
    Xnames <- nn_graph_row_names_list(nn_method)
  } else if (inherits(X, "dist")) {
    if (ret_model) {
      stop("Can only create models with dense matrix or data frame input")
    }
    checkna(X)
    n_vertices <- attr(X, "Size")
    tsmessage("Read ", n_vertices, " rows")
    Xnames <- labels(X)
  } else if (is_sparse_matrix(X) && sparse_X_is_distance_matrix) {
    if (ret_model) {
      stop("Can only create models with dense matrix or data frame input")
    }
    checkna(X)
    n_vertices <- nrow(X)
    if (ncol(X) != n_vertices) {
      stop("Sparse matrices are only supported as distance matrices")
    }
    tsmessage("Read ", n_vertices, " rows of sparse distance matrix")
    Xnames <- row.names(X)
  } else {
    cat_ids <- NULL
    norig_col <- ncol(X)
    if (
      methods::is(X, "data.frame") ||
        methods::is(X, "matrix") ||
        is_sparse_matrix(X)
    ) {
      cat_res <- find_categoricals(metric)
      metric <- cat_res$metrics
      cat_ids <- cat_res$categoricals
      # Convert categorical columns to factors if they aren't already
      if (!is.null(cat_ids)) {
        X[, cat_ids] <- sapply(
          X[, cat_ids, drop = FALSE],
          factor,
          simplify = methods::is(X, "matrix")
        )
        Xcat <- X[, cat_ids, drop = FALSE]
      }

      if (methods::is(X, "data.frame")) {
        numeric_columns <- which(vapply(X, is.numeric, logical(1)))
        if (length(numeric_columns) == 0) {
          stop("No numeric columns found")
        }
        tsmessage("Converting dataframe to numerical matrix")
        if (length(numeric_columns) != ncol(X)) {
          X <- X[, numeric_columns, drop = FALSE]
        }
        X <- as.matrix(X)
      }
      if (n_components > ncol(X)) {
        warning(
          "n_components ",
          "> number of columns in input data: ",
          n_components,
          " > ",
          ncol(X),
          ", this may give poor or unexpected results"
        )
      }
    } else {
      stop("Unknown input data format")
    }
    checkna(X)
    n_vertices <- nrow(X)
    tsmessage(
      "Read ",
      n_vertices,
      " rows and found ",
      ncol(X),
      " numeric columns",
      appendLF = is.null(cat_ids)
    )
    if (length(cat_ids) > 0) {
      tsmessage(
        " and ",
        pluralize("categorical column", length(cat_ids)),
        time_stamp = FALSE
      )
    }
    Xnames <- row.names(X)
    X <- remove_scaling_attrs(X)
    n_numeric_cols <- ncol(X)
    numeric_names <- colnames(X)
    X <- scale_input(
      X,
      scale_type = scale,
      ret_model = ret_model,
      verbose = verbose
    )
    if (is.list(metric) && ncol(X) < n_numeric_cols) {
      kept <- attr(X, "scaled:nzvcols")
      positions <- match(seq_len(n_numeric_cols), kept, nomatch = 0L)
      names(positions) <- numeric_names
      metric <- lapply(metric, remap_scaled_block, positions = positions)
    }
  }

  # Graphs supplied alongside X must agree with its observation count.
  if (!is.null(X) && (is.list(nn_method) || is_sparse_matrix(nn_method))) {
    num_precomputed_nns <- check_graph_list(
      nn_method,
      n_vertices,
      bipartite = FALSE
    )
    if (is.null(Xnames)) {
      Xnames <- nn_graph_row_names_list(nn_method)
    }
  }

  if (method == "largevis" && kernel == "knn") {
    n_neighbors <- perplexity
  }

  if (num_precomputed_nns == 0 && max(n_neighbors) > n_vertices) {
    if (method == "largevis") {
      # LargeVis normally derives the neighbor count from perplexity.
      tsmessage("Setting n_neighbors to ", n_vertices)
      n_neighbors <- n_vertices
    } else {
      stop("n_neighbors must be smaller than the dataset size")
    }
  }

  if (!is.list(metric)) {
    metrics <- list(c())
    names(metrics) <- metric
  } else {
    metrics <- metric
  }

  # For typical case of numeric matrix X and not using binary metric, save
  # PCA results here in case initialization uses PCA too
  scale_info <- if (ret_model && !is.null(X)) attr_to_scale_info(X)
  pca_models <- NULL
  pca_shortcut <- FALSE
  if (
    !is.null(pca) &&
      is.character(metric) &&
      length(metric) == 1 &&
      !is_binary_metric(tolower(metric)) &&
      is.matrix(X) &&
      ncol(X) > pca
  ) {
    tsmessage("Reducing X column dimension to ", pca, " via PCA")
    pca_res <- pca_init(
      X,
      ndim = pca,
      center = pca_center,
      pca_method = pca_method,
      ret_extra = ret_model,
      verbose = verbose
    )
    if (ret_model) {
      X <- pca_res$scores
      pca_models[["1"]] <- pca_res[c("center", "rotation")]
      pca_res <- NULL
    } else {
      X <- pca_res
    }
    pca_shortcut <- TRUE
  }

  if (is_similarity_graph) {
    d2sr <-
      list(
        V = nn_method,
        nns = NULL,
        pca_models = NULL,
        sigma = NULL,
        rho = NULL
      )
    need_sigma <- FALSE
  } else {
    need_sigma <- ret_sigma || ret_localr || !is.null(dens_scale)
    d2sr <- data2set(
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
      need_sigma,
      n_threads,
      n_build_threads,
      grain_size,
      ret_model,
      pca = pca,
      pca_center = pca_center,
      pca_method = pca_method,
      n_vertices = n_vertices,
      nn_args = nn_args,
      tmpdir = tmpdir,
      sparse_is_distance = sparse_X_is_distance_matrix,
      verbose = verbose
    )
  }
  V <- d2sr$V
  nns <- d2sr$nns
  if (is.null(pca_models)) {
    pca_models <- d2sr$pca_models
  }

  # Calculate approximate local radii
  sigma <- NULL
  rho <- NULL
  localr <- NULL
  dint <- NULL
  if (need_sigma) {
    sigma <- d2sr$sigma
    rho <- d2sr$rho
    dint <- d2sr$dint
  }
  if (!is.null(dens_scale) || ret_localr) {
    localr <- sigma + rho
  }

  if (!is.null(y)) {
    if ((is.atomic(y) || is.data.frame(y)) && NROW(y) != n_vertices) {
      stop("target data must have one row per training observation")
    }
    target_nn_method <- if (is.character(nn_method)) nn_method else NULL
    tsmessage("Processing y data")

    if (!is.list(target_metric)) {
      target_metrics <- list(c())
      names(target_metrics) <- target_metric
    } else {
      target_metrics <- target_metric
    }

    ycat <- NULL
    ycat_ids <- NULL
    if (methods::is(y, "data.frame")) {
      ycat_res <- find_categoricals(target_metrics)
      target_metrics <- ycat_res$metrics
      ycat_ids <- ycat_res$categoricals
      if (!is.null(ycat_ids)) {
        ycat <- y[, ycat_ids, drop = FALSE]
      } else {
        ycindexes <- which(vapply(y, is.factor, logical(1)))
        if (length(ycindexes) > 0) {
          ycat <- (y[, ycindexes, drop = FALSE])
        }
      }

      yindexes <- which(vapply(y, is.numeric, logical(1)))

      if (length(yindexes) > 0) {
        y <- as.matrix(y[, yindexes, drop = FALSE])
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
      yd2sr <- data2set(
        y,
        ycat,
        target_n_neighbors,
        target_metrics,
        target_nn_method,
        n_trees,
        search_k,
        method,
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
        verbose = verbose
      )

      tsmessage(
        "Intersecting X and Y sets with target weight = ",
        formatC(target_weight)
      )
      # behavior for supervised UMAP: do reset local connectivity
      # don't reset metric (same as Python UMAP as of 0.5.3)
      V <- set_intersect(V, yd2sr$V, target_weight, reset_connectivity = TRUE)
      yd2sr$V <- NULL
      yd2sr$nns <- NULL
    } else if (!is.null(ycat)) {
      V <- categorical_intersection_df(
        ycat,
        V,
        weight = target_weight,
        verbose = verbose
      )
    }
  }

  if (!(ret_model || ret_nn)) {
    nns <- NULL
    gc(full = FALSE)
  }

  if (methods::is(init, "matrix")) {
    if (nrow(init) != n_vertices || ncol(init) != n_components) {
      stop(
        "init matrix does not match necessary configuration for X: ",
        "should
           have dimensions (",
        n_vertices,
        ", ",
        n_components,
        ")"
      )
    }
    tsmessage("Initializing from user-supplied matrix")
    embedding <- scale_coords(init, init_sdev, verbose = verbose)
  } else if (!(methods::is(init, "character") && length(init) == 1)) {
    if (is.null(init) && !is.null(n_epochs) && n_epochs == 0) {
      embedding <- NULL
      if (!ret_extra) {
        warning(
          "Neither high-dimensional nor low-dimensional data will be ",
          "returned with this combination of settings"
        )
      }
      if (ret_model) {
        warning(
          "Returning a model but it will not be valid for transforming ",
          "new data"
        )
      }
    } else {
      stop(
        "init should be either a matrix or string describing the ",
        "initialization method"
      )
    }
  } else {
    init <- match.arg(
      tolower(init),
      c(
        "spectral",
        "random",
        "lvrandom",
        "normlaplacian",
        "laplacian",
        "spca",
        "pca",
        "inormlaplacian",
        "ispectral",
        "agspectral",
        "irlba_spectral",
        "irlba_laplacian",
        "pacpca"
      )
    )

    if (init_is_spectral(init) && init != "agspectral") {
      connected <- connected_components(V)
      if (connected$n_components > 1) {
        tsmessage(
          "Found ",
          connected$n_components,
          " connected components, ",
          appendLF = FALSE
        )
        if (is.null(X)) {
          tsmessage("falling back to random initialization", time_stamp = FALSE)
          init <- "random"
        } else {
          tsmessage(
            "falling back to 'spca' initialization with init_sdev = 1",
            time_stamp = FALSE
          )
          init <- "spca"
          init_sdev <- 1
        }
      }
    }

    # Don't repeat PCA initialization if we've already done it once
    if (
      pca_shortcut &&
        init %in% c("spca", "pca", "pacpca") &&
        pca >= n_components
    ) {
      embedding <- X[, seq_len(n_components), drop = FALSE]
      switch(
        init,
        spca = tsmessage("Initializing from scaled PCA"),
        pca = tsmessage("Initializing from PCA"),
        pacpca = tsmessage("Initializing from PaCMAP-style PCA"),
        stop("Unknown init method '", init, "'")
      )
    } else {
      embedding <- switch(
        init,
        spectral = spectral_init(V, ndim = n_components, verbose = verbose),
        random = rand_init(n_vertices, n_components, verbose = verbose),
        lvrandom = rand_init_lv(n_vertices, n_components, verbose = verbose),
        normlaplacian = normalized_laplacian_init(
          V,
          ndim = n_components,
          verbose = verbose
        ),
        laplacian = laplacian_eigenmap(
          V,
          ndim = n_components,
          verbose = verbose
        ),
        # we handle scaling pca below
        spca = pca_init(
          X,
          ndim = n_components,
          pca_method = pca_method,
          verbose = verbose
        ),
        pca = pca_init(
          X,
          ndim = n_components,
          pca_method = pca_method,
          verbose = verbose
        ),
        pacpca = pca_init(
          X,
          ndim = n_components,
          pca_method = pca_method,
          verbose = verbose
        ),
        ispectral = irlba_spectral_init(
          V,
          ndim = n_components,
          verbose = verbose
        ),
        inormlaplacian = irlba_normalized_laplacian_init(
          V,
          ndim = n_components,
          verbose = verbose
        ),
        agspectral = agspectral_init(
          V,
          n_neg_nbrs = negative_sample_rate,
          ndim = n_components,
          verbose = verbose
        ),
        irlba_spectral = spectral_init(
          V,
          ndim = n_components,
          verbose = verbose,
          force_irlba = TRUE
        ),
        irlba_laplacian = laplacian_eigenmap(
          V,
          ndim = n_components,
          verbose = verbose,
          force_irlba = TRUE
        ),
        stop("Unknown initialization method: '", init, "'")
      )
    }
    if (init == "pacpca") {
      embedding <- 0.01 * embedding
    }
    if (!is.null(init_sdev) || init == "spca") {
      if (is.null(init_sdev)) {
        init_sdev <- 1e-4
      }
      embedding <- scale_coords(embedding, init_sdev, verbose = verbose)
    }
  }
  if (any(is.na(embedding))) {
    stop("Initial data contains NA values: is n_components too high?")
  }

  if (is.null(n_epochs) || n_epochs < 0) {
    if (method == "largevis") {
      n_epochs <- lvish_epochs(n_vertices, V)
    } else {
      if (n_vertices <= 10000) {
        n_epochs <- 500
      } else {
        n_epochs <- 200
      }
    }
  }

  full_opt_args <- get_opt_args(opt_args, alpha)

  if (binary_edge_weights) {
    V@x <- rep(1, length(V@x))
  }

  if (n_epochs > 0) {
    if (any(apply(embedding, 2, stats::sd) > 10.0)) {
      warning(
        "Initial embedding standard deviation > 10.0, this can lead to ",
        "poor optimization"
      )
    }

    # remove edges which can't be sampled due to n_epochs
    V@x[V@x < max(V@x) / n_epochs] <- 0
    V <- Matrix::drop0(V)

    # Create the (0-indexed) indices of the head and tail of each directed edge
    # in V. Graph is symmetric, so both (i->j) and (j->i) are present
    if (batch) {
      V <- Matrix::t(V)
      # head is ordered in non-decreasing order of node index
      positive_head <- edge_columns(V)
      # tail is unordered
      positive_tail <- V@i
    } else {
      # Use the Python UMAP ordering
      # head is unordered
      positive_head <- V@i
      # tail is ordered in non-decreasing order of node index
      positive_tail <- edge_columns(V)
    }
    # start/end pointers into the ordered vector
    positive_ptr <- V@p
    epochs_per_sample <- make_epochs_per_sample(V@x, n_epochs)

    tsmessage(
      "Commencing optimization for ",
      n_epochs,
      " epochs, with ",
      length(positive_head),
      " positive edges",
      pluralize("thread", n_sgd_threads, " using")
    )

    ai <- NULL
    if (!is.null(dens_scale)) {
      ai <- scale_radii(localr, dens_scale, a)
      method <- "leopold"
      if (ret_model) {
        # store the linear transform from localr to ai for transforming new data
        lai2 <- 2 * log(range(ai))
        if (lai2[1] == lai2[2]) {
          rad_coeff <- c(log(a), 0)
        } else {
          llr <- -log(rev(range(localr)))
          rad_coeff <- stats::lm(lai2 ~ llr)$coefficients
        }
      }
    }

    method <- tolower(method)
    method_args <- switch(
      method,
      umap = list(a = a, b = b, gamma = gamma, approx_pow = approx_pow),
      tumap = list(gamma = gamma),
      largevis = list(gamma = gamma),
      leopold = list(ai = ai, b = b, ndim = n_components, gamma = gamma),
      stop("Unknown dimensionality reduction method '", method, "'")
    )
    tsmessage("Using rng type: ", rng_type)

    embedding <- t(embedding)
    embedding <- optimize_layout_r(
      head_embedding = embedding,
      tail_embedding = NULL,
      positive_head = positive_head,
      positive_tail = positive_tail,
      positive_ptr = positive_ptr,
      n_epochs = n_epochs,
      n_head_vertices = n_vertices,
      n_tail_vertices = n_vertices,
      epochs_per_sample = epochs_per_sample,
      method = method,
      method_args = method_args,
      initial_alpha = alpha,
      opt_args = full_opt_args,
      negative_sample_rate = negative_sample_rate,
      rng_type = rng_type,
      batch = batch,
      n_threads = n_sgd_threads,
      grain_size = grain_size,
      move_other = TRUE,
      epoch_callback = epoch_callback,
      verbose = verbose
    )
    embedding <- t(embedding)

    gc(full = FALSE)
    # Center the points before returning
    embedding <- scale(embedding, center = TRUE, scale = FALSE)

    if (
      is.null(row.names(embedding)) &&
        !is.null(Xnames) &&
        length(Xnames) == nrow(embedding)
    ) {
      row.names(embedding) <- Xnames
    }
    tsmessage("Optimization finished")
  }

  if (ret_extra) {
    nblocks <- length(nns)
    res <- list(embedding = embedding)
    if (ret_model) {
      res <- append(
        res,
        list(
          scale_info = scale_info,
          bandwidth = bandwidth,
          rng_type = rng_type,
          search_k = annoy_search_k(nn_args, search_k),
          local_connectivity = local_connectivity,
          n_epochs = n_epochs,
          alpha = alpha,
          negative_sample_rate = negative_sample_rate,
          method = method,
          a = a,
          b = b,
          gamma = gamma,
          approx_pow = approx_pow,
          metric = metrics,
          norig_col = norig_col,
          numeric_columns = numeric_columns,
          pcg_rand = pcg_rand,
          batch = batch,
          opt_args = full_opt_args,
          num_precomputed_nns = num_precomputed_nns,
          # #95: min_dist and spread are exported for documentation purposes only
          min_dist = min_dist,
          spread = spread,
          binary_edge_weights = binary_edge_weights,
          seed = seed,
          nn_method = nn_method,
          nn_args = nn_args,
          uwot_version = as.character(getNamespaceVersion("uwot"))
        )
      )
      if (nn_is_precomputed(nn_method)) {
        res$n_neighbors <- nn_graph_nbrs_list(nn_method)
      } else {
        res$n_neighbors <- n_neighbors
      }
      if (method == "leopold") {
        res$dens_scale <- dens_scale
        res$ai <- ai
        res$rad_coeff <- rad_coeff
      }
      if (nblocks > 1) {
        if (!nn_is_precomputed(nn_method)) {
          res$nn_index <- list()
          for (i in 1:nblocks) {
            res$nn_index[[i]] <- nns[[i]]$index
          }
        }
      } else {
        if (is.list(nns[[1]]) && !is.null(nns[[1]]$index)) {
          res$nn_index <- nns[[1]]$index
          if (is.null(res$metric[[1]])) {
            # 31: Metric usually lists column indices or names, NULL means use all
            # of them, but for loading the NN index we need the number of
            # columns explicitly (we don't have access to the column dimension of
            # the input data at load time)
            if (res$nn_index$type %in% c("annoyv2", "hnswv1", "nndescentv1")) {
              res$metric[[1]] <- list(ndim = res$nn_index$ndim)
            } else {
              # To be sure of the dimensionality, fetch the first item from the
              # index and see how many elements are in the returned vector.
              if (!is.null(X)) {
                rcppannoy <- get_rcppannoy(res$nn_index)
                res$metric[[1]] <- list(
                  ndim = length(rcppannoy$getItemsVector(0))
                )
              } else {
                res$metric[[1]] <- list()
              }
            }
          }
        } else {
          if (nn_is_precomputed(nn_method)) {
            tsmessage(
              "Note: model requested with precomputed neighbors. ",
              "For transforming new data, distance data must be ",
              "provided separately"
            )
          }
        }
      }
      if (!is.null(pca_models)) {
        res$pca_models <- pca_models
      }
    }
    if (ret_nn) {
      res$nn <- list()
      for (i in 1:nblocks) {
        if (is.list(nns[[i]])) {
          res$nn[[i]] <- list(idx = nns[[i]]$idx, dist = nns[[i]]$dist)
          if (!is.null(Xnames) && nrow(res$nn[[i]]$idx) == length(Xnames)) {
            row.names(res$nn[[i]]$idx) <- Xnames
            row.names(res$nn[[i]]$dist) <- Xnames
          }
        } else if (is_sparse_matrix(nns[[i]])) {
          res$nn[[i]] <- nns[[i]]
          if (!is.null(Xnames) && nrow(res$nn[[i]]) == length(Xnames)) {
            row.names(res$nn[[i]]) <- Xnames
            colnames(res$nn[[i]]) <- Xnames
          }
        }
      }
      names(res$nn) <- names(nns)
    }
    if (ret_fgraph) {
      if (method == "largevis") {
        res$P <- V
      } else {
        res$fgraph <- V
      }
    }
    if (ret_sigma) {
      res$sigma <- sigma
      res$rho <- rho
      res$dint <- dint
    }
    if (ret_localr && !is.null(localr)) {
      res$localr <- localr
    }
  } else {
    res <- embedding
  }

  res
}

#' Save or Load a Model
#'
#' Functions to write a UMAP model to a file, and to restore.
#'
#' @details If any model file (such as a neighbor index) is 8 GiB or larger,
#'   saving and loading the archive requires GNU tar or bsdtar. uwot looks for
#'   these tools on the system, including the tar supplied with Windows.
#' @param model a UMAP model create by \code{\link{umap}}.
#' @param file name of the file where the model is to be saved or read from.
#' @param unload if \code{TRUE}, unload all nearest neighbor indexes for the
#'   model. The \code{model} will no longer be valid for use in
#'   \code{\link{umap_transform}} and the temporary working directory used
#'   during model saving will be deleted. You will need to reload the model with
#'   \code{load_uwot} to use the model. If \code{FALSE}, then the model can be
#'   re-used without reloading, but you must manually unload the NN index when
#'   you are finished using it if you want to delete the temporary working
#'   directory. To unload manually, use \code{\link{unload_uwot}}. The absolute
#'   path of the working directory is found in the \code{mod_dir} item of the
#'   return value.
#' @param verbose if \code{TRUE}, log information to the console.
#' @return \code{model} with one extra item: \code{mod_dir}, which contains the
#'   path to the working directory. If \code{unload = FALSE} then this directory
#'   still exists after this function returns, and can be cleaned up with
#'   \code{\link{unload_uwot}}. If you don't care about cleaning up this
#'   directory, or \code{unload = TRUE}, then you can ignore the return value.
#' @examples
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{load_uwot}}, \code{\link{unload_uwot}}
#' @export
save_uwot <- function(model, file, unload = FALSE, verbose = FALSE) {
  with_archive_locale(file, save_uwot_model(model, file, unload, verbose))
}

save_uwot_model <- function(model, file, unload, verbose) {
  if (!all_nn_indices_are_loaded(model)) {
    stop("cannot save: NN index is unloaded")
  }

  wd <- getwd()
  if (!dir.exists(dirname(file))) {
    stop(
      "Cannot save model archive: destination directory does not exist: ",
      dirname(file),
      call. = FALSE
    )
  }
  model_file <- abspath(file)
  if (file.exists(model_file)) {
    stop("model file ", model_file, " already exists")
  }

  mod_dir <- enc2utf8(tempfile(pattern = "dir"))
  uwot_dir <- file.path(mod_dir, "uwot")
  if (!dir.create(uwot_dir, recursive = TRUE)) {
    stop("Cannot create temporary model directory: ", mod_dir)
  }
  archive <- tempfile(pattern = ".uwot-", tmpdir = dirname(model_file))
  saved_annoy <- list()
  saved <- FALSE
  on.exit({
    setwd(wd)
    unlink(archive)
    if (!saved) {
      unlink(mod_dir, recursive = TRUE)
      # On Windows a live Annoy index can still map a staging file.
      for (path in names(saved_annoy)) {
        if (file.exists(path)) {
          remember_annoy_backing(saved_annoy[[path]], path, mod_dir)
        }
      }
    }
  })

  # save model file to tempdir/uwot/model
  model_tmpfname <- file.path(uwot_dir, "model")
  metadata <- model
  metadata$nn_index <- NULL
  metadata$mod_dir <- NULL
  saveRDS(metadata, file = model_tmpfname)

  # save each nn index inside tempdir/uwot/model
  indices <- model_nn_indices(model)
  for (i in seq_along(indices)) {
    nn_index <- indices[[i]]
    if (
      startsWith(nn_index$type, "annoy") ||
        startsWith(nn_index$type, "hnsw")
    ) {
      nn_tmpfname <- file.path(uwot_dir, paste0("nn", i))
      nn_meta_tmpfname <- file.path(uwot_dir, paste0("nn-meta", i))
      if (startsWith(nn_index$type, "annoy")) {
        annoy_save(nn_index$ann, nn_tmpfname)
        release_annoy_backing(annoy_backing(nn_index$ann), unload = FALSE)
        saved_annoy[[nn_tmpfname]] <- nn_index$ann
      } else {
        nn_index$ann$save(nn_tmpfname)
        if (!hnsw_index_complete(nn_tmpfname)) {
          stop("Could not save nearest neighbor index: ", nn_tmpfname)
        }
      }

      # save metadata wrapper around the index separately
      meta_data <- nn_index
      meta_data$ann <- NULL
      saveRDS(meta_data, file = nn_meta_tmpfname)
    } else if (startsWith(nn_index$type, "nndescent")) {
      nn_tmpfname <- file.path(uwot_dir, paste0("nn", i))
      saveRDS(nn_index, file = nn_tmpfname)
    } else {
      stop("unsupported nn index type: ", model$nn_index$type)
    }
  }

  setwd(mod_dir)
  status <- tryCatch(
    write_model_archive(archive),
    error = function(e) {
      stop(
        "Could not create model archive ",
        model_file,
        ": ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  setwd(wd)
  if (status != 0L) {
    stop(
      "Could not create model archive ",
      model_file,
      ": tar exited with status ",
      status,
      ". See tar output for details.",
      call. = FALSE
    )
  }
  if (file.exists(model_file)) {
    stop("model file ", model_file, " already exists")
  }
  renamed <- tryCatch(file.rename(archive, model_file), warning = function(w) {
    stop(
      "Could not rename temporary archive to ",
      model_file,
      ": ",
      conditionMessage(w),
      call. = FALSE
    )
  })
  if (!renamed) {
    stop(
      "Could not rename temporary archive ",
      archive,
      " to ",
      model_file,
      call. = FALSE
    )
  }
  saved <- TRUE
  if (!is.null(model$mod_dir) && dir.exists(model$mod_dir)) {
    # Only remove the model's own staging files. The caller may have saved
    # the archive or placed other files in the old working directory.
    old_uwot <- file.path(model$mod_dir, "uwot")
    members <- list.files(uwot_dir)
    if (
      dir.exists(old_uwot) &&
        normalizePath(old_uwot) == normalizePath(dirname(model_file))
    ) {
      members <- setdiff(members, basename(model_file))
    }
    unlink(file.path(old_uwot, members))
    for (dir in c(old_uwot, model$mod_dir)) {
      if (!length(list.files(dir, all.files = TRUE, no.. = TRUE))) {
        unlink(dir, recursive = TRUE)
      }
    }
  }
  model$mod_dir <- mod_dir
  if (unload) {
    unload_uwot(model, cleanup = TRUE, verbose = verbose)
  }
  model
}

#' Save or Load a Model
#'
#' Functions to write a UMAP model to a file, and to restore.
#'
#' @inherit save_uwot details
#' @param file name of the file where the model is to be saved or read from.
#' @param verbose if \code{TRUE}, log information to the console.
#' @return The model saved at \code{file}, for use with
#'   \code{\link{umap_transform}}. Additionally, it contains an extra item:
#'   \code{mod_dir}, which contains the path to the temporary working directory
#'   used during loading of the model. This directory cannot be removed until
#'   this model has been unloaded by using \code{\link{unload_uwot}}.
#' @examples
#' library(RSpectra)
#'
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{save_uwot}}, \code{\link{unload_uwot}}
#' @export
load_uwot <- function(file, verbose = FALSE) {
  with_archive_locale(file, load_uwot_model(file, verbose))
}

load_uwot_model <- function(file, verbose) {
  # create directory to store files in
  mod_dir <- enc2utf8(tempfile(pattern = "dir"))
  tsmessage("Creating temp directory ", mod_dir)
  if (!dir.create(mod_dir)) {
    stop("Cannot create temporary model directory: ", mod_dir)
  }
  opened_annoy <- list()
  on.exit({
    # Windows keeps index files locked until their mappings are released.
    for (index in opened_annoy) {
      index$unload()
    }
    unlink(mod_dir, recursive = TRUE)
  })

  extract_model_archive(abspath(file), mod_dir, verbose)

  model_fname <- file.path(mod_dir, "uwot/model")
  if (!file.exists(model_fname)) {
    stop("Can't find model in ", file)
  }
  model <- readRDS(file = model_fname)

  metrics <- names(model$metric)
  n_metrics <- length(metrics)

  nn_method <- model$nn_method
  if (is.null(nn_method)) {
    nn_method <- "annoy"
  }
  for (i in 1:n_metrics) {
    nn_fname <- file.path(mod_dir, paste0("uwot/nn", i))
    if (!file.exists(nn_fname)) {
      stop("Can't find nearest neighbor index ", nn_fname, " in ", file)
    }
    metric <- metrics[[i]]
    meta_path <- file.path(mod_dir, paste0("uwot/nn-meta", i))
    meta <- if (file.exists(meta_path)) readRDS(meta_path)
    ndim <- meta$ndim
    if (is.null(ndim)) {
      # Legacy archives describe the index via the fitted metric.
      block <- model$metric[[i]]
      ndim <- if (is.list(block)) block$ndim else length(block)
    }
    if (nn_method == "annoy") {
      annoy_metric <- metric
      ann <- create_ann(annoy_metric, ndim = ndim)
      opened_annoy[[i]] <- ann
      ann$load(nn_fname)

      idx <-
        list(
          ann = ann,
          type = "annoyv1",
          metric = annoy_metric,
          ndim = ndim
        )
      if (n_metrics == 1) {
        model$nn_index <- idx
      } else {
        model$nn_index[[i]] <- idx
      }
    } else if (nn_method == "hnsw") {
      ann <- hnsw_load(metric, ndim = ndim, filename = nn_fname)
      idx <- meta
      idx$ann <- ann

      if (n_metrics == 1) {
        model$nn_index <- idx
      } else {
        model$nn_index[[i]] <- idx
      }
    } else if (nn_method == "nndescent") {
      idx <- readRDS(nn_fname)
      if (n_metrics == 1) {
        model$nn_index <- idx
      } else {
        model$nn_index[[i]] <- idx
      }
    } else {
      stop("Unknown nearest neighbor method ", nn_method)
    }
  }
  model$mod_dir <- mod_dir
  on.exit(NULL)
  model
}


#' Unload a Model
#'
#' Unloads the UMAP model. This prevents the model being used with
#' \code{\link{umap_transform}}, but allows the temporary working directory
#' associated with saving or loading the model to be removed.
#'
#' @param model a UMAP model create by \code{\link{umap}}.
#' @param cleanup if \code{TRUE}, attempt to delete the temporary working
#'   directory that was used in either the save or load of the model.
#' @param verbose if \code{TRUE}, log information to the console.
#'
#' @examples
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{save_uwot}}, \code{\link{load_uwot}}
#' @export
unload_uwot <- function(model, cleanup = TRUE, verbose = FALSE) {
  for (index in model_nn_indices(model)) {
    if (!is.list(index) || nn_is_annoy(index)) {
      tsmessage("Unloading NN index: model will be invalid")
      ann <- get_rcppannoy(index)
      ann$unload()
      release_annoy_backing(annoy_backing(ann), unload = FALSE)
    }
  }

  if (cleanup) {
    if (is.null(model$mod_dir)) {
      tsmessage("Model is missing temp dir location, can't clean up")
      return()
    } else {
      mod_dir <- model$mod_dir
      if (!file.exists(mod_dir)) {
        tsmessage("model temp dir location '", mod_dir, "' no longer exists")
        return()
      }
      tsmessage("Deleting temp model dir ", mod_dir)
      res <- unlink(mod_dir, recursive = TRUE)
      if (res != 0) {
        tsmessage("Unable to delete tempdir ", mod_dir)
      }
    }
  }
}

model_nn_indices <- function(model) {
  index <- model$nn_index
  if (is.null(index)) {
    return(list())
  }
  if (is.list(index) && is.null(index$type)) index else list(index)
}

all_nn_indices_are_loaded <- function(model) {
  indices <- model_nn_indices(model)
  if (!length(indices)) {
    stop("Invalid model: has no 'nn_index'")
  }
  for (index in indices) {
    if (!is.list(index) || nn_is_annoy(index)) {
      if (get_rcppannoy(index)$getNTrees() == 0) return(FALSE)
    } else if (!(index$type %in% c("hnswv1", "nndescentv1"))) {
      stop("Invalid model: has unknown 'nn_index' type ", index$type)
    }
  }
  TRUE
}

abspath <- function(filename) {
  file.path(normalizePath(dirname(filename)), basename(filename))
}

# Half of whatever the C++ implementation thinks are the number of concurrent
# threads supported, but at least 1
default_num_threads <- function() {
  as.integer(max(1L, round(hardware_concurrency() / 2)))
}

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
  verbose = FALSE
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
      metric <- match.arg(
        metric,
        c(
          "euclidean",
          "cosine",
          "manhattan",
          "hamming",
          "correlation",
          "precomputed"
        )
      )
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
        is.matrix(X) &&
        !is_binary_metric(metric) &&
        ncol(X) > pca_i &&
        (ncol(Xsub) > pca_i || (nblocks > 1 && ncol(Xsub) == pca_i)) &&
        nrow(Xsub) > pca_i
    ) {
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
      Xsub,
      n_neighbors,
      metric,
      nn_method = nn_sub,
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
      n_vertices = n_vertices,
      nn_args = nn_args,
      tmpdir = tmpdir,
      sparse_is_distance = sparse_is_distance,
      verbose = verbose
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
  nn_method <-
    match.arg(
      tolower(nn_method),
      c("annoy", "fnn", "matrix", "hnsw", "nndescent")
    )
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
    X,
    n_neighbors,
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
  verbose = FALSE
) {
  sigma <- NULL
  res <- list()
  if (method == "largevis") {
    n_vertices <- nrow(nn$dist)
    if (perplexity >= n_vertices) {
      stop("perplexity can be no larger than ", n_vertices - 1)
    }
    Vres <- perplexity_similarities(
      nn = nn,
      perplexity = perplexity,
      ret_sigma = ret_sigma,
      n_threads = n_threads,
      grain_size = grain_size,
      kernel = kernel,
      verbose = verbose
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
      verbose = verbose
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
  verbose = FALSE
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
      X,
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
    verbose = verbose
  )
  V <- nn2set_res$V

  if (any(is.na(V))) {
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


# Creates the number of epochs per sample for each weight
# weights are the non-zero input affinities (1-simplex)
# n_epoch the total number of epochs
# There is an inverse relationship between the weights and the return vector.
make_epochs_per_sample <- function(weights, n_epochs) {
  if (!length(weights)) {
    return(numeric())
  }
  result <- rep(-1, length(weights))
  n_samples <- n_epochs * (weights / max(weights))
  result[n_samples > 0] <- n_epochs / n_samples[n_samples > 0]
  result
}

# Create the a/b parameters from spread and min_dist
find_ab_params <- function(spread = 1, min_dist = 0.001) {
  xv <- seq(from = 0, to = spread * 3, length.out = 300)
  yv <- rep(0, length(xv))
  yv[xv < min_dist] <- 1
  yv[xv >= min_dist] <- exp(-(xv[xv >= min_dist] - min_dist) / spread)
  result <- try(
    {
      stats::nls(
        yv ~ 1 / (1 + a * xv^(2 * b)),
        start = list(a = 1, b = 1)
      )$m$getPars()
    },
    silent = TRUE
  )
  if (inherits(result, "try-error")) {
    stop(
      "Can't find a, b for provided spread = ",
      spread,
      " min_dist = ",
      min_dist
    )
  }
  result
}

# The default number of edge samples used by LargeVis
lvish_samples <- function(n_vertices) {
  n_samples <- 0

  if (n_vertices < 10000) {
    n_samples <- 1000
  } else if (n_vertices < 1000000) {
    n_samples <- (n_vertices - 10000) * 9000 / (1000000 - 10000) + 1000
  } else {
    n_samples <- n_vertices / 100
  }

  round(n_samples * 1000000)
}

# Returns the number of epochs required to generate the default number of edge samples
# used in LargeVis
lvish_epochs <- function(n_vertices, V) {
  n_samples <- lvish_samples(n_vertices)
  round(n_samples * max(V) / sum(V))
}

scale_by_extent <- function(X, extent) {
  if (extent == 0) {
    stop("Cannot scale data: the training scale factor is zero")
  }
  X / extent
}

scale_by_colrange <- function(X, minima, ranges) {
  X <- sweep(X, 2, minima)
  constant <- ranges == 0
  if (any(constant)) {
    # A feature constant during training contributes zero for every query.
    X[, constant] <- 0
    ranges[constant] <- 1
  }
  sweep(X, 2, ranges, `/`)
}

# Precomputed neighbor graphs supply their own blocks instead of using metric.
single_block_dens_scale <- function(dens_scale, metric, nn_method) {
  if (is.null(dens_scale)) {
    return(NULL)
  }
  if (nn_is_precomputed(nn_method)) {
    nn_method <- normalize_nn_method(nn_method)
    multiple_blocks <- !nn_is_single(nn_method) && length(nn_method) > 1
  } else {
    multiple_blocks <- length(metric) > 1
  }
  if (!multiple_blocks) dens_scale
}

# Scale X according to various strategies
scale_input <- function(X, scale_type, ret_model = FALSE, verbose = FALSE) {
  if (is.null(scale_type)) {
    scale_type <- "none"
  } else if (is.logical(scale_type)) {
    scale_type <- ifelse(scale_type, "scale", "none")
  } else if (tolower(scale_type) == "z") {
    scale_type <- "scale"
  }

  scale_type <- match.arg(
    tolower(scale_type),
    c("none", "scale", "range", "colrange", "maxabs")
  )
  switch(
    scale_type,
    range = {
      tsmessage("Range scaling X")
      min_X <- min(X)
      X <- X - min_X

      max_X <- max(X)
      X <- scale_by_extent(X, max_X)

      if (ret_model) {
        attr(X, "scaled:range:min") <- min_X
        attr(X, "scaled:range:max") <- max_X
      }
    },
    colrange = {
      tsmessage("Column range scaling X")
      min_X <- apply(X, 2, min)
      max_X <- apply(X, 2, max) - min_X
      X <- scale_by_colrange(X, min_X, max_X)

      if (ret_model) {
        attr(X, "scaled:colrange:min") <- min_X
        attr(X, "scaled:colrange:max") <- max_X
      }
    },
    maxabs = {
      tsmessage("Normalizing by max-abs")
      X <- base::scale(X, scale = FALSE)
      max_abs <- max(abs(X))
      X <- scale_by_extent(X, max_abs)

      if (ret_model) {
        attr(X, "scaled:maxabs") <- max_abs
      }
    },
    scale = {
      tsmessage("Scaling to zero mean and unit variance")

      varf <- function(x) {
        sum((x - sum(x) / length(x))^2)
      }
      non_zero_var_cols <- apply(X, 2, varf) >= .Machine$double.xmin

      if (!any(non_zero_var_cols)) {
        stop("Matrix has zero variance")
      }
      X <- X[, non_zero_var_cols, drop = FALSE]
      tsmessage("Kept ", ncol(X), " non-zero-variance columns")
      X <- base::scale(X, scale = TRUE)

      attr(X, "scaled:nzvcols") <- which(non_zero_var_cols)
    }
  )
  X
}

# Preserve block options and resolve positions against the pre-scaling columns.
remap_scaled_block <- function(block, positions) {
  if (is.list(block)) {
    unnamed <- if (is.null(names(block))) {
      seq_along(block)
    } else {
      names(block) == ""
    }
    block[unnamed] <- lapply(block[unnamed], remap_scaled_block, positions)
    return(block)
  }
  if (is.null(block)) {
    return(NULL)
  }
  mapped <- unname(positions[block])
  if (anyNA(mapped)) {
    stop("Unknown column in metric block")
  }
  if (any(mapped == 0L)) {
    stop("Metric block selects a zero-variance column")
  }
  if (is.character(block)) block else mapped
}

attr_to_scale_info <- function(X) {
  Xattr <- attributes(X)
  Xattr <- Xattr[startsWith(names(Xattr), "scaled:")]
  if (length(Xattr) == 0) {
    Xattr <- NULL
  }
  Xattr
}

get_opt_args <- function(opt_args, alpha) {
  default_batch_opt <- "adam"
  default_opt_args <- list(
    sgd = list(alpha = alpha),
    adam = list(alpha = alpha, beta1 = 0.5, beta2 = 0.9, eps = 1e-7)
  )
  if (is.null(opt_args)) {
    opt_args <- list()
  }
  if (is.null(opt_args$method)) {
    opt_args$method <- "adam"
  }
  if (!(opt_args$method %in% names(default_opt_args))) {
    stop("Unknown optimization method '", opt_args$method, "'")
  }
  lmerge(default_opt_args[[opt_args$method]], opt_args)
}

# Takes local radii from the input dimension and converts to approximate
# densities in the output space by mapping them to a vector of a parameters
# as used in the UMAP output weight: 1/(1 + a + d^2b).
# Based on testing a rough range of usable a values is 0.01-100. To get that
# we want each a value to be the product of the local density of i and j, so
# a = sqrt(a_i * a_j)
# Also, we want dens_scale to control the spread of a values and for
# dens_scale = 0, the vector of a_i give the the user-selected scalar value of
# a, so we scale the log of the reciprocal of localr to be within [log(a * 1e-(2
# * dens_scale)) ... log(a * 1e(2 * dens_scale))] We take the sqrt of the a_i in
# this function to avoid repeatedly calling it inside the optimization loop.
scale_radii <- function(localr, dens_scale, a) {
  if (dens_scale == 0 || min(localr) == max(localr)) {
    return(rep(sqrt(a), length(localr)))
  }
  log_denso <- -log(localr)
  min_densl <- a * (10^(-2 * dens_scale))
  log_min_densl <- log(min_densl)
  max_densl <- a * (10^(2 * dens_scale))
  log_max_densl <- log(max_densl)
  log_denso_scale <- range_scale(log_denso, log_min_densl, log_max_densl)
  sqrt(exp(log_denso_scale))
}

#' @useDynLib uwot, .registration=TRUE
#' @importFrom Rcpp sourceCpp
.onUnload <- function(libpath) {
  library.dynam.unload("uwot", libpath)
}

# Remove scaling attributes from a matrix
# if the `scale` parameter is set then these attributes are assumed to have
# been applied by uwot's internals and the equivalent scaling will be applied
# to new data in umap_transform. However, these attributes could have been
# applied by manually scaling the data before running any code in uwot, in which
# case we should not save them as part of the model. This function is called
# before applying any other scaling
remove_scaling_attrs <- function(X) {
  uwot_attrs <- c(
    "scaled:range:min",
    "scaled:range:max",
    "scaled:colrange:min",
    "scaled:colrange:max",
    "scaled:maxabs",
    "scaled:nzvcols",
    "scaled:center",
    "scaled:scale"
  )
  attrs <- names(attributes(X))
  for (attr in attrs) {
    if (attr %in% uwot_attrs) {
      attributes(X)[[attr]] <- NULL
    }
  }
  X
}
