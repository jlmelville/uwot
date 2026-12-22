# n_trees - number of trees to build when constructing the index. The more trees
# specified, the larger the index, but the better the results. largeVis uses 10
# trees for datasets with N = 10,000 observations, 20 trees for datasets up to N
# = 1,000,000, 50 trees for N up to 5,000,000 and 100 trees otherwise
# search_k - the number of nodes to search during the neighbor retrieval. The
# larger k, the more accurate results, but the longer the search takes. Default
# is k * n_trees.
#' @importFrom methods new
annoy_nn <- function(
  X,
  k = 10,
  metric = "euclidean",
  n_trees = 50,
  search_k = 2 * k * n_trees,
  tmpdir = tempdir(),
  n_threads = NULL,
  grain_size = 1,
  ret_index = FALSE,
  verbose = FALSE
) {
  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  ann <- annoy_build(X, metric = metric, n_trees = n_trees, verbose = verbose)
  if (!ret_index) {
    on.exit(release_annoy_backing(annoy_backing(ann$ann)))
  }

  res <- annoy_search(
    X,
    k = k,
    ann = ann,
    search_k = search_k,
    tmpdir = tmpdir,
    n_threads = n_threads,
    prep_data = TRUE,
    owns_index = TRUE,
    grain_size = grain_size,
    verbose = verbose
  )

  if (verbose) {
    self_hits <- sum(res$idx == seq_len(nrow(X)))
    tsmessage("Annoy self-hit rate = ", formatC(100 * self_hits / nrow(X)), "%")
  }
  if (ret_index) {
    res$index <- ann
  }
  res
}

annoy_metrics <- c("euclidean", "cosine", "manhattan", "hamming", "correlation")

annoy_create <- function(metric, ndim) {
  rcppannoy <- create_ann(metric, ndim)

  list(
    ann = rcppannoy,
    type = "annoyv1",
    metric = metric,
    ndim = ndim
  )
}

annoy_build <- function(
  X,
  metric = "euclidean",
  n_trees = 50,
  verbose = FALSE
) {
  nr <- nrow(X)
  nc <- ncol(X)

  annoy <- annoy_create(metric, nc)

  if (metric == "correlation") {
    tsmessage("Annoy build: subtracting row means for correlation")
    X <- sweep(X, 1, rowMeans(X))
  }

  tsmessage(
    "Building Annoy index with metric = ",
    metric,
    ", n_trees = ",
    n_trees
  )
  ann <- annoy$ann
  nstars <- 50
  if (verbose && nr > nstars) {
    progress_for(
      nr,
      nstars,
      function(chunk_start, chunk_end) {
        for (i in chunk_start:chunk_end) {
          ann$addItem(i - 1, X[i, , drop = FALSE])
        }
      }
    )
  } else {
    for (i in 1:nr) {
      ann$addItem(i - 1, X[i, ])
    }
  }

  # Build index
  ann$build(n_trees)

  annoy
}

# create RcppAnnoy class from metric name with ndim dimensions
# Correlation uses AnnoyAngular, input data needs to be centered first
create_ann <- function(name, ndim) {
  ann <- switch(
    name,
    cosine = methods::new(RcppAnnoy::AnnoyAngular, ndim),
    manhattan = methods::new(RcppAnnoy::AnnoyManhattan, ndim),
    euclidean = methods::new(RcppAnnoy::AnnoyEuclidean, ndim),
    hamming = methods::new(RcppAnnoy::AnnoyHamming, ndim),
    correlation = methods::new(RcppAnnoy::AnnoyAngular, ndim),
    stop("BUG: unknown Annoy metric '", name, "'")
  )
}

# fetch the underlying RcppAnnoy class from inside an index
get_rcppannoy <- function(nni) {
  if (startsWith(class(nni), "Rcpp_Annoy")) {
    rcppannoy <- nni
  } else if (nn_is_annoy(nni)) {
    rcppannoy <- nni$ann
  } else if (nn_is_hnsw(nni)) {
    rcppannoy <- nni$ann
  } else {
    stop(
      "BUG: Found an unknown ann implementation of class: '",
      class(nni),
      "'"
    )
  }
  rcppannoy
}

# Search a pre-built Annoy index for neighbors of X
annoy_search <- function(
  X,
  k,
  ann,
  search_k = 100 * k,
  prep_data = FALSE,
  tmpdir = tempdir(),
  n_threads = NULL,
  grain_size = 1,
  verbose = FALSE,
  owns_index = FALSE,
  index_file = NULL
) {
  # newer NN structures hide impl in a tagged list
  if (nn_is_annoy(ann)) {
    lann <- ann
    ann <- lann$ann
    if (prep_data && lann$metric == "correlation") {
      tsmessage("Annoy search: subtracting row means for correlation")
      X <- sweep(X, 1, rowMeans(X))
    }
  }

  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  if (n_threads > 0) {
    annoy_res <- annoy_search_parallel(
      X = X,
      k = k,
      ann = ann,
      search_k = search_k,
      tmpdir = tmpdir,
      n_threads = n_threads,
      grain_size = grain_size,
      verbose = verbose,
      owns_index = owns_index,
      index_file = index_file
    )
    res <- list(idx = annoy_res$item + 1L, dist = annoy_res$distance)
  } else {
    res <- annoy_search_serial(
      X = X,
      k = k,
      ann = ann,
      search_k = search_k,
      verbose = verbose
    )
  }
  # Convert from angular distance to the UMAP/sklearn definition of cosine
  # distance
  # Current Annoy README defines cosine distance as sqrt(2 - 2 cos(u,v))
  # where cos(u, v) is the cosine of the angle between two unit-scaled vectors
  # u and v (i.e. the cosine similarity). That expression is known to be
  # equivalent to the euclidean distance between u and v.
  # We shall convert back to 1 - cos(u, v) which is the definition of cosine
  # distance used by UMAP.
  if (methods::is(ann, "Rcpp_AnnoyAngular")) {
    res$dist <- 0.5 * res$dist * res$dist
  }

  res
}

annoy_search_serial <- function(
  X,
  k,
  ann,
  search_k = 100 * k,
  verbose = FALSE
) {
  tsmessage("Searching Annoy index, search_k = ", search_k)
  nr <- nrow(X)
  idx <- matrix(nrow = nr, ncol = k)
  dist <- matrix(nrow = nr, ncol = k)
  nstars <- 50
  if (verbose && nr > nstars) {
    progress_for(
      nr,
      nstars,
      function(chunk_start, chunk_end) {
        for (i in chunk_start:chunk_end) {
          res <- ann$getNNsByVectorList(X[i, ], k, search_k, TRUE)
          if (length(res$item) != k) {
            stop(
              "search_k/n_trees settings were unable to find ",
              k,
              " neighbors for item ",
              i
            )
          }
          idx[i, ] <<- res$item
          dist[i, ] <<- res$distance
        }
      }
    )
  } else {
    for (i in 1:nr) {
      res <- ann$getNNsByVectorList(X[i, ], k, search_k, TRUE)
      if (length(res$item) != k) {
        stop(
          "search_k/n_trees settings were unable to find ",
          k,
          " neighbors for item ",
          i
        )
      }
      idx[i, ] <- res$item
      dist[i, ] <- res$distance
    }
  }
  list(idx = idx + 1L, dist = dist)
}

# A saved Annoy index remains mapped on Windows. Keep its backing file with
# the live index, including when several R models share that index.
annoy_backing <- function(ann) {
  get0(".uwot_backing", envir = ann, inherits = FALSE)
}

remember_annoy_backing <- function(ann, path, cleanup_dir = NULL) {
  backing <- annoy_backing(ann)
  if (is.null(backing)) {
    backing <- new.env(parent = emptyenv())
    backing$unload <- ann$unload
    reg.finalizer(backing, release_annoy_backing, onexit = TRUE)
    assign(".uwot_backing", backing, envir = ann)
  }
  backing$path <- normalizePath(path, mustWork = TRUE)
  backing$cleanup_dir <- cleanup_dir
}

release_annoy_backing <- function(backing, unload = TRUE) {
  if (!is.null(backing$path)) {
    if (unload) {
      backing$unload()
    }
    unlink(backing$path)
    if (!is.null(backing$cleanup_dir)) {
      unlink(backing$cleanup_dir, recursive = TRUE)
      backing$cleanup_dir <- NULL
    }
    backing$path <- NULL
  }
}

# RcppAnnoy returns NULL even when fopen, fwrite or fclose fails. Its native
# diagnostic uses REprintf. Preserve the caller's message connection, including
# when this save runs inside another capture.output().
annoy_save <- function(ann, path) {
  previous <- getConnection(sink.number(type = "message"))
  on.exit(sink(previous, type = "message"))
  diagnostics <- utils::capture.output(
    status <- ann$save(path),
    type = "message"
  )
  errors <- startsWith(diagnostics, "Unable to ")
  if (
    identical(status, FALSE) ||
      any(errors) ||
      !utils::file_test("-f", path) ||
      file.size(path) == 0
  ) {
    stop(
      "Could not save nearest neighbor index: ",
      path,
      if (any(errors)) {
        paste0(" (", paste(diagnostics[errors], collapse = "; "), ")")
      }
    )
  }
  if (length(diagnostics)) writeLines(diagnostics, previous)
}

annoy_search_parallel <- function(
  X,
  k,
  ann,
  search_k = 100 * k,
  tmpdir = tempdir(),
  n_threads = NULL,
  grain_size = 1,
  verbose = FALSE,
  owns_index = FALSE,
  index_file = NULL
) {
  if (is.null(n_threads)) {
    n_threads <- default_num_threads()
  }
  # An index loaded from a saved model already has a searchable backing file.
  if (is.null(index_file) || !file.exists(index_file)) {
    index_file <- annoy_backing(ann)$path
  }
  if (is.null(index_file)) {
    index_file <- tempfile(tmpdir = tmpdir)
    saved <- FALSE
    finished <- FALSE
    on.exit({
      if (owns_index && !finished) {
        ann$unload()
      }
      removed <- unlink(index_file) == 0L
      if (!removed && saved && .Platform$OS.type == "windows") {
        remember_annoy_backing(ann, index_file)
      }
    })
    tsmessage("Writing NN index file to temp file ", index_file)
    annoy_save(ann, index_file)
    saved <- TRUE
  }
  fsize <- file.size(index_file)
  tsmessage(
    "Searching Annoy index using ",
    pluralize("thread", n_threads),
    ", search_k = ",
    search_k
  )

  ann_class <- class(ann)
  metric <- switch(
    ann_class,
    Rcpp_AnnoyAngular = "cosine",
    Rcpp_AnnoyManhattan = "manhattan",
    Rcpp_AnnoyEuclidean = "euclidean",
    Rcpp_AnnoyHamming = "hamming",
    stop("BUG: unknown Annoy class '", ann_class, "'")
  )

  res <- annoy_search_parallel_cpp(
    index_file,
    X,
    k,
    search_k,
    metric = metric,
    n_threads = n_threads,
    grain_size = grain_size
  )
  if (any(res$item == -1)) {
    msg <- paste0(
      "search_k/n_trees settings were unable to find ",
      k,
      " neighbors for all items."
    )
    if (fsize > 2147483647) {
      msg <- paste0(
        msg,
        " Index file may have been too large to process.",
        " Try repeating with n_threads = 0, reducing n_trees,",
        " or reducing to a smaller dimensionality, e.g. pca = 50"
      )
    }
    stop(msg)
  }

  finished <- TRUE
  res
}

annoy_search_k <- function(nn_args, search_k) {
  if (is.null(nn_args[["search_k"]])) search_k else nn_args[["search_k"]]
}

# TRUE if we are using an annoy index
nn_is_annoy <- function(ann) {
  is.list(ann) && !is.null(ann$type) && startsWith(ann$type, "annoy")
}
