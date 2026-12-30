# Resolve abbreviations and reject unsupported starts before neighbor search.
resolve_init <- function(init, X, method, n_components) {
  if (!is.character(init) || length(init) != 1 || is.matrix(init)) {
    return(init)
  }
  init <- match.arg(
    tolower(init),
    c(
      "spectral",
      "recursive",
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

  if (init == "recursive") {
    if (!method %in% c("umap", "tumap") || n_components != 2) {
      stop("init = 'recursive' requires two-dimensional UMAP or t-UMAP")
    }
    if (!is.data.frame(X) && !(is.matrix(X) && is.numeric(X) && ncol(X) > 0)) {
      stop(
        "init = 'recursive' requires dense numeric features in X, ",
        "even with supplied neighbors or a graph. Try init = 'spectral'"
      )
    }
  }
  init
}

initialize_embedding <- function(
  init,
  X,
  V,
  n_vertices,
  n_components,
  init_sdev,
  n_spectral_candidates,
  negative_sample_rate,
  pca_shortcut,
  pca,
  pca_method,
  n_epochs,
  method,
  a,
  b,
  ret_extra,
  ret_model,
  verbose
) {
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
        recursive = {
          if (method == "tumap") {
            a <- b <- 1
          }
          recursive_init(X, V, a, b, n_epochs, verbose)
        },
        spectral = spectral_init(
          V,
          ndim = n_components,
          verbose = verbose,
          n_candidates = n_spectral_candidates
        ),
        random = rand_init(n_vertices, n_components, verbose = verbose),
        lvrandom = rand_init_lv(n_vertices, n_components, verbose = verbose),
        normlaplacian = normalized_laplacian_init(
          V,
          n_candidates = n_spectral_candidates,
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
          n_candidates = n_spectral_candidates,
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
      embedding <- scale_coords(
        embedding,
        init_sdev,
        verbose = verbose,
        keep_zero = init == "recursive"
      )
    }
  }
  if (!is.null(init)) {
    check_initial_embedding(embedding, n_vertices, n_components)
  }
  embedding
}

# Laplacian Eigenmaps (Belkin & Niyogi, 2002) solve (D - A)v = lambda Dv.
# For symmetric affinities A, solve the normalized Laplacian for u = D^1/2 v
# and recover v after excluding the trivial mode.
#' @import Matrix
laplacian_eigenmap <- function(
  A,
  ndim = 2,
  verbose = FALSE,
  force_irlba = FALSE
) {
  if (rspectra_is_installed() && !force_irlba) {
    coords <- rspectra_laplacian_eigenmap(A, ndim, verbose = verbose)
  } else {
    coords <- irlba_laplacian_eigenmap(A, ndim, verbose = verbose)
  }
  coords
}

rspectra_laplacian_eigenmap <- function(A, ndim = 2, verbose = FALSE) {
  if (nrow(A) < 3) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }

  tsmessage("Initializing from Laplacian Eigenmap (via RSpectra)")
  sqrt_degree <- sqrt(Matrix::colSums(A))
  vectors <- rspectra_laplacian_vectors(A, ndim, sqrt_degree, verbose)
  if (is.null(vectors)) {
    message(
      "Laplacian Eigenmap failed to converge, ",
      "using random initialization instead"
    )
    return(rand_init(nrow(A), ndim))
  }
  eigenmap_coords(vectors, 1 / sqrt_degree)
}

irlba_laplacian_eigenmap <- function(A, ndim = 2, verbose = FALSE) {
  # irlba needs ndim + 1 vectors and requires rank strictly below nrow(A).
  if (ndim + 1 >= nrow(A)) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  tsmessage("Initializing from Laplacian Eigenmap (via irlba)")

  lapA <- form_modified_laplacian(A, ret_d = TRUE)
  res <- irlba_spectral_tsvd(lapA$L, ndim + 1)
  if (is.null(res) || ncol(res$vectors) < ndim + 1 || !res$converged) {
    message(
      "Laplacian Eigenmap failed to converge, ",
      "using random initialization instead"
    )
    return(rand_init(nrow(A), ndim))
  }
  eigenmap_coords(res$vectors[, 2:(ndim + 1), drop = FALSE], lapA$Disqrt)
}

eigenmap_coords <- function(vectors, inv_sqrt_degree) {
  coords <- inv_sqrt_degree * vectors
  # Keep unit-length columns even when the caller requests no further scaling.
  sweep(coords, 2, sqrt(colSums(coords * coords)), `/`)
}

form_normalized_laplacian <- function(
  A,
  sqrt_degree = sqrt(Matrix::colSums(A))
) {
  # Normalized Laplacian: clear and close to UMAP code, but very slow in R
  # I <- diag(1, nrow = n, ncol = n)
  # D <- diag(1 / sqrt(colSums(A)))
  # L <- I - D %*% A %*% D

  # A lot faster (order of magnitude when n = 1000)
  L <- -Matrix::t(A / sqrt_degree) / sqrt_degree
  Matrix::diag(L) <- 1 + Matrix::diag(L)
  L
}

# The symmetrized graph Laplacian (Lsym) but shifted so that:
# the bottom eigenvectors of Lsym correspond to the top singular vectors of
# this matrix (hence can be used with truncated SVD), and the eigenvalues
# are all positive, so we don't lose sign and hence correct eigenvector ordering
# when using the singular values (lambda = 2 - d)
# effectively we form 2I - Lsym = D^-1/2 W D^-1/2 + I
form_modified_laplacian <- function(A, ret_d = FALSE) {
  Dsq <- sqrt(Matrix::colSums(A))
  L <- Matrix::t(A / Dsq) / Dsq
  Matrix::diag(L) <- 1 + Matrix::diag(L)
  if (ret_d) {
    list(L = L, Disqrt = 1 / Dsq)
  } else {
    L
  }
}

# Return the ndim eigenvectors associated with the ndim largest eigenvalues
sort_eigenvectors <- function(eig_res, ndim, decreasing = TRUE) {
  vec_indices <- rev(order(eig_res$values, decreasing = decreasing)[1:ndim])
  as.matrix(Re(eig_res$vectors[, vec_indices]))
}

normalized_laplacian_init <- function(
  A,
  ndim = 2,
  verbose = FALSE,
  force_irlba = FALSE,
  n_candidates = NULL
) {
  if (rspectra_is_installed() && !force_irlba) {
    coords <- rspectra_normalized_laplacian_init(
      A,
      ndim,
      verbose = verbose,
      n_candidates = n_candidates
    )
  } else {
    coords <- irlba_normalized_laplacian_init(A, ndim, verbose = verbose)
  }
  coords
}

rspectra_normalized_laplacian_init <- function(
  A,
  ndim = 2,
  verbose = FALSE,
  n_candidates = NULL
) {
  if (nrow(A) < 3) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  if (is.null(n_candidates)) {
    n_candidates <- ndim + 1
  } else if (
    !is.numeric(n_candidates) ||
      length(n_candidates) != 1L ||
      !is.null(dim(n_candidates)) ||
      !is.finite(n_candidates) ||
      n_candidates != floor(n_candidates) ||
      n_candidates < ndim + 1 ||
      n_candidates > nrow(A)
  ) {
    stop(
      "n_spectral_candidates must be a whole number between ",
      "n_components + 1 and the number of observations"
    )
  }
  tsmessage("Initializing from normalized Laplacian")

  vectors <- rspectra_laplacian_vectors(
    A,
    ndim,
    sqrt(Matrix::colSums(A)),
    verbose,
    n_candidates
  )
  if (is.null(vectors)) {
    message(
      "Spectral initialization failed to converge, using random initialization instead"
    )
    return(rand_init(nrow(A), ndim))
  }
  vectors
}

# Only return eigenvectors here. Each initializer handles its own fallback.
rspectra_laplacian_vectors <- function(
  A,
  ndim,
  sqrt_degree,
  verbose,
  n_candidates = ndim + 1
) {
  L <- form_normalized_laplacian(A, sqrt_degree)
  res <- rspectra_eigs_sym(
    L,
    ndim,
    verbose = verbose,
    k = n_candidates,
    null_vector = sqrt_degree
  )
  if (is.matrix(res$vectors) && ncol(res$vectors) >= ndim) {
    # Preserve the default ordering for a complete solve, including ties.
    if (n_candidates == ndim + 1 && ncol(res$vectors) == n_candidates) {
      return(sort_eigenvectors(res, ndim))
    }
    ord <- order(res$values)
    if (length(ord) == n_candidates) {
      ord <- ord[-1L]
    } else {
      trivial <- trivial_spectral_modes(res$vectors, sqrt_degree)
      ord <- ord[!trivial[ord]]
    }
    if (length(ord) >= ndim) {
      return(res$vectors[, ord[seq_len(ndim)], drop = FALSE])
    }
  }
  NULL
}

# Use a normalized Laplacian and use truncated SVD
irlba_tsvd_normalized_laplacian_init <- function(A, ndim = 2, verbose = FALSE) {
  # irlba needs ndim + 1 vectors and requires rank strictly below nrow(A).
  if (ndim + 1 >= nrow(A)) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  tsmessage("Initializing from normalized Laplacian")

  L <- form_modified_laplacian(A)
  res <- irlba_spectral_tsvd(L, ndim + 1)
  if (is.null(res) || ncol(res$vectors) < ndim + 1 || !res$converged) {
    message(
      "Spectral initialization failed to converge, ",
      "using random initialization instead"
    )
    n <- nrow(A)
    return(rand_init(n, ndim))
  }
  res$vectors[, 2:(ndim + 1), drop = FALSE]
}

irlba_spectral_tsvd <- function(L, n, iters = 1000) {
  irlba_args <- list(
    A = L,
    nv = n,
    nu = 0,
    maxit = iters
  )
  suppressWarnings(
    res <- tryCatch(
      do.call(irlba::irlba, irlba_args),
      error = function(c) {
        irlba_args$fastpath <- FALSE
        do.call(irlba::irlba, irlba_args)
      }
    )
  )
  list(
    vectors = res$v,
    values = 2.0 - res$d,
    converged = res$iter != iters
  )
}

irlba_eigs_sym <- function(L, ndim, smallest = TRUE) {
  irlba_args <- list(
    x = L,
    n = ndim + 1,
    symmetric = TRUE,
    smallest = smallest,
    tol = 1e-3,
    maxit = 1000
  )
  suppressWarnings(
    res <- tryCatch(
      do.call(irlba::partial_eigen, irlba_args),
      error = function(e) {
        irlba_args$fastpath <- FALSE
        tryCatch(
          do.call(irlba::partial_eigen, irlba_args),
          error = function(e) {
            NULL
          }
        )
      }
    )
  )
  res
}

# Use irlba's partial_eigen instead of RSpectra
irlba_normalized_laplacian_init <- function(A, ndim = 2, verbose = FALSE) {
  if (nrow(A) < 3) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  tsmessage("Initializing from normalized Laplacian (using irlba)")

  # Using the normalized Laplacian and looking for smallest eigenvalues does
  # not work well with irlba's partial_eigen routine, so form the shifted
  # Laplacian and look for largest eigenvalues
  L <- form_modified_laplacian(A)
  res <- irlba_eigs_sym(L, ndim, smallest = FALSE)
  if (
    is.null(res) ||
      !is.list(res) ||
      !"vectors" %in% names(res) ||
      is.null(res$vectors) ||
      tryCatch(
        is.na(ncol(res$vectors)),
        error = function(e) {
          TRUE
        }
      ) ||
      ncol(res$vectors) < ndim
  ) {
    message(
      "Spectral initialization failed to converge, ",
      "using random initialization instead"
    )
    n <- nrow(A)
    return(rand_init(n, ndim))
  }
  # shift back the eigenvalues
  res$values <- 2.0 - res$values
  sort_eigenvectors(res, ndim)
}


# Default UMAP initialization
# spectral decomposition of the normalized Laplacian + some noise
spectral_init <- function(
  A,
  ndim = 2,
  verbose = FALSE,
  force_irlba = FALSE,
  n_candidates = NULL
) {
  if (nrow(A) < 3) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  if (rspectra_is_installed() && !force_irlba) {
    tsmessage("Initializing from normalized Laplacian + noise (using RSpectra)")
    coords <- rspectra_normalized_laplacian_init(
      A,
      ndim,
      verbose = FALSE,
      n_candidates = n_candidates
    )
  } else {
    tsmessage("Initializing from normalized Laplacian + noise (using irlba)")
    coords <- irlba_tsvd_normalized_laplacian_init(A, ndim, verbose = FALSE)
  }
  scale_and_jitter(coords, max_coord = 10.0, sd = 0.0001)
}

irlba_spectral_init <- function(A, ndim = 2, verbose = FALSE) {
  if (nrow(A) < 3) {
    tsmessage("Graph too small, using random initialization instead")
    return(rand_init(nrow(A), ndim))
  }
  tsmessage("Initializing from normalized Laplacian (using irlba) + noise")

  coords <- irlba_normalized_laplacian_init(A, ndim, verbose = FALSE)
  scale_and_jitter(coords, max_coord = 10.0, sd = 0.0001)
}

# Scale the largest absolute coordinate to max_coord, then add Gaussian noise.
scale_and_jitter <- function(coords, max_coord = 10.0, sd = 0.0001) {
  expansion <- max_coord / max(abs(coords))
  (coords * expansion) +
    matrix(stats::rnorm(n = prod(dim(coords)), sd = sd), ncol = ncol(coords))
}

# Return the number of connected components in a graph (represented as a
# sparse matrix).
connected_components <- function(X) {
  Xt <- Matrix::t(X)
  connected_components_undirected(nrow(X), Xt@i, Xt@p, X@i, X@p)
}

# UMAP random initialization: uniform between +10 and -10 along each axis
rand_init <- function(n, ndim, verbose = FALSE) {
  tsmessage("Initializing from uniform random")
  matrix(stats::runif(n = n * ndim, min = -10, max = 10), ncol = ndim)
}

# LargeVis random initialization: Gaussian with sd 1e-4 (like t-SNE)
rand_init_lv <- function(n, ndim, verbose = FALSE) {
  tsmessage("Initializing from random Gaussian with sd = 1e-4")
  matrix(stats::rnorm(ndim * n, sd = 1e-4), n)
}

# Rescale the initial coordinates before layout optimization.
scale_coords <- function(X, sdev = 1e-4, verbose = FALSE, keep_zero = FALSE) {
  if (is.character(sdev)) {
    if (sdev == "range") {
      tsmessage("Range-scaling initial input columns to 0-10")
      # A rank-deficient recursive anchor can have an exactly zero axis.
      return(apply(X, 2, function(x) {
        if (keep_zero && all(x == 0)) x else range_scale(x, max = 10.0)
      }))
    }
    if (sdev == "robust_isotropic") {
      tsmessage("Applying robust isotropic scaling to initial coordinates")
      spans <- apply(X, 2L, function(x) {
        diff(stats::quantile(x, c(0.05, 0.95), names = FALSE))
      })
      spans[spans == 0] <- 1
      multiplier <- 10 / exp(mean(log(spans)))
      return(sweep(X, 2L, colMeans(X), "-") * multiplier)
    }
    stop("Unknown init_sdev: expected 'range' or 'robust_isotropic'")
  }

  if (is.null(sdev)) {
    return(X)
  }
  tsmessage("Scaling init to sdev = ", sdev)
  scale_factor <- apply(X, 2, stats::sd)
  if (keep_zero) {
    scale_factor[scale_factor == 0] <- 1
  }
  scale(X, scale = scale_factor / sdev)
}

init_is_spectral <- function(init) {
  res <- pmatch(
    tolower(init),
    c(
      "normlaplacian",
      "spectral",
      "laplacian",
      "inormlaplacian",
      "ispectral",
      "agspectral",
      "irlba_spectral",
      "irlba_laplacian"
    )
  )
  length(res) > 0 && !is.na(res)
}

rand_nbr_graph <- function(n_vertices, n_nbrs, val) {
  nng_to_sparse(
    rand_nbr_idx(n_vertices, n_nbrs),
    val = val,
    max_nbr_id = n_vertices
  )
}

rand_nbr_idx <- function(n_vertices, n_nbrs) {
  nv1 <- n_vertices - 1
  n_nbrs <- min(n_nbrs, nv1)
  # Hash sampling avoids allocating a full vertex pool for every row.
  use_hash <- n_nbrs <= nv1 / 2
  idx <- matrix(nrow = n_vertices, ncol = n_nbrs)
  for (i in 1:n_vertices) {
    ids <- sample.int(nv1, n_nbrs, useHash = use_hash)
    idx[i, ] <- ids + (ids >= i)
  }
  idx
}

# V: the current affinity graph
# n_pos: number of neighbors to retain per item
# n_neg: number of "negative" (i.e. non-)neighbors per item
# pos_affinity: value for the positive affinity (associated with nbrs)
# neg_affinity: value for the negative affinity (associated with neg nbrs)
approx_affinity_graph <- function(
  V,
  n_neg,
  pos_affinity = 1,
  neg_affinity = 0.1,
  verbose = FALSE
) {
  pos_V <- V
  pos_V@x <- rep(pos_affinity, length(pos_V@x))
  pos_V <- 0.5 * (pos_V + Matrix::t(pos_V))

  neg_V <- rand_nbr_graph(nrow(pos_V), n_nbrs = n_neg, val = neg_affinity)
  neg_V <- 0.5 * (neg_V + Matrix::t(neg_V))

  # the cleanup below will ensure that where the same value got a pos and neg
  # affinity it will end up positive
  graph <- pos_V + neg_V

  # clamp small values to neg_affinity
  graph@x[graph@x < pos_affinity] <- neg_affinity
  # and large values to pos_affinity
  graph@x <- pmin(graph@x, pos_affinity)

  Matrix::drop0(graph)
}


# Initialize using a spectral decomposition of an "approximate global" graph
# Uses the same graph as standard UMAP, but with each entry set to 1. A measure
# of global structure is added by randomly setting some of the remaining zero
# to a smaller value (0.1 in this case).
# This routine is inspired by some ideas in
# 2-D Embedding of Large and High-dimensional Data with Minimal Memory and Computational Time Requirements
# Witold Dzwinel, Rafal Wcislo, Stan Matwin
# https://arxiv.org/abs/1902.01108
#
# Randomized Near Neighbor Graphs, Giant Components, and Applications in Data Science
# George C. Linderman, Gal Mishne, Yuval Kluger, Stefan Steinerberger
# https://arxiv.org/abs/1711.04712
agspectral_init <- function(
  V,
  n_neg_nbrs,
  pos_affinity = 1,
  neg_affinity = 0.1,
  ndim = 2,
  verbose = FALSE,
  n_candidates = NULL
) {
  graph <- approx_affinity_graph(
    V,
    n_neg_nbrs,
    pos_affinity = pos_affinity,
    neg_affinity = neg_affinity,
    verbose = verbose
  )
  spectral_init(
    graph,
    ndim = ndim,
    verbose = verbose,
    n_candidates = n_candidates
  )
}
