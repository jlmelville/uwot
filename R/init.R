# Laplacian Eigenmap (Belkin & Niyogi, 2002)
# Original formulation solves the generalized eigenvalue problem of the
# unnormalized graph Laplacian: L v = lambda D v, where L = D - A
# and uses the bottom eigenvectors v that result
# (ignoring the constant eigenvector associated with the smallest eigenvalue).
#
# This is equivalent to using the top eigenvectors from the usual
# eigendecomposition of a row-normalized Laplacian P = D^-1 A: P v = lambda' v
# so we don't need to depend on an external package for generalized eigenvalues.
# Note that while the eigenvectors are the same, the eigenvalues are
# different: lambda' = 1 - lambda, but we don't use them with Laplacian
# Eigenmaps anyway.
#
# As we only need to calculate the top ndim + 1 eigenvectors (i.e. normally 3)
# it's incredibly wasteful to calculate all of them.
# A must be symmetric and positive semi definite, but not necessarily
# normalized in any specific way.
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
  # Equivalent to: D <- diag(colSums(A)); M <- solve(D) %*% A
  # This effectively row-normalizes A: colSums is normally faster than rowSums
  # and because A is symmetric, they're equivalent
  M <- A / colSums(A)
  res <- rspectra_eigs_asym(M, ndim)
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
      ncol(res$vectors) < ndim + 1
  ) {
    message(
      "Laplacian Eigenmap failed to converge, ",
      "using random initialization instead"
    )
    n <- nrow(M)
    return(rand_init(n, ndim))
  }

  # return the smallest eigenvalues
  as.matrix(Re(res$vectors[, 2:(ndim + 1)]))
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
  res <- lapA$Disqrt * res$vectors[, 2:(ndim + 1), drop = FALSE]
  # re-scale the vectors to length 1
  sweep(res, 2, sqrt(colSums(res * res)), `/`)
}

form_normalized_laplacian <- function(A) {
  # Normalized Laplacian: clear and close to UMAP code, but very slow in R
  # I <- diag(1, nrow = n, ncol = n)
  # D <- diag(1 / sqrt(colSums(A)))
  # L <- I - D %*% A %*% D

  # A lot faster (order of magnitude when n = 1000)
  Dsq <- sqrt(Matrix::colSums(A))
  L <- -Matrix::t(A / Dsq) / Dsq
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

  L <- form_normalized_laplacian(A)
  res <- rspectra_eigs_sym(
    L,
    ndim,
    verbose = verbose,
    k = n_candidates,
    null_vector = sqrt(Matrix::colSums(A))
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
      trivial <- trivial_spectral_modes(res$vectors, sqrt(Matrix::colSums(A)))
      ord <- ord[!trivial[ord]]
    }
    if (length(ord) >= ndim) {
      return(res$vectors[, ord[seq_len(ndim)], drop = FALSE])
    }
  }
  message(
    "Spectral initialization failed to converge, using random initialization instead"
  )
  rand_init(nrow(A), ndim)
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
scale_coords <- function(X, sdev = 1e-4, verbose = FALSE) {
  if (is.character(sdev)) {
    if (sdev == "range") {
      tsmessage("Range-scaling initial input columns to 0-10")
      return(apply(X, 2, range_scale, max = 10.0))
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
  idx <- matrix(nrow = n_vertices, ncol = n_nbrs)
  for (i in 1:n_vertices) {
    ids <- sample.int(nv1, n_nbrs)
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
