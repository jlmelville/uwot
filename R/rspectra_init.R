rspectra_is_installed <- function() {
  is_installed("RSpectra")
}

rspectra_eigs_asym <- function(L, ndim) {
  res <- NULL
  suppressWarnings(
    res <- tryCatch(
      RSpectra::eigs(
        L,
        k = ndim + 1,
        which = "LR",
        opts = list(tol = 1e-4)
      ),
      error = function(c) {
        NULL
      }
    )
  )
  res
}

trivial_spectral_modes <- function(vectors, null_vector) {
  # A partial solve can omit the trivial mode. Identify it by majority
  # squared overlap with the normalized Laplacian's known null direction.
  overlap <- as.numeric(crossprod(null_vector, vectors))
  overlap^2 > sum(null_vector^2) / 2
}

rspectra_eigs_sym <- function(
  L,
  ndim,
  verbose = FALSE,
  k = ndim + 1,
  null_vector
) {
  opt <- list(tol = 1e-4)

  suppressWarnings(
    res <-
      tryCatch(
        RSpectra::eigs_sym(L, k = k, which = "SM", opts = opt),
        error = function(c) {
          NULL
        }
      )
  )
  if (is.matrix(res$vectors)) {
    n_converged <- ncol(res$vectors)
    if (
      n_converged > ndim ||
        (n_converged == ndim &&
          (k == ndim + 1 ||
            !any(trivial_spectral_modes(res$vectors, null_vector))))
    ) {
      return(res)
    }
  }

  tsmessage("RSpectra calculation failed, retrying with shifted")
  suppressWarnings(
    tryCatch(
      RSpectra::eigs_sym(L, k = k, which = "LM", sigma = 1e-9, opts = opt),
      error = function(c) {
        tsmessage("RSpectra shifted calculation also failed")
        NULL
      }
    )
  )
}
