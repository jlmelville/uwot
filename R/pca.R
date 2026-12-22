# PCA
# Calculates a matrix containing the first ndim columns of the PCA scores.
# Returns the score matrix unless ret_extra is TRUE, in which case a list
# is returned also containing the eigenvalues
pca_init <- function(
  X,
  ndim = min(dim(X)),
  center = TRUE,
  ret_extra = FALSE,
  pca_method = "auto",
  verbose = FALSE
) {
  if (inherits(X, "dist")) {
    res_mds <- stats::cmdscale(X, x.ret = TRUE, eig = TRUE, k = ndim)
    if (ret_extra || verbose) {
      lambda <- res_mds$eig
      lambda[lambda < 0] <- 0
      varex <- sum(lambda[1:ndim]) / sum(lambda)
      tsmessage(
        "PCA (using classical MDS): ",
        ndim,
        " components explained ",
        formatC(varex * 100),
        "% variance"
      )
    }
    scores <- res_mds$points
    return(scores)
  }

  # irlba warns about using too large a percentage of total singular value
  # so don't use if dataset is small compared to ndim
  if (pca_method == "auto") {
    if (ndim < 0.5 * min(dim(X))) {
      pca_method <- "irlba"
    } else {
      pca_method <- "svd"
    }
  }

  if (pca_method == "bigstatsr") {
    if (!bigstatsr_is_installed()) {
      warning(
        "PCA via bigstatsr requires the 'bigstatsr' package. ",
        "Please install it. Falling back to 'irlba'"
      )
      pca_method <- "irlba"
    }
  }

  tsmessage("Using '", pca_method, "' for PCA")
  pca_fun <- switch(
    pca_method,
    irlba = irlba_scores,
    svdr = irlba_svdr_scores,
    svd = svd_scores,
    bigstatsr = bigstatsr_scores,
    stop("BUG: unknown svd method '", pca_method, "'")
  )

  do.call(
    pca_fun,
    list(
      X = X,
      ncol = ndim,
      center = center,
      ret_extra = ret_extra,
      verbose = verbose
    )
  )
}

# Get scores by SVD
svd_scores <- function(
  X,
  ncol = min(dim(X)),
  center = TRUE,
  ret_extra = FALSE,
  verbose = FALSE
) {
  X <- scale(X, center = center, scale = FALSE)
  # do SVD on X directly rather than forming covariance matrix
  s <- svd(X, nu = ncol, nv = ifelse(ret_extra, ncol, 0))
  D <- diag(c(s$d[1:ncol]), ncol, ncol)
  if (verbose || ret_extra) {
    # calculate eigenvalues of covariance matrix from singular values
    lambda <- (s$d^2) / (nrow(X) - 1)
    varex <- sum(lambda[1:ncol]) / sum(lambda)
    tsmessage(
      "PCA: ",
      ncol,
      " components explained ",
      formatC(varex * 100),
      "% variance"
    )
  }
  scores <- s$u %*% D
  if (ret_extra) {
    list(
      scores = scores,
      lambda = lambda[1:ncol],
      rotation = s$v,
      # scale(center = FALSE) can preserve a center from earlier preprocessing.
      center = if (!isFALSE(center)) attr(X, "scaled:center")
    )
  } else {
    scores
  }
}

# Get PCA scores via irlba
irlba_scores <- function(
  X,
  ncol,
  center = TRUE,
  ret_extra = FALSE,
  verbose = FALSE
) {
  if (is.logical(X) || is.integer(X)) {
    tsmessage("Converting PCA input to double precision")
    storage.mode(X) <- "double"
  }
  res <- irlba::prcomp_irlba(
    X,
    n = ncol,
    retx = TRUE,
    center = center,
    scale. = FALSE
  )
  report_varex(ncol, sum(res$sdev[seq_len(ncol)]^2) / res$totalvar, verbose)
  if (ret_extra) {
    list(scores = res$x, rotation = res$rotation, center = res$center)
  } else {
    res$x
  }
}

report_varex <- function(ncol, varex, verbose) {
  if (verbose) {
    tsmessage(
      "PCA: ",
      ncol,
      " components explained ",
      formatC(varex * 100),
      "% variance"
    )
  }
}

irlba_svdr_scores <- function(
  X,
  ncol,
  center = TRUE,
  ret_extra = FALSE,
  verbose = FALSE
) {
  if (is.data.frame(X)) {
    X <- as.matrix(X)
  }
  if (is.logical(center)) {
    center <- if (center) colMeans(X) else NULL
  }
  # Five iterations matches the default for scikit-learn TruncatedSVD.
  s <- irlba::svdr(X, k = ncol, center = center, it = 5)
  if (verbose) {
    offsets <- if (is.null(center)) numeric(ncol(X)) else center
    column_ss <- function(j) sum((X[, j] - offsets[j])^2)
    total_ss <- sum(vapply(seq_len(ncol(X)), column_ss, numeric(1)))
    report_varex(ncol, sum(s$d^2) / total_ss, verbose)
  }
  scores <- sweep(s$u, 2, s$d, `*`)
  colnames(scores) <- paste0("PC", seq_len(ncol))
  if (ret_extra) {
    colnames(s$v) <- colnames(scores)
    list(scores = scores, rotation = s$v, center = center)
  } else {
    scores
  }
}

bigstatsr_is_installed <- function() {
  is_installed("bigstatsr")
}

bigstatsr_scores <- function(
  X,
  ncol,
  center = TRUE,
  ret_extra = FALSE,
  ncores = 1,
  verbose = FALSE
) {
  res <- bigstatsr::big_randomSVD(
    X = bigstatsr::as_FBM(X),
    fun.scaling = bigstatsr::big_scale(center = center, scale = FALSE),
    k = ncol,
    ncores = ncores
  )
  if (verbose) {
    totalvar <- sum(apply(X, 2, stats::var))
    lambda <- sum((res$d^2) / (nrow(X) - 1))
    varex <- lambda / totalvar
    tsmessage(
      "PCA: ",
      ncol,
      " components explained ",
      formatC(varex * 100),
      "% variance"
    )
  }
  scores <- stats::predict(res)
  if (ret_extra) {
    list(
      scores = scores,
      rotation = res$v,
      center = res$center
    )
  } else {
    scores
  }
}

# Apply a previously calculated set of PCA rotations
apply_pca <- function(X, pca_res, verbose = FALSE) {
  tsmessage("Applying PCA reducing to ", ncol(pca_res$rotation), " dimensions")
  if (!is.null(pca_res$center)) {
    X <- sweep(X, 2, pca_res$center)
  }
  X %*% pca_res$rotation
}
