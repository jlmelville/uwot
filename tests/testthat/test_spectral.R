library(uwot)
library(RSpectra)

test_that("spectral scaling honors the requested extent before jitter", {
  # Public spectral initializers always use the default extent of 10.
  coords <- matrix(c(-4, 2, 1, 0), ncol = 2)
  expect_equal(scale_and_jitter(coords, max_coord = 2, sd = 0), coords / 2)
})

test_that("Laplacian Eigenmaps recover the first two nonconstant path modes", {
  # A path's random-walk eigenvectors are cosines, including at the two
  # endpoints of degree one. A solve near 1 can skip the second mode.
  n <- 200L
  i <- seq_len(n - 1L)
  path <- Matrix::sparseMatrix(i = i, j = i + 1L, x = 1, symmetric = TRUE)
  coords <- optimize_graph_layout(
    path,
    init = "laplacian",
    n_epochs = 0,
    verbose = FALSE
  )
  expected <- cos(outer(seq(0, pi, length.out = n), 1:2))
  expected <- sweep(expected, 2, sqrt(colSums(expected^2)), "/")
  expect_equal(colSums(coords^2), c(1, 1), tolerance = 1e-12)
  # Compare whole columns up to a sign, preserving their order.
  overlap <- diag(crossprod(expected, coords))
  expect_lt(max(abs(1 - abs(overlap))), 1e-6)
})

test_that("1 dimensional output gives a matrix", {
  expect_ok_matrix(spectral_init(V_union, ndim = 1, verbose = FALSE), nc = 1)
  expect_ok_matrix(
    normalized_laplacian_init(V_union, ndim = 1, verbose = FALSE),
    nc = 1
  )
  expect_ok_matrix(
    laplacian_eigenmap(V_union, ndim = 1, verbose = FALSE),
    nc = 1
  )
  # 23: ndim was always 2
  expect_ok_matrix(
    agspectral_init(V_union, n_neg_nbrs = 2, ndim = 1, verbose = FALSE),
    nc = 1
  )
})

test_that("agspectral samples distinct vertices other than the current one", {
  # Exercise both sides of the half-pool limit and a capped request.
  n <- 7L
  for (k in c(3L, 4L, 8L)) {
    set.seed(42)
    neighbors <- rand_nbr_idx(n, k)
    set.seed(42)
    expect_identical(neighbors, rand_nbr_idx(n, k))
    expect_equal(ncol(neighbors), min(k, n - 1L))
    expect_true(all(neighbors >= 1 & neighbors <= n))
    expect_false(any(neighbors == row(neighbors)))
    expect_false(any(apply(neighbors, 1, anyDuplicated) > 0))
  }
})

test_that("connected components", {
  # Example from doc of scipy.sparse.csgraph.connected_components
  graph <- as(
    Matrix::drop0(matrix(
      c(
        0,
        1,
        1,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        0,
        0
      ),
      nrow = 5,
      byrow = TRUE
    )),
    "generalMatrix"
  )

  cc_res <- connected_components(graph)
  expect_equal(cc_res$n_components, 2)
  expect_equal(cc_res$labels, c(0, 0, 0, 1, 1))

  # Slightly more complicated example validated by running the Python version
  graph100 <- matrix(0, nrow = 10, ncol = 10)
  graph100[cbind(c(2, 6, 7, 8), c(5, 3, 7, 6))] <- 1
  graph100 <- Matrix::drop0(graph100)

  g100_nc <- 7
  g100_labels <- c(0, 1, 2, 3, 1, 2, 4, 2, 5, 6)
  cc_res <- connected_components(graph100)
  expect_equal(cc_res$n_components, g100_nc)
  expect_equal(cc_res$labels, g100_labels)

  # test recursive initialization of components
  sgraph <- graph + Matrix::t(graph)
  expect_ok_matrix(spectral_init(sgraph), nr = 5, nc = 2)
})

test_that("a two-vertex spectral layout falls back to random coordinates", {
  coords <- umap(
    iris10[1:2, ],
    n_neighbors = 2,
    n_components = 1,
    init = "spectral",
    n_epochs = 0,
    n_threads = 0
  )
  expect_ok_matrix(coords, nr = 2, nc = 1)
  expect_true(all(abs(coords) <= 10))
})

test_that("irlba initialization handles a graph too small for the requested rank", {
  for (init in c("irlba_laplacian", "irlba_spectral")) {
    coords <- umap(
      iris10[1:3, ],
      n_neighbors = 3,
      n_components = 2,
      init = init,
      n_epochs = 0,
      n_threads = 0
    )
    expect_ok_matrix(coords, nr = 3, nc = 2)
  }
})

test_that("agspectral fits when the default random neighbor count exceeds capacity", {
  embedding <- umap(
    iris10[1:5, ],
    n_neighbors = 3,
    init = "agspectral",
    n_epochs = 0,
    n_threads = 0,
    seed = 42
  )
  expect_ok_matrix(embedding, nr = 5, nc = 2)
})

test_that("umap2 keeps the existing spectral start at the default width", {
  layout <- function(...) {
    umap2(
      NULL,
      nn_method = nn,
      n_epochs = 0,
      seed = 42,
      n_threads = 0,
      verbose = FALSE,
      ...
    )
  }
  expect_identical(layout(), layout(n_spectral_candidates = 3L))
  expect_ok_matrix(
    layout(n_components = 1, n_spectral_candidates = nrow(iris10)),
    nr = nrow(iris10),
    nc = 1
  )
  for (invalid in list(2L, 11L, 3.5, Inf, NA_real_, c(3L, 4L), "3")) {
    expect_error(
      layout(n_spectral_candidates = invalid),
      "n_spectral_candidates"
    )
  }
})

test_that("candidate count is ignored when initialization skips the eigensolve", {
  layout <- function(init, candidates = NULL, neighbors = nn, X = iris10) {
    umap2(
      X,
      nn_method = neighbors,
      n_epochs = 0,
      init = init,
      n_spectral_candidates = candidates,
      n_threads = 0,
      seed = 42,
      verbose = FALSE
    )
  }
  for (init in list("random", "pca", iris10[, 1:2])) {
    expect_identical(layout(init, 12L), layout(init))
  }
  # Two disconnected five-vertex cycles trigger the spectral fallback.
  disconnected <- list(
    idx = cbind(1:10, c(2:5, 1L, 7:10, 6L)),
    dist = cbind(rep(0, 10), rep(1, 10))
  )
  expect_identical(
    layout("spectral", 12L, disconnected, X = NULL),
    layout("random", neighbors = disconnected, X = NULL)
  )
})

test_that("a shifted spectral retry keeps the first nonconstant directions", {
  # Five tightly bound pairs on a path. Several nonzero eigenvalues lie
  # closer to +1e-9 than the null eigenvalue does.
  i <- 1:9
  path <- Matrix::sparseMatrix(
    i = i,
    j = i + 1L,
    x = rep(c(1, 1e-9), length.out = length(i)),
    symmetric = TRUE
  )
  d <- sqrt(colSums(path))
  lap <- diag(10) - as.matrix(path) / outer(d, d)
  ref <- eigen(lap, symmetric = TRUE)
  expected <- ref$vectors[, order(ref$values)[2:3]]

  # The ordinary solve can succeed on a small graph. Force only that
  # call to fail and exercise the real retry and mode selection.
  solve_sym <- RSpectra::eigs_sym
  local_mocked_bindings(
    eigs_sym = function(A, k, which, ...) {
      if (which == "SM") {
        stop("simulate nonconvergence")
      }
      solve_sym(A, k = k, which = which, ...)
    },
    .package = "RSpectra"
  )
  set.seed(42)
  coords <- optimize_graph_layout(
    path,
    init = "normlaplacian",
    n_epochs = 0,
    verbose = FALSE
  )
  # A small residual alone cannot detect a missing mode.
  overlap <- abs(diag(crossprod(expected, coords)))
  expect_lt(max(abs(1 - overlap)), 1e-6)
})

test_that("spectral solves retry only when too few nontrivial modes converge", {
  candidates <- 6L
  returned <- 1:6
  shifted <- 1:6
  reference <- NULL
  calls <- character()
  local_mocked_bindings(
    eigs_sym = function(A, k, which, ...) {
      expect_equal(k, if (is.null(candidates)) 3L else candidates)
      calls <<- c(calls, which)
      e <- eigen(as.matrix(A), symmetric = TRUE)
      ord <- order(e$values)
      reference <<- e$vectors[, ord[2:3], drop = FALSE]
      ranks <- if (which == "SM") returned else shifted
      kept <- ord[rev(ranks)]
      list(values = e$values[kept], vectors = e$vectors[, kept, drop = FALSE])
    },
    .package = "RSpectra"
  )
  layout <- function(init) {
    umap2(
      NULL,
      nn_method = nn,
      n_epochs = 0,
      init = init,
      init_sdev = NULL,
      n_spectral_candidates = candidates,
      n_threads = 0,
      verbose = FALSE,
      seed = 42
    )
  }
  for (returned in list(1:6, 1:3, 2:3)) {
    calls <- character()
    expect_equal(layout("normlaplacian"), reference)
    expect_identical(calls, "SM")
  }
  for (returned in list(1:2, 2L)) {
    calls <- character()
    expect_equal(layout("normlaplacian"), reference)
    expect_identical(calls, c("SM", "LM"))
  }
  returned <- 1:6
  for (init in c("spectral", "agspectral")) {
    calls <- character()
    expect_ok_matrix(layout(init), nr = nrow(iris10), nc = 2)
    expect_identical(calls, "SM")
  }

  # At the default width two returned vectors suffice only if both are
  # nontrivial. The shifted solve can also return a partial result.
  candidates <- NULL
  returned <- 2:3
  calls <- character()
  expect_equal(layout("normlaplacian"), reference)
  expect_identical(calls, "SM")

  returned <- 1:2
  shifted <- 2:3
  calls <- character()
  expect_equal(layout("normlaplacian"), reference)
  expect_identical(calls, c("SM", "LM"))

  shifted <- 1:2
  calls <- character()
  expect_message(fallback <- layout("normlaplacian"), "failed to converge")
  expect_identical(calls, c("SM", "LM"))
  expect_identical(fallback, layout("random"))

  # Degree conversion must never be applied to random fallback coordinates.
  calls <- character()
  expect_message(fallback <- layout("laplacian"), "failed to converge")
  expect_identical(calls, c("SM", "LM"))
  expect_identical(fallback, layout("random"))
})
