library(uwot)

# A path with a single adjustable bridge. Every row has an incident edge
# even when the bridge is pruned.
recursive_path <- function(n, bridge = 1) {
  weight <- rep(1, n - 1L)
  weight[n %/% 2L] <- bridge
  edges <- Matrix::sparseMatrix(
    i = 1:(n - 1L),
    j = 2:n,
    x = weight,
    dims = c(n, n)
  )
  edges + Matrix::t(edges)
}

recursive_features <- function(n) {
  t <- seq(-2, 2, length.out = n)
  cbind(t, cos(3 * t), sin(t))
}

test_that("the recursive base case returns robustly scaled PCA scores", {
  set.seed(12)
  for (n in c(8L, 1024L)) {
    x <- recursive_features(n)
    if (n == 8L) {
      # Exercise the transposed sketch with more columns than rows.
      x <- cbind(x, outer(x[, 1], 1:15, function(t, j) sin(j * t) / j))
    }
    y <- optimize_graph_layout(
      recursive_path(n),
      x,
      init = "recursive",
      n_epochs = 0
    )
    pcs <- prcomp(x)$x[, 1:2]
    # Orientation can differ between SVD implementations.
    expect_equal(
      abs(diag(cor(y, pcs))),
      rep(1, 2),
      tolerance = 1e-6,
      ignore_attr = TRUE
    )
    span <- apply(y, 2, function(z) diff(quantile(z, c(0.05, 0.95))))
    expect_equal(unname(span), rep(3 * log10(n), 2), tolerance = 1e-6)
  }
})

test_that("recursive initialization preserves zero spans and pads missing axes", {
  graph <- recursive_path(20)
  start <- function(x, init_sdev = NULL) {
    set.seed(31)
    optimize_graph_layout(
      graph,
      x,
      init = "recursive",
      init_sdev = init_sdev,
      n_epochs = 0
    )
  }
  for (sdev in list(NULL, "range", 1)) {
    expect_equal(start(cbind(1:20, 0), sdev)[, 2], numeric(20))
  }
  expect_warning(y <- start(matrix(1:20)), "n_components >")
  expect_true(all(is.finite(y)))
  expect_gt(sd(y[, 2]), 0)
})

test_that("recursive pruning includes the cutoff and leaves the input untouched", {
  x <- recursive_features(12)
  start <- function(graph, epochs) {
    optimize_graph_layout(graph, x, init = "recursive", n_epochs = epochs)
  }
  expect_true(all(is.finite(start(recursive_path(12, 1 / 20), 20))))
  graph <- recursive_path(12, 0.049)
  expect_error(start(graph, 20), "connected after pruning")
  expect_identical(graph, recursive_path(12, 0.049))
  # At most ten fine epochs use the size-based threshold even for a preview.
  expect_true(all(is.finite(start(graph, 10))))
  expect_error(start(recursive_path(12, 0.001), 0), "connected after pruning")
})

test_that("one and two reductions use the supplied curve and repeat with a seed", {
  for (n in c(1025L, 4352L)) {
    x <- recursive_features(n)
    graph <- recursive_path(n)
    start <- function(a) {
      set.seed(42)
      optimize_graph_layout(
        graph,
        x,
        init = "recursive",
        n_epochs = 0,
        a = a,
        b = 1
      )
    }
    y <- start(1)
    expect_identical(dim(y), c(n, 2L))
    expect_true(all(is.finite(y)))
    expect_identical(y, start(1))
    expect_false(isTRUE(all.equal(y, start(2))))
  }
})

test_that("supplied neighbors work through both wrappers, callbacks and transform", {
  n <- 1025L
  i <- seq_len(n)
  x <- recursive_features(n)
  rownames(x) <- paste0("row", i)
  neighbors <- list(
    idx = cbind(i, c(2:n, 1L), c(n, 1:(n - 1L))),
    dist = cbind(numeric(n), rep(1, n), rep(1, n))
  )
  calls <- 0L
  callback <- function(epoch, n_epochs, coords) calls <<- calls + 1L
  fit <- function(fun, epochs, ...) {
    fun(
      x,
      nn_method = neighbors,
      init = "recursive",
      seed = 42,
      a = 1,
      b = 1,
      n_epochs = epochs,
      n_threads = 1,
      n_sgd_threads = 1,
      ret_extra = "fgraph",
      epoch_callback = callback,
      ...
    )
  }
  raw <- fit(umap, 0)
  modern <- fit(umap2, 0)
  expect_identical(calls, 0L)
  expect_identical(rownames(raw$embedding), rownames(x))
  expect_identical(raw$fgraph, similarity_graph(x, nn_method = neighbors))
  expect_identical(modern$fgraph, raw$fgraph)
  set.seed(42)
  direct <- optimize_graph_layout(
    raw$fgraph,
    x,
    init = "recursive",
    n_epochs = 0,
    a = 1,
    b = 1
  )
  expect_identical(direct, raw$embedding)
  expect_equal(modern$embedding, scale_coords(raw$embedding, "range"))
  expect_identical(fit(umap2, 0, init_sdev = NULL)$embedding, raw$embedding)
  model <- fit(umap2, 3, ret_model = TRUE)
  expect_identical(calls, 3L)
  expect_identical(model$fgraph, raw$fgraph)
  expect_true(all(is.finite(model$embedding)))
  query <- lapply(neighbors, function(x) x[1:3, , drop = FALSE])
  projected <- umap_transform(
    model = model,
    nn_method = query,
    n_epochs = 0,
    n_threads = 1
  )
  expect_identical(dim(projected), c(3L, 2L))
  expect_true(all(is.finite(projected)))
})

test_that("recursive initialization diagnoses unsupported requests", {
  graph <- recursive_path(12)
  x <- recursive_features(12)
  start <- function(X = NULL, ...) {
    optimize_graph_layout(graph, X, init = "recursive", n_epochs = 0, ...)
  }
  expect_error(start(), "dense numeric features")
  expect_error(start(dist(x)), "dense numeric features")
  expect_error(
    start(Matrix::Matrix(x, sparse = TRUE)),
    "dense numeric features"
  )
  expect_error(start(x, n_components = 3), "two-dimensional")
  expect_error(start(x, method = "largevis"), "UMAP")
})
