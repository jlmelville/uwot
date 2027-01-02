library(uwot)
library(RSpectra)

test_that("graph-only UMAP agrees with similarity_graph and precomputed neighbors", {
  # #96: more convenient way to just get the high dimensional similarity graph

  # Hard way first (by using umap function)
  # allow for no initialization if n_epochs = 0
  # Allowable but returns nothing of value
  expect_warning(
    res <- umap(iris10, n_neighbors = 4, init = NULL, n_epochs = 0),
    "will be returned"
  )
  expect_null(res)

  # More sensibly, return high-dimensional data
  res <- umap(
    iris10,
    n_neighbors = 4,
    init = NULL,
    n_epochs = 0,
    ret_extra = c("fgraph")
  )
  expect_type(res, "list")
  expect_null(res$embedding)
  expect_s4_class(res$fgraph, "sparseMatrix")

  # also a bad idea but maybe ok to extract something from the return value
  # manually
  expect_warning(
    res_with_model <- umap(
      iris10,
      n_neighbors = 4,
      init = NULL,
      n_epochs = 0,
      ret_model = TRUE
    ),
    "will not be valid for transforming"
  )
  expect_type(res_with_model, "list")
  expect_null(res_with_model$embedding)
  # but you cannot use umap_transform with the model
  expect_error(
    umap_transform(iris10, res_with_model),
    "(?i)invalid embedding coordinates"
  )

  # Simpler way (by using similarity_graph function)
  set.seed(42)
  sim_graph <- similarity_graph(iris10, n_neighbors = 4)
  expect_equal(res$fgraph, sim_graph)

  # can return extra data
  set.seed(42)
  sim_graph_extra <- similarity_graph(
    iris10,
    n_neighbors = 4,
    ret_extra = c("sigma", "nn")
  )
  expect_type(sim_graph_extra, "list")
  expect_equal(sim_graph, sim_graph_extra$similarity_graph)
  expect_equal(length(sim_graph_extra$sigma), 10)
  expect_equal(length(sim_graph_extra$rho), 10)
  expect_type(sim_graph_extra$nn$euclidean, "list")

  # can use pre-computed nn instead of data
  sim_graph_nn <- similarity_graph(
    nn_method = sim_graph_extra$nn,
    ret_extra = c("sigma")
  )
  expect_equal(sim_graph, sim_graph_nn$similarity_graph)
  expect_equal(sim_graph_extra$sigma, sim_graph_nn$sigma)
})

test_that("LargeVis returns the similarity graph and bandwidths", {
  # can use largevis for t-SNE-like graph
  sim_graph_largevis <- similarity_graph(
    iris10,
    method = "largevis",
    perplexity = 5,
    ret_extra = c("sigma")
  )
  expect_type(sim_graph_largevis, "list")
  expect_s4_class(sim_graph_largevis$similarity_graph, "sparseMatrix")
  expect_equal(dim(sim_graph_largevis$similarity_graph), c(10, 10))
  expect_equal(length(sim_graph_largevis$sigma), 10)
})

test_that("integer and double neighbor tables give the same graphs and bandwidths", {
  neighbors <- nn
  storage.mode(neighbors$idx) <- "integer"
  neighbors$dist <- round(100 * neighbors$dist)
  storage.mode(neighbors$dist) <- "integer"
  doubles <- list(idx = neighbors$idx + 0, dist = neighbors$dist + 0)
  for (method in c("umap", "largevis")) {
    graph <- function(table) {
      similarity_graph(
        nn_method = table,
        method = method,
        perplexity = 2,
        ret_extra = "sigma",
        n_threads = 1,
        verbose = FALSE
      )
    }
    result <- graph(neighbors)
    expect_true(methods::validObject(result$similarity_graph))
    expect_identical(result, graph(doubles))
  }
})

test_that("precomputed neighbors respect the set mix and local connectivity", {
  # specific use case of bbknnR
  fss <- fuzzy_simplicial_set(
    nn = nn,
    set_op_mix_ratio = 0.5,
    local_connectivity = 2
  )

  sim_graph_bbknnR <- similarity_graph(
    nn_method = nn,
    set_op_mix_ratio = 0.5,
    local_connectivity = 2
  )
  expect_equal(sim_graph_bbknnR, fss)
})

test_that("a factor and a one-column target frame give the same supervision", {
  labels <- factor(rep(c("a", "b"), length.out = nrow(iris10)))
  graph <- function(y = NULL) {
    similarity_graph(iris10, n_neighbors = 4, nn_method = "fnn", y = y)
  }
  supervised <- graph(labels)
  expect_equal(graph(data.frame(label = labels)), supervised)
  cross_label <- outer(labels, labels, "!=")
  expect_lt(sum(supervised[cross_label]), sum(graph()[cross_label]))
})

test_that("supervision and binary edge weights work with similarity_graph", {
  # supervised
  sim_graphy <- similarity_graph(iris10, n_neighbors = 4, y = ynum)
  expect_s4_class(sim_graphy, "sparseMatrix")

  # binary edge weights
  sim_graphb <- similarity_graph(
    iris10,
    n_neighbors = 4,
    binary_edge_weights = TRUE
  )
  expect_true(all(sim_graphb@x == 1))
})


test_that("optimize graph layout", {
  iris30 <- iris[c(1:10, 51:60, 101:110), ]
  iris30_sim_graph <- similarity_graph(iris30, n_neighbors = 10)
  set.seed(42)
  iris30_opt <- optimize_graph_layout(iris30_sim_graph, X = iris30)

  set.seed(42)
  iris30_umap <- umap(iris30, n_neighbors = 10)
  expect_equal(iris30_opt, iris30_umap)
})

test_that("graph operations expand triangular storage before reading edges", {
  g <- methods::as(
    Matrix::Matrix(exp(-abs(outer(1:16, 1:16, "-"))), sparse = TRUE),
    "generalMatrix"
  )
  diag(g) <- 0
  g <- Matrix::drop0(g)
  layout <- function(x) {
    set.seed(3)
    optimize_graph_layout(x, init = "random", n_epochs = 3, n_sgd_threads = 0)
  }
  expected_layout <- layout(g)
  for (uplo in c("U", "L")) {
    s <- Matrix::forceSymmetric(g, uplo = uplo)
    expect_equal(layout(s), expected_layout)
    for (combine in list(simplicial_set_union, simplicial_set_intersect)) {
      expected <- combine(g, g, n_threads = 0)
      expect_equal(combine(s, s, n_threads = 0), expected)
      expect_equal(combine(g, s, n_threads = 0), expected)
    }
  }
})

test_that("graph union keeps full-strength edges through local metric reset", {
  x <- Matrix::Matrix(1, 6, 6, sparse = TRUE)
  diag(x) <- 0
  y <- x
  y[1, 2] <- y[2, 1] <- 0.4
  result <- simplicial_set_union(x, y, n_threads = 0)
  expect_identical(as.matrix(result), as.matrix(x))

  missing <- Matrix::sparseMatrix(i = 1:2, j = 2:1, x = NA_real_)
  full <- Matrix::sparseMatrix(i = 1:2, j = 2:1, x = 1)
  expect_true(is.na(simplicial_set_union(full, missing, n_threads = 0)[1, 2]))
})

test_that("empty graph operands use the finite missing-edge weight", {
  empty <- Matrix::sparseMatrix(
    i = integer(),
    j = integer(),
    x = numeric(),
    dims = c(3L, 3L)
  )
  graph <- Matrix::sparseMatrix(
    i = c(1, 2, 2, 3),
    j = c(2, 1, 3, 2),
    x = c(1, 1, 0.5, 0.5)
  )
  for (combine in list(simplicial_set_intersect, simplicial_set_union)) {
    left <- combine(empty, graph, n_threads = 0)
    expect_equal(left, combine(graph, empty, n_threads = 0))
    expect_true(all(is.finite(left@x)))
    expect_equal(left > 0, graph > 0)
    expect_length(combine(empty, empty, n_threads = 0)@x, 0)
  }
  nn <- Matrix::sparseMatrix(i = c(2, 3, 1), j = 1:3, x = 1)
  x <- similarity_graph(
    NULL,
    nn_method = nn,
    n_neighbors = 2,
    set_op_mix_ratio = 0,
    y = c(1, 2, 4),
    n_threads = 0
  )
  expect_true(length(x@x) > 0 && all(is.finite(x@x)))
})

test_that("empty training graphs allow inspection and initialization only", {
  labels <- factor(seq_len(nrow(iris10)))
  fit <- function(epochs, y = labels) {
    umap(
      NULL,
      nn_method = nn,
      y = y,
      target_weight = 1,
      init = iris10_Y,
      n_epochs = epochs,
      n_threads = 0,
      ret_extra = "fgraph"
    )
  }
  for (epochs in list(3, NULL, -1)) {
    expect_error(fit(epochs), "positive edges.*supervision")
  }

  graph <- similarity_graph(nn_method = nn, y = labels, target_weight = 1)
  expect_equal(Matrix::nnzero(graph), 0)
  initial <- fit(0)
  expect_equal(initial$fgraph, graph)
  expect_equal(initial$embedding, iris10_Y)

  # Preserve one group with edges and leave the last observation isolated.
  partial <- fit(3, factor(seq_along(labels) == length(labels)))
  expect_gt(Matrix::nnzero(partial$fgraph), 0)
  expect_equal(Matrix::nnzero(partial$fgraph[, length(labels)]), 0)
  expect_true(all(is.finite(partial$embedding)))
})

test_that("a pure intersection needs a mutual edge for optimization", {
  cycle <- Matrix::sparseMatrix(i = c(2, 3, 1), j = 1:3, x = 1)
  expect_error(
    umap(
      NULL,
      nn_method = cycle,
      set_op_mix_ratio = 0,
      n_epochs = 2,
      n_threads = 0
    ),
    "positive edges"
  )
})

test_that("optimizer column indices follow CSC order across empty columns", {
  x <- Matrix::sparseMatrix(
    i = c(1, 3, 1),
    j = c(2, 2, 4),
    x = 1,
    dims = c(4, 5)
  )
  for (graph in list(x, Matrix::t(x))) {
    expected <- Matrix::which(graph != 0, arr.ind = TRUE)[, 2] - 1L
    expect_identical(edge_columns(graph), unname(expected))
  }
})

test_that("graph layout accepts a connected two-vertex graph", {
  graph <- Matrix::sparseMatrix(i = 1:2, j = 2:1, x = 1)
  coords <- optimize_graph_layout(graph, n_epochs = 3, n_sgd_threads = 0)
  expect_ok_matrix(coords, nr = 2, nc = 2)
})

test_that("graph layout rejects invalid shapes and isolated vertices", {
  g <- Matrix::sparseMatrix(i = c(1, 2), j = c(2, 1), x = 1)
  expect_error(optimize_graph_layout(as.matrix(g)), "sparse")
  expect_error(optimize_graph_layout(g[, 1, drop = FALSE]), "square")
  expect_error(optimize_graph_layout(Matrix::triu(g)), "symmetric")
  isolated <- Matrix::sparseMatrix(
    i = c(1, 2),
    j = c(2, 1),
    x = 1,
    dims = c(3, 3)
  )
  expect_error(optimize_graph_layout(isolated), "at least one neighbor")
})

test_that("graph combinations require conformable sparse operands and a valid weight", {
  g <- Matrix::sparseMatrix(i = c(1, 2), j = c(2, 1), x = 1)
  for (combine in list(simplicial_set_union, simplicial_set_intersect)) {
    expect_error(combine(as.matrix(g), g), "x must be a sparse")
    expect_error(combine(g, as.matrix(g)), "y must be a sparse")
    expect_error(combine(g, g[, 1, drop = FALSE]), "identical dimensions")
  }
  expect_error(simplicial_set_intersect(g, g, weight = 2), "weight")
})

test_that("graph combinations check and round thread counts before native use", {
  g <- Matrix::sparseMatrix(i = 1:2, j = 2:1, x = 1)
  for (combine in list(simplicial_set_union, simplicial_set_intersect)) {
    for (threads in list(-1L, -0.1, NA_integer_, Inf, 1:2, "2", 2^31 - 0.25)) {
      expect_error(combine(g, g, n_threads = threads), "n_threads")
    }
    messages <- capture.output(
      result <- combine(g, g, n_threads = 1.6, verbose = TRUE),
      type = "message"
    )
    expect_match(
      messages,
      "Resetting local metric using 2 threads",
      all = FALSE
    )
    expect_equal(result, combine(g, g, n_threads = 0))
  }
})

test_that("scaling and neighbor defaults are independent for UMAP and LargeVis", {
  x <- as.matrix(iris[1:32, 1:4])
  x[, 1] <- 100 * x[, 1]
  graph <- function(method, ...) {
    similarity_graph(
      x,
      method = method,
      perplexity = 5,
      nn_method = "fnn",
      n_threads = 0,
      ret_extra = "nn",
      ...
    )
  }

  expect_equal(
    graph("umap", scale = "Z"),
    graph("umap", n_neighbors = 15, scale = "Z")
  )
  expect_equal(
    graph("largevis", n_neighbors = 15),
    graph("largevis", scale = "maxabs")
  )
  raw <- graph("largevis", n_neighbors = 15, scale = NULL)
  expect_equal(graph("largevis", scale = NULL), raw)
  expect_false(isTRUE(all.equal(raw$nn, graph("largevis")$nn)))
})
