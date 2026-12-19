# Mirror Seurat's RunUMAP and projection calls without installing Seurat.
test_that("cosine projection can replay supplied neighbors without an index", {
  x <- as.matrix(iris[, 1:4])
  model <- umap(
    x[1:120, ],
    n_neighbors = 30,
    metric = "cosine",
    min_dist = 0.3,
    ret_model = TRUE,
    init = "random",
    n_epochs = 12,
    n_threads = 0,
    seed = 42
  )
  result <- umap_transform(x[121:150, ], model, n_threads = 0, ret_extra = "nn")
  neighbors <- result$nn[[1]]
  model$nn_index <- NULL
  project <- function(m, graph) {
    umap_transform(model = m, nn_method = graph, n_threads = 0)
  }
  expect_identical(project(model, neighbors), result$embedding)

  # Seurat adjusts the local copy of the model when query width changes.
  narrower <- lapply(neighbors, function(x) x[, 1:20])
  model$n_neighbors <- 20L
  expect_ok_matrix(project(model, narrower), nr = 30)
})

test_that("weighted-neighbor training keeps all supplied nonself edges", {
  n <- 60L
  k <- 20L
  graph <- list(
    idx = outer(0:(n - 1L), seq_len(k), function(i, j) (i + j) %% n + 1L),
    dist = matrix(rep(seq_len(k), each = n), n)
  )
  model <- fit_small_model(NULL, nn_method = graph, ret_extra = "fgraph")
  expect_equal(model$n_neighbors, k)
  # No reverse edges in this ring. Check support without fixing calibration.
  expect_equal(Matrix::nnzero(model$fgraph), 2 * n * k)
  expect_true(all(model$fgraph@x > 0 & model$fgraph@x <= 1))
  expect_true(all(diag(model$fgraph) == 0))
})
