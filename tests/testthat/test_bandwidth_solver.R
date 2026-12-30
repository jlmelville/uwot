library(uwot)

# The public API fixes the iteration budget and omits failure counts.
test_that("compatible calibration returns the original bisection iterates", {
  d <- c(0, 1, 3, 3, 6)
  smooth <- function(limit, direct = FALSE) {
    smooth_knn_distances_parallel(
      d,
      5,
      TRUE,
      log2(5),
      n_iter = limit,
      ret_sigma = TRUE,
      direct = direct
    )
  }
  gaussian <- function(limit, direct = FALSE) {
    calc_row_probabilities_parallel(
      d,
      1,
      2,
      n_iter = limit,
      ret_sigma = TRUE,
      direct = direct
    )
  }

  # First acceptable grid points for sigma and beta, respectively.
  expect_identical(smooth(64)$sigma, 27339 / 8192)
  expect_identical(gaussian(200)$sigma, 1 / sqrt(31499 / 131072))

  # Newton can converge within eight steps, but the bisection grid cannot.
  # Replay must recover the best skipped point and count the failure once.
  expect_identical(smooth(8)$sigma, 3.3125)
  expect_identical(gaussian(8)$sigma, 1 / sqrt(0.2421875))
  for (solve in list(smooth, gaussian)) {
    expect_equal(solve(8)$n_failures, 1)
    expect_equal(solve(8, TRUE)$n_failures, 0)
    expect_identical(solve(1, TRUE), solve(1))
  }

  weights <- smooth(8, TRUE)$matrix[-1]
  expect_lt(abs(sum(weights) - log2(5)), 1e-5)
  p <- gaussian(8, TRUE)$matrix[-1]
  expect_lt(abs(-sum(p * log(p)) - log(2)), 1e-5)
})

test_that("fitting and graph construction select the same bandwidths", {
  for (method in c("umap", "largevis")) {
    graph <- function(...) {
      similarity_graph(
        nn_method = nn,
        method = method,
        perplexity = 2,
        ret_extra = "sigma",
        n_threads = 1,
        verbose = FALSE,
        ...
      )
    }
    default <- graph()
    expect_identical(graph(bandwidth_solver = "compatible"), default)
    direct <- graph(bandwidth_solver = "direct")
    expect_false(identical(default$sigma, direct$sigma))
    expect_true(all(is.finite(direct$sigma) & direct$sigma > 0))

    # Use the same neighbors with a different thread count for fitting.
    largevis <- method == "largevis"
    output <- if (largevis) "P" else "fgraph"
    fits <- if (largevis) list(lvish) else list(umap, umap2, tumap)
    args <- list(
      X = iris10,
      nn_method = nn,
      n_neighbors = 4,
      bandwidth_solver = "direct",
      init = NULL,
      n_epochs = 0,
      n_threads = 2,
      ret_extra = c("sigma", output),
      verbose = FALSE
    )
    if (largevis) {
      args$perplexity <- 2
    }
    for (fit_method in fits) {
      fit <- do.call(fit_method, args)
      expect_identical(fit$sigma, direct$sigma)
      expect_identical(fit[[output]], direct$similarity_graph)
    }
  }
})

test_that("sparse training counts the implicit self in the bandwidth floor", {
  # Near ties activate the floor. No reverse edge affects the farthest weight.
  n <- 12L
  ids <- seq_len(n)
  d <- c(1, 1.0001, 1.0008)
  idx <- outer(ids - 1L, seq_along(d), function(i, j) (i + j) %% n + 1L)
  distances <- matrix(rep(d, each = n), n)
  dense <- list(idx = cbind(ids, idx), dist = cbind(0, distances))
  sparse <- Matrix::sparseMatrix(
    i = as.vector(idx),
    j = rep(ids, length(d)),
    x = as.vector(distances)
  )
  stored <- sparse
  diag(stored) <- 0.5
  sigma <- 1e-3 * mean(c(0, d))
  for (solver in c("compatible", "direct")) {
    graph <- function(neighbors) {
      similarity_graph(
        nn_method = neighbors,
        bandwidth_solver = solver,
        ret_extra = "sigma",
        n_threads = 0,
        verbose = FALSE
      )
    }
    reference <- graph(dense)
    expect_equal(reference$sigma, rep(sigma, n))
    expect_equal(reference$rho, rep(d[1], n))
    expect_equal(reference$similarity_graph[1, 4], exp((d[1] - d[3]) / sigma))
    expect_equal(graph(sparse), reference)
    expect_equal(graph(stored), reference)
    expect_equal(graph(Matrix::forceSymmetric(dmiris10z)), graph(dmiris10z))
  }
})

test_that("rectangular query graphs have no implicit self", {
  model <- fit_small_model(local_connectivity = 2)
  d <- c(1, 1.0001, 1.0002, 1.0008)
  dense <- list(idx = rbind(1:4), dist = matrix(d, 1))
  sparse <- Matrix::sparseMatrix(
    i = 1:4,
    j = rep(1L, 4),
    x = d,
    dims = c(nrow(iris10), 1L)
  )
  project <- function(neighbors) {
    umap_transform(
      model = model,
      nn_method = neighbors,
      ret_extra = c("sigma", "fgraph"),
      n_epochs = 0,
      n_threads = 0
    )
  }
  reference <- project(dense)
  expect_equal(reference$sigma, 1e-3 * mean(d))
  expect_equal(reference$fgraph[1, 1], 1)
  expect_equal(project(sparse), reference)
})

test_that("direct Newton preserves rows with tied distances", {
  # No interior solution when the target is below the tied minimum.
  tied <- nn
  tied$dist[, 2:4] <- 1
  for (method in c("umap", "largevis")) {
    graph <- function(solver) {
      similarity_graph(
        nn_method = tied,
        method = method,
        perplexity = 2,
        bandwidth_solver = solver,
        ret_extra = "sigma",
        verbose = FALSE
      )
    }
    expect_identical(graph("direct"), graph("compatible"))
  }
})

test_that("bandwidth_solver requires a single supported name", {
  for (solver in list(
    NULL,
    TRUE,
    NA_character_,
    "fast",
    c("direct", "compatible")
  )) {
    expect_error(
      similarity_graph(nn_method = nn, bandwidth_solver = solver),
      "bandwidth_solver"
    )
  }
})
