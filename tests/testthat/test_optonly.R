library(uwot)

test_that("approximate-power optimization updates the precomputed layout", {
  init <- cbind(seq_len(nrow(iris10)), rev(seq_len(nrow(iris10))))
  layout <- function(approx_pow) {
    umap(
      NULL,
      nn_method = nn,
      init = init,
      n_epochs = 10,
      seed = 42,
      n_threads = 0,
      batch = TRUE,
      approx_pow = approx_pow
    )
  }
  approx <- layout(TRUE)
  expect_ok_matrix(approx)
  expect_false(isTRUE(all.equal(
    as.numeric(dist(approx)),
    as.numeric(dist(init))
  )))
  expect_false(isTRUE(all.equal(approx, layout(FALSE))))
})

test_that("layout optimization reports non-finite coordinates from steep curves", {
  graph <- Matrix::sparseMatrix(i = 1:4, j = c(2, 1, 4, 3), x = 1)
  layout <- function(distance, mode) {
    optimize_graph_layout(
      graph,
      init = cbind(rep(c(0, distance), 2), 0),
      a = 1,
      b = 16,
      approx_pow = mode,
      negative_sample_rate = 0.5,
      n_epochs = 2
    )
  }
  # At separation 16, the squared distance raised to b exceeds float range.
  for (mode in list(FALSE, TRUE, "lookup")) {
    expect_true(all(is.finite(layout(1, mode))))
    expect_error(layout(16, mode), "non-finite embedding coordinates")
  }
})

test_that("parallel in-place fits publish completed epochs and final coordinates", {
  snapshots <- list()
  fit <- umap(
    NULL,
    nn_method = nn,
    init = "random",
    seed = 42,
    n_threads = 2,
    fast_sgd = TRUE,
    n_epochs = 5,
    epoch_callback = function(epoch, n_epochs, coords) {
      snapshots[[epoch]] <<- coords
    }
  )
  expect_length(snapshots, 5)
  expect_ok_matrix(fit)
  expect_false(identical(snapshots[[1]], snapshots[[5]]))
  centered <- scale(snapshots[[5]], center = TRUE, scale = FALSE)
  expect_identical(as.numeric(fit), as.numeric(centered))
})

test_that("batch fit and projection use column pointers without expanding sources", {
  # The extra per-edge allocation is invisible in the returned coordinates.
  local_mocked_bindings(edge_columns = function(...) stop("expanded sources"))
  model <- fit_small_model(NULL, nn_method = nn, n_epochs = 4, batch = TRUE)
  query <- lapply(nn, function(x) x[1:3, ])
  projected <- umap_transform(
    model = model,
    nn_method = query,
    n_epochs = 4,
    n_threads = 0,
    batch = TRUE
  )
  expect_ok_matrix(model$embedding)
  expect_ok_matrix(projected, nr = 3)
})

test_that("batch optimization visits every epoch across worker windows", {
  # More than two polling windows of edges, including with two workers.
  n <- 370L
  graph <- Matrix::Matrix(matrix(1, n, n), sparse = TRUE)
  diag(graph) <- 0
  set.seed(19)
  init <- matrix(rnorm(2 * n), n, 2)
  layout <- function(threads, rng) {
    epochs <- integer()
    set.seed(42)
    result <- optimize_graph_layout(
      graph,
      init = init,
      n_epochs = 3,
      batch = TRUE,
      n_sgd_threads = threads,
      rng_type = rng,
      epoch_callback = function(epoch, n_epochs, coords) {
        epochs <<- c(epochs, epoch)
        expect_ok_matrix(coords, nr = n)
      }
    )
    expect_equal(epochs, seq_len(3))
    result
  }
  for (rng in c("deterministic", "pcg")) {
    one <- layout(1, rng)
    expect_false(isTRUE(all.equal(as.vector(dist(one)), as.vector(dist(init)))))
    expect_identical(layout(2, rng), one)
  }
})

test_that("batch Tausworthe sampling is reproducible with two workers", {
  layout <- function() {
    umap(
      iris10,
      n_neighbors = 4,
      init = "random",
      n_epochs = 4,
      batch = TRUE,
      n_threads = 0,
      n_sgd_threads = 2,
      rng_type = "tausworthe",
      seed = 43
    )
  }
  embedding <- layout()
  expect_ok_matrix(embedding)
  expect_equal(layout(), embedding)
})

test_that("lookup coefficients are used in fitting and saved-model projection", {
  fit <- function(mode) {
    umap2(
      iris10,
      nn_method = "annoy",
      n_neighbors = 4,
      approx_pow = mode,
      n_epochs = 20,
      n_threads = 1,
      ret_model = TRUE,
      seed = 42,
      verbose = FALSE
    )
  }
  model <- fit("lookup")
  expect_identical(model$approx_pow, "lookup")
  expect_false(identical(model$embedding, fit(FALSE)$embedding))
  expect_false(identical(model$embedding, fit(TRUE)$embedding))
  query <- iris10[1:3, , drop = FALSE]
  project <- function(m) umap_transform(query, m, n_epochs = 12, seed = 37)
  expected <- project(model)
  archive <- tempfile()
  on.exit(unlink(archive), add = TRUE)
  save_uwot(model, archive, unload = TRUE)
  restored <- load_uwot(archive)
  on.exit(unload_uwot(restored), add = TRUE)
  expect_identical(project(restored), expected)
  restored$approx_pow <- FALSE
  expect_false(identical(project(restored), expected))
  expect_error(fit("other"), "approx_pow")
})
