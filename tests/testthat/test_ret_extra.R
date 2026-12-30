library(uwot)

test_that("UMAP fits warn once and keep the requested outputs they support", {
  for (fit in list(umap, tumap, umap2)) {
    run <- function(extra) {
      fit(
        iris10,
        n_neighbors = 4,
        init = "random",
        n_epochs = 0,
        nn_method = "annoy",
        n_threads = 0,
        seed = 42,
        ret_extra = extra
      )
    }
    expect_warning(plain <- run("fgrpah"), "ret_extra.*fgrpah")
    expect_true(is.matrix(plain))
    expect_warning(
      mixed <- run(c("fgrpah", "P", "fgraph", "localr", "sigma")),
      "ret_extra.*fgrpah.*P"
    )
    expect_identical(mixed$embedding, plain)
    expect_s4_class(mixed$fgraph, "sparseMatrix")
    expect_equal(mixed$localr, mixed$sigma + mixed$rho)
    model <- run(c("model", "nn"))
    expect_true(is.list(model$nn_index))
    expect_length(model$nn, 1)
  }
})

test_that("model-only fits keep all search indexes without exporting neighbors", {
  fit <- function(extra = NULL) {
    fit_small_model(
      metric = list(euclidean = 1:2, cosine = 3:4),
      n_epochs = 5,
      seed = 42,
      ret_extra = extra
    )
  }
  model <- fit()
  with_nn <- fit("nn")
  expect_null(model[["nn"]])
  expect_named(with_nn$nn, c("euclidean", "cosine"))
  expect_identical(model$embedding, with_nn$embedding)

  query <- function(m) {
    umap_transform(ui10, m, n_epochs = 4, n_threads = 0, ret_extra = "nn")
  }
  expect_identical(query(model), query(with_nn))
})

test_that("projection ignores unknown names and exports each graph once", {
  model <- fit_small_model(batch = TRUE)
  project <- function(extra) {
    umap_transform(
      ui10[1:3, ],
      model,
      n_epochs = 0,
      n_threads = 0,
      ret_extra = extra
    )
  }
  expect_warning(plain <- project("fgrpah"), "ret_extra.*fgrpah")
  expect_named(plain, "embedding")
  expect_warning(
    mixed <- project(c("model", "P", "fgraph", "fgraph")),
    "ret_extra.*model.*P"
  )
  expect_identical(mixed, project("fgraph"))
  expect_equal(dim(mixed$fgraph), c(3, nrow(iris10)))
})

test_that("LargeVis fits use P and only Gaussian weights have bandwidths", {
  fit <- function(extra, kernel = "gauss") {
    lvish(
      iris10,
      perplexity = 3,
      kernel = kernel,
      n_epochs = 0,
      n_threads = 0,
      ret_extra = extra
    )
  }
  expect_warning(
    res <- fit(c("fgraph", "P", "sigma")),
    "ret_extra.*fgraph.*P"
  )
  expect_s4_class(res$P, "sparseMatrix")
  expect_length(res$sigma, nrow(iris10))
  expect_warning(
    knn <- fit(c("nn", "sigma"), "knn"),
    "ret_extra.*sigma.*knn"
  )
  expect_named(knn, c("embedding", "nn"))
  expect_warning(only <- fit("sigma", "knn"), "ret_extra.*sigma.*knn")
  expect_named(only, "embedding")
})

test_that("similarity_graph simplifies when no requested extras are available", {
  graph <- function(extra, method = "largevis", kernel = "gauss") {
    similarity_graph(
      iris10,
      method = method,
      kernel = kernel,
      perplexity = 3,
      n_neighbors = 4,
      n_threads = 0,
      ret_extra = extra
    )
  }
  expect_warning(bare <- graph("localr"), "ret_extra.*localr.*LargeVis")
  expect_identical(bare, graph(NULL))
  expect_warning(
    mixed <- graph(c("localr", "sigma", "typo")),
    "ret_extra.*localr.*typo"
  )
  expect_identical(mixed, graph("sigma"))
  expect_warning(
    equal <- graph(c("sigma", "localr"), kernel = "knn"),
    "ret_extra.*sigma.*localr.*knn"
  )
  expect_s4_class(equal, "sparseMatrix")
  expect_warning(
    radii <- graph(c("fgraph", "localr"), "umap"),
    "ret_extra.*fgraph"
  )
  expect_length(radii$localr, nrow(iris10))
})
