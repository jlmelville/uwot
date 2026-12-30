test_that("lvish uses the Annoy tree count supplied in nn_args", {
  messages <- testthat::capture_messages(
    invisible(lvish(
      iris10,
      n_neighbors = 4,
      perplexity = 2,
      nn_method = "annoy",
      nn_args = list(n_trees = 3),
      n_threads = 0,
      n_epochs = 0,
      verbose = TRUE
    ))
  )

  expect_true(any(grepl("n_trees = 3$", trimws(messages))))
})

test_that("LargeVis validates the kernel before choosing a search width", {
  graph <- function(kernel, method = "largevis") {
    similarity_graph(
      iris10,
      method = method,
      kernel = kernel,
      perplexity = 2,
      n_threads = 0
    )
  }
  for (kernel in list("gaussian", "k", NA_character_, c("knn", "gauss"))) {
    expect_error(
      lvish(iris10, kernel = kernel, perplexity = 2, n_epochs = 0),
      "kernel must be"
    )
    expect_error(graph(kernel), "kernel must be")
  }
  expect_error(graph("gaussian", method = "L"), "kernel must be")
  expect_equal(graph("gauss", method = "L"), graph("gauss"))
})

test_that("supplied LargeVis kNN tables set their own width", {
  graph <- function(...) {
    similarity_graph(method = "largevis", kernel = "knn", n_threads = 0, ...)
  }
  # The default perplexity exceeds the size of this data set.
  expected <- graph(nn_method = nn, perplexity = ncol(nn$idx))
  expect_equal(graph(nn_method = nn), expected)
  fit <- lvish(
    NULL,
    nn_method = nn,
    kernel = "knn",
    init = NULL,
    n_epochs = 0,
    ret_extra = "P",
    n_threads = 0
  )
  expect_equal(fit$P, expected)
  expect_error(graph(X = iris10, perplexity = nrow(iris10)), "perplexity")
})
