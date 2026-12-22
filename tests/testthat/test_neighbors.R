library(uwot)
library(RSpectra)

i10nn4dist <- matrix(
  c(
    0,
    0.1414214,
    0.1732051,
    0.4690416,
    0,
    0.1732051,
    0.3000000,
    0.3316625,
    0,
    0.2449490,
    0.2645751,
    0.3000000,
    0,
    0.2449490,
    0.3000000,
    0.3162278,
    0,
    0.1414214,
    0.2236068,
    0.4582576,
    0,
    0.6164414,
    0.6164414,
    0.7000000,
    0,
    0.2645751,
    0.3316625,
    0.4242641,
    0,
    0.1732051,
    0.2236068,
    0.3316625,
    0,
    0.3000000,
    0.4358899,
    0.5099020,
    0,
    0.1732051,
    0.3162278,
    0.3162278
  ),
  nrow = 10,
  byrow = TRUE
)

i10nn4idx <- matrix(
  c(
    1,
    5,
    8,
    10,
    2,
    10,
    3,
    4,
    3,
    4,
    7,
    2,
    4,
    3,
    9,
    10,
    5,
    1,
    8,
    7,
    6,
    1,
    5,
    8,
    7,
    3,
    4,
    8,
    8,
    1,
    5,
    10,
    9,
    4,
    3,
    2,
    10,
    2,
    3,
    4
  ),
  nrow = 10,
  byrow = TRUE
)

test_that("exact neighbor searches agree for observations and distance matrices", {
  ## Test specialized functions
  res <- FNN_nn(iris10, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- dist_nn(diris10, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- sparse_nn(dmiris10z, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  sparse_to_tri <- function(m, lower = TRUE) {
    sm <- summary(m)
    if (lower) {
      subtri <- subset(sm, i >= j)
    } else {
      subtri <- subset(sm, i <= j)
    }

    Matrix::sparseMatrix(
      i = subtri$i,
      j = subtri$j,
      x = subtri$x,
      dims = dim(m)
    )
  }

  dmiris10zu <- sparse_to_tri(dmiris10z, lower = FALSE)
  res <- sparse_tri_nn(dmiris10zu, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  dmiris10zl <- sparse_to_tri(dmiris10z, lower = TRUE)
  res <- sparse_tri_nn(dmiris10zl, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  # Test overall function
  res <- find_nn(iris10, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- find_nn(diris10, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- find_nn(dmiris10z, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- find_nn(dmiris10zu, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])

  res <- find_nn(dmiris10zl, k = 4)
  expect_equal(res$dist, i10nn4dist, tolerance = 1e-6)
  expect_equal(res$idx[-6, ], i10nn4idx[-6, ])
})


test_that("serial and threaded Annoy Euclidean searches return reusable indexes", {
  # Test Annoy
  res <- annoy_nn(ui10, k = 4, n_threads = 0)
  expect_equal(res$idx, self_unn4$idx)
  expect_equal(
    res$dist,
    self_unn4$dist,
    tolerance = 1e-6
  )

  res <- annoy_nn(ui10, k = 4, n_threads = 0, ret_index = TRUE)
  expect_equal(res$idx, self_unn4$idx)
  expect_equal(
    res$dist,
    self_unn4$dist,
    tolerance = 1e-6
  )
  expect_true(!is.null(res$index))
  expect_type(res$index, "list")
  expect_s4_class(res$index$ann, "Rcpp_AnnoyEuclidean")
  expect_equal(res$index$metric, "euclidean")

  res <- annoy_nn(ui10, k = 4, n_threads = 1)
  expect_equal(res$idx, self_unn4$idx)
  expect_equal(
    res$dist,
    self_unn4$dist,
    tolerance = 1e-6
  )

  res <- annoy_nn(ui10, k = 4, n_threads = 1, ret_index = TRUE)
  expect_equal(res$idx, self_unn4$idx)
  expect_equal(
    res$dist,
    self_unn4$dist,
    tolerance = 1e-6
  )
  expect_true(!is.null(res$index))
  expect_type(res$index, "list")
  expect_s4_class(res$index$ann, "Rcpp_AnnoyEuclidean")
  expect_equal(res$index$metric, "euclidean")
})

test_that("Annoy returns the reference cosine neighbors", {
  cos_index <- matrix(
    c(
      1,
      2,
      7,
      3,
      2,
      1,
      7,
      3,
      3,
      6,
      4,
      7,
      4,
      3,
      5,
      7,
      5,
      8,
      4,
      3,
      6,
      3,
      9,
      4,
      7,
      3,
      1,
      4,
      8,
      5,
      4,
      3,
      9,
      6,
      10,
      3,
      10,
      9,
      6,
      3
    ),
    byrow = TRUE,
    ncol = 4,
    nrow = 10
  )

  # Cosine distances from HNSW
  cos_dist <- matrix(
    c(
      0,
      0.000131368637084961,
      0.00048297643661499,
      0.000737011432647705,
      0,
      0.000131368637084961,
      0.000680804252624512,
      0.000909507274627686,
      0,
      0.000168740749359131,
      0.000244021415710449,
      0.000422179698944092,
      0,
      0.000244021415710449,
      0.000383198261260986,
      0.000549376010894775,
      0,
      7.09891319274902e-05,
      0.000383198261260986,
      0.000682294368743896,
      0,
      0.000168740749359131,
      0.000265955924987793,
      0.000767052173614502,
      0,
      0.000422179698944092,
      0.00048297643661499,
      0.000549376010894775,
      0,
      7.09891319274902e-05,
      0.000611364841461182,
      0.000812351703643799,
      0,
      0.000265955924987793,
      0.00078284740447998,
      0.000819146633148193,
      0,
      0.00078284740447998,
      0.00160372257232666,
      0.00279802083969116
    ),
    byrow = TRUE,
    ncol = 4,
    nrow = 10
  )

  res <- annoy_nn(
    ui10,
    k = 4,
    n_threads = 0,
    ret_index = TRUE,
    metric = "cosine"
  )
  expect_equal(res$idx, cos_index)
  expect_angular_distances(res$dist, cos_dist)
  expect_true(!is.null(res$index))
  expect_type(res$index, "list")
  expect_s4_class(res$index$ann, "Rcpp_AnnoyAngular")
  expect_equal(res$index$metric, "cosine")
})


test_that("Annoy returns the reference correlation neighbors", {
  # Correlation distances from sklearn
  cor_index <- matrix(
    c(
      1,
      3,
      6,
      8,
      5,
      7,
      4,
      9,
      10,
      2,
      2,
      10,
      9,
      4,
      8,
      3,
      1,
      6,
      5,
      7,
      3,
      1,
      8,
      6,
      5,
      7,
      9,
      4,
      10,
      2,
      4,
      9,
      8,
      10,
      3,
      1,
      6,
      2,
      5,
      7,
      5,
      7,
      6,
      1,
      3,
      8,
      4,
      9,
      10,
      2,
      6,
      5,
      7,
      1,
      3,
      8,
      4,
      9,
      10,
      2,
      7,
      5,
      6,
      1,
      3,
      8,
      4,
      9,
      10,
      2,
      8,
      3,
      4,
      1,
      9,
      6,
      5,
      10,
      7,
      2,
      9,
      4,
      10,
      8,
      2,
      3,
      1,
      6,
      5,
      7,
      10,
      9,
      4,
      2,
      8,
      3,
      1,
      6,
      5,
      7
    ),
    byrow = TRUE,
    ncol = 10,
    nrow = 10
  )
  cor_dist <- matrix(
    c(
      0.00000000e+00,
      2.60889537e-05,
      4.13946853e-04,
      4.61852891e-04,
      6.52668500e-04,
      1.18880691e-03,
      1.83154822e-03,
      1.92335771e-03,
      3.44803882e-03,
      4.00133876e-03,
      0.00000000e+00,
      9.67144550e-04,
      1.45365862e-03,
      2.60336976e-03,
      2.88194472e-03,
      3.39291433e-03,
      4.00133876e-03,
      6.40810993e-03,
      7.76732119e-03,
      9.27944638e-03,
      0.00000000e+00,
      2.60889537e-05,
      3.95491414e-04,
      6.22703492e-04,
      9.38868047e-04,
      1.56232107e-03,
      1.64390757e-03,
      1.66652079e-03,
      3.01440442e-03,
      3.39291433e-03,
      0.00000000e+00,
      1.66690505e-04,
      4.54440488e-04,
      6.93152364e-04,
      1.66652079e-03,
      1.83154822e-03,
      2.16742062e-03,
      2.60336976e-03,
      3.28117923e-03,
      3.86063303e-03,
      0.00000000e+00,
      8.60443273e-05,
      1.16680316e-04,
      6.52668500e-04,
      9.38868047e-04,
      1.49684289e-03,
      3.28117923e-03,
      3.96913822e-03,
      6.23882524e-03,
      7.76732119e-03,
      0.00000000e+00,
      1.16680316e-04,
      2.77394147e-04,
      4.13946853e-04,
      6.22703492e-04,
      8.21174669e-04,
      2.16742062e-03,
      2.78434617e-03,
      4.73942264e-03,
      6.40810993e-03,
      1.11022302e-16,
      8.60443273e-05,
      2.77394147e-04,
      1.18880691e-03,
      1.56232107e-03,
      2.04787836e-03,
      3.86063303e-03,
      4.78602797e-03,
      7.27277830e-03,
      9.27944638e-03,
      0.00000000e+00,
      3.95491414e-04,
      4.54440488e-04,
      4.61852891e-04,
      5.93789371e-04,
      8.21174669e-04,
      1.49684289e-03,
      1.62634825e-03,
      2.04787836e-03,
      2.88194472e-03,
      0.00000000e+00,
      1.66690505e-04,
      2.60225275e-04,
      5.93789371e-04,
      1.45365862e-03,
      1.64390757e-03,
      1.92335771e-03,
      2.78434617e-03,
      3.96913822e-03,
      4.78602797e-03,
      0.00000000e+00,
      2.60225275e-04,
      6.93152364e-04,
      9.67144550e-04,
      1.62634825e-03,
      3.01440442e-03,
      3.44803882e-03,
      4.73942264e-03,
      6.23882524e-03,
      7.27277830e-03
    ),
    byrow = TRUE,
    ncol = 10,
    nrow = 10
  )

  res <- annoy_nn(
    iris10,
    k = 10,
    n_threads = 0,
    ret_index = TRUE,
    metric = "correlation"
  )
  expect_equal(res$idx, cor_index)
  expect_angular_distances(res$dist, cor_dist)
  expect_true(!is.null(res$index))
  expect_type(res$index, "list")
  expect_s4_class(res$index$ann, "Rcpp_AnnoyAngular")
  expect_equal(res$index$metric, "correlation")
})


test_that("hnsw gives correct euclidean neighbor results", {
  testthat::skip_if_not_installed("RcppHNSW")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0
    )
  iris10_hnsw <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "hnsw",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0
    )
  expect_equal(
    iris10_annoy$nn$euclidean$idx,
    iris10_hnsw$nn$euclidean$idx
  )
  expect_equal(
    iris10_annoy$nn$euclidean$dist,
    iris10_hnsw$nn$euclidean$dist,
    tolerance = 1e-7
  )

  iris10_transform_hnsw <-
    umap_transform(iris10, iris10_hnsw, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_hnsw$nn$euclidean$idx,
    iris10_transform_hnsw$nn$euclidean$idx,
    ignore_attr = "dimnames"
  )
  expect_equal(
    iris10_hnsw$nn$euclidean$dist,
    iris10_transform_hnsw$nn$euclidean$dist,
    ignore_attr = "dimnames"
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$euclidean$idx,
    iris10_transform_hnsw$nn$euclidean$idx
  )
  expect_equal(
    iris10_transform_annoy$nn$euclidean$dist,
    iris10_transform_hnsw$nn$euclidean$dist,
    tolerance = 1e-6
  )
})

test_that("hnsw gives correct cosine neighbor results", {
  testthat::skip_if_not_installed("RcppHNSW")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "cosine"
    )
  iris10_hnsw <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "hnsw",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "cosine"
    )
  expect_equal(
    iris10_annoy$nn$cosine$idx,
    iris10_hnsw$nn$cosine$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$cosine$dist,
    iris10_hnsw$nn$cosine$dist
  )

  iris10_transform_hnsw <-
    umap_transform(iris10, iris10_hnsw, n_epochs = 0, ret_extra = c("nn"))
  expect_angular_self_query(
    iris10_hnsw$nn$cosine,
    iris10_transform_hnsw$nn$cosine
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$cosine$idx,
    iris10_transform_hnsw$nn$cosine$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$cosine$dist,
    iris10_transform_hnsw$nn$cosine$dist
  )
})

test_that("HNSW distances stay nonnegative for duplicate observations", {
  skip_if_not_installed("RcppHNSW")
  set.seed(17)
  x <- matrix(rnorm(300), 30, 10)
  x <- rbind(x, x, x)
  for (metric in c("cosine", "correlation")) {
    m <- fit_small_model(
      x,
      nn_method = "hnsw",
      metric = metric,
      ret_nn = TRUE,
      ret_extra = "fgraph"
    )
    training <- m$nn[[1]]
    expect_true(all(training$dist >= 0))
    expect_false(any(apply(training$dist, 1, is.unsorted)))
    expect_true(all(query_neighbors(m, x)$dist >= 0))
    replay <- similarity_graph(NULL, nn_method = training, n_threads = 0)
    expect_equal(replay, m$fgraph)
  }
})

test_that("hnsw gives correct correlation neighbor results", {
  testthat::skip_if_not_installed("RcppHNSW")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  iris10_hnsw <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "hnsw",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  expect_equal(
    iris10_annoy$nn$correlation$idx,
    iris10_hnsw$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$correlation$dist,
    iris10_hnsw$nn$correlation$dist
  )

  iris10_transform_hnsw <-
    umap_transform(iris10, iris10_hnsw, n_epochs = 0, ret_extra = c("nn"))
  expect_angular_self_query(
    iris10_hnsw$nn$correlation,
    iris10_transform_hnsw$nn$correlation
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$correlation$idx,
    iris10_transform_hnsw$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$correlation$dist,
    iris10_transform_hnsw$nn$correlation$dist
  )
})

test_that("hnsw gives correct correlation neighbor results and multiple threads", {
  testthat::skip_if_not_installed("RcppHNSW")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  iris10_hnsw <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "hnsw",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation",
      n_threads = 2
    )
  expect_equal(
    iris10_annoy$nn$correlation$idx,
    iris10_hnsw$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$correlation$dist,
    iris10_hnsw$nn$correlation$dist
  )

  iris10_transform_hnsw <-
    umap_transform(
      iris10,
      iris10_hnsw,
      n_epochs = 0,
      ret_extra = c("nn"),
      n_threads = 2
    )
  expect_angular_self_query(
    iris10_hnsw$nn$correlation,
    iris10_transform_hnsw$nn$correlation
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$correlation$idx,
    iris10_transform_hnsw$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$correlation$dist,
    iris10_transform_hnsw$nn$correlation$dist
  )
})

# rnndescent

test_that("nndescent gives correct euclidean neighbor results", {
  testthat::skip_if_not_installed("rnndescent")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0
    )
  iris10_nnd_no_model <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "nndescent",
      ret_extra = c("nn"),
      ret_model = FALSE,
      n_epochs = 0
    )
  expect_equal(
    iris10_annoy$nn$euclidean$idx,
    iris10_nnd_no_model$nn$euclidean$idx
  )
  expect_equal(
    iris10_annoy$nn$euclidean$dist,
    iris10_nnd_no_model$nn$euclidean$dist,
    tolerance = 1e-7
  )

  iris10_nnd <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "nndescent",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0
    )
  expect_equal(
    iris10_annoy$nn$euclidean$idx,
    iris10_nnd$nn$euclidean$idx
  )
  expect_equal(
    iris10_annoy$nn$euclidean$dist,
    iris10_nnd$nn$euclidean$dist,
    tolerance = 1e-7
  )

  iris10_transform_nnd <-
    umap_transform(iris10, iris10_nnd, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_nnd$nn$euclidean$idx,
    iris10_transform_nnd$nn$euclidean$idx,
    ignore_attr = "dimnames"
  )
  expect_equal(
    iris10_nnd$nn$euclidean$dist,
    iris10_transform_nnd$nn$euclidean$dist,
    ignore_attr = "dimnames"
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$euclidean$idx,
    iris10_transform_nnd$nn$euclidean$idx
  )
  expect_equal(
    iris10_transform_annoy$nn$euclidean$dist,
    iris10_transform_nnd$nn$euclidean$dist,
    tolerance = 1e-6
  )
})

test_that("nndescent gives correct cosine neighbor results", {
  testthat::skip_if_not_installed("rnndescent")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "cosine"
    )
  iris10_nnd <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "nndescent",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "cosine"
    )
  expect_equal(
    iris10_annoy$nn$cosine$idx,
    iris10_nnd$nn$cosine$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$cosine$dist,
    iris10_nnd$nn$cosine$dist
  )

  iris10_transform_nnd <-
    umap_transform(iris10, iris10_nnd, n_epochs = 0, ret_extra = c("nn"))
  expect_angular_self_query(
    iris10_nnd$nn$cosine,
    iris10_transform_nnd$nn$cosine
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$cosine$idx,
    iris10_transform_nnd$nn$cosine$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$cosine$dist,
    iris10_transform_nnd$nn$cosine$dist
  )
})

test_that("nndescent gives correct correlation neighbor results", {
  testthat::skip_if_not_installed("rnndescent")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  iris10_nnd <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "nndescent",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  expect_equal(
    iris10_annoy$nn$correlation$idx,
    iris10_nnd$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$correlation$dist,
    iris10_nnd$nn$correlation$dist
  )

  iris10_transform_nnd <-
    umap_transform(iris10, iris10_nnd, n_epochs = 0, ret_extra = c("nn"))
  expect_angular_self_query(
    iris10_nnd$nn$correlation,
    iris10_transform_nnd$nn$correlation
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$correlation$idx,
    iris10_transform_nnd$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$correlation$dist,
    iris10_transform_nnd$nn$correlation$dist
  )
})

test_that("nndescent gives correct correlation neighbor results and multiple threads", {
  testthat::skip_if_not_installed("rnndescent")
  iris10_annoy <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "annoy",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation"
    )
  iris10_nnd <-
    umap(
      iris10,
      n_neighbors = 4,
      nn_method = "nndescent",
      ret_extra = c("nn"),
      ret_model = TRUE,
      n_epochs = 0,
      metric = "correlation",
      n_threads = 2
    )
  expect_equal(
    iris10_annoy$nn$correlation$idx,
    iris10_nnd$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_annoy$nn$correlation$dist,
    iris10_nnd$nn$correlation$dist
  )

  iris10_transform_nnd <-
    umap_transform(
      iris10,
      iris10_nnd,
      n_epochs = 0,
      ret_extra = c("nn"),
      n_threads = 2
    )
  expect_angular_self_query(
    iris10_nnd$nn$correlation,
    iris10_transform_nnd$nn$correlation
  )

  iris10_transform_annoy <-
    umap_transform(iris10, iris10_annoy, n_epochs = 0, ret_extra = c("nn"))
  expect_equal(
    iris10_transform_annoy$nn$correlation$idx,
    iris10_transform_nnd$nn$correlation$idx
  )
  expect_angular_distances(
    iris10_transform_annoy$nn$correlation$dist,
    iris10_transform_nnd$nn$correlation$dist
  )

  model_with_args <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE,
    ret_extra = c("nn"),
    nn_method = "nndescent",
    nn_args = list(
      init = "rand",
      prune_reverse = TRUE,
      epsilon = 0.0
    )
  )
  expect_equal(
    model_with_args$nn_args,
    list(
      init = "rand",
      prune_reverse = TRUE,
      epsilon = 0
    )
  )
})

test_that("Annoy keeps integer IDs in fits and queries with duplicate rows", {
  x <- rbind(iris10, iris10[1:2, ])
  for (threads in c(0, 2)) {
    model <- umap(
      x,
      nn_method = "annoy",
      n_neighbors = 4,
      n_threads = threads,
      init = "random",
      n_epochs = 0,
      ret_model = TRUE,
      ret_nn = TRUE
    )
    idx <- model$nn[[1]]$idx
    expect_type(idx, "integer")
    expect_equal(unname(idx[, 1]), seq_len(nrow(x)))
    query <- umap_transform(
      x,
      model,
      n_threads = threads,
      n_epochs = 0,
      ret_extra = "nn"
    )
    expect_type(query$nn[[1]]$idx, "integer")
  }
})

test_that("Annoy fitting and projection forward grain_size to the search", {
  search <- annoy_search_parallel_cpp
  seen <- numeric()
  local_mocked_bindings(annoy_search_parallel_cpp = function(..., grain_size) {
    seen <<- c(seen, grain_size)
    search(..., grain_size = grain_size)
  })
  model <- umap(
    ui10,
    nn_method = "annoy",
    n_neighbors = 4,
    n_threads = 2,
    grain_size = 77,
    init = "random",
    n_epochs = 0,
    ret_model = TRUE,
    ret_nn = TRUE
  )
  query <- umap_transform(
    ui10,
    model,
    n_threads = 2,
    grain_size = 77,
    n_epochs = 0,
    ret_extra = "nn"
  )
  expect_equal(seen, c(77, 77))
  expect_equal(model$nn[[1]]$idx, query$nn[[1]]$idx, ignore_attr = "dimnames")
})

test_that("Annoy reports self hits only for verbose searches", {
  # Exercise the default backend options without an explicit nn_args list.
  search <- function(verbose) {
    find_nn(iris10, k = 4, method = "annoy", n_threads = 0, verbose = verbose)
  }
  expect_silent(quiet <- search(FALSE))
  messages <- capture.output(loud <- search(TRUE), type = "message")
  expect_true(any(grepl("Annoy self-hit rate = 100%", messages, fixed = TRUE)))
  expect_identical(loud$idx, quiet$idx)
})

test_that("training duplicates preserve self identity and LargeVis probability mass", {
  x <- cbind(c(0, 0, 1, 3), 0)
  methods <- c("fnn", "annoy", if (is_installed("RcppHNSW")) "hnsw")
  for (backend in c("matrix", methods)) {
    res <- similarity_graph(
      if (backend == "matrix") dist(x) else x,
      nn_method = backend,
      method = "largevis",
      n_neighbors = 4,
      perplexity = 2,
      n_threads = 0,
      ret_extra = "nn",
      verbose = FALSE
    )
    idx <- res$nn[[1]]$idx
    expect_equal(as.integer(idx[, 1]), 1:4)
    expect_true(all(apply(idx, 1, anyDuplicated) == 0))
    expect_equal(sum(res$similarity_graph), 4)
  }
})

test_that("supplied neighbors have distinct IDs and ordered, finite distances", {
  graph <- function(x) {
    similarity_graph(NULL, nn_method = x, n_threads = 0, verbose = FALSE)
  }
  repeated <- nn
  repeated$idx[3, 4] <- repeated$idx[3, 2]
  expect_error(graph(list(nn, repeated)), "block 2.*row 3.*duplicate")
  expect_error(fit_small_model(y = repeated), "row 3.*duplicate")
  expect_error(
    umap_transform(
      model = fit_small_model(),
      nn_method = repeated,
      n_threads = 0
    ),
    "row 3.*duplicate"
  )
  for (value in c(-1, Inf)) {
    bad <- nn
    bad$dist[2, 2] <- value
    expect_error(graph(bad), "row 2.*finite and non-negative")
    sparse <- Matrix::sparseMatrix(i = 1:3, j = c(3, 1, 2), x = c(1, value, 1))
    expect_error(graph(sparse), "finite and non-negative")
  }
  unordered <- nn
  unordered$dist[1, 3] <- unordered$dist[1, 4] + 1
  expect_error(graph(unordered), "row 1.*non-decreasing")

  # Distinct observations may coincide. Old HNSW output can round below zero.
  tied <- nn
  tied$dist[1, 2:3] <- 0
  rounded <- tied
  rounded$dist[1, 2] <- -2^-22
  expect_equal(graph(rounded), graph(tied))
  expect_lt(rounded$dist[1, 2], 0)
})

test_that("self-distance roundoff leaves nonself neighbors and calibration intact", {
  baseline <- nn
  rounded <- nn
  rounded$dist[1, 1] <- 2^-24
  rounded$dist[2, 2] <- baseline$dist[2, 2] <- 2^-23
  corrected <- self_first(rounded)
  expect_equal(corrected, baseline)
  graph <- function(g) {
    similarity_graph(
      NULL,
      nn_method = g,
      n_threads = 0,
      ret_extra = "sigma",
      verbose = FALSE
    )
  }
  expect_equal(graph(corrected), graph(baseline))
})

test_that("triangular distance storage ignores explicit zeros in either triangle", {
  s <- Matrix::sparseMatrix(
    i = c(2, 3, 4, 3, 4, 4),
    j = c(1, 1, 1, 2, 2, 3),
    x = c(0, 1, 3, 2, 4, 5),
    dims = c(4, 4),
    triangular = TRUE
  )
  ref <- sparse_tri_nn(Matrix::drop0(s), 2)
  expect_equal(ref$idx[, 2], c(3, 3, 1, 1))
  expect_equal(sparse_tri_nn(s, 2), ref)
  expect_equal(sparse_tri_nn(Matrix::t(s), 2), ref)
})

test_that("a stored diagonal never counts as a nonself distance", {
  d <- dmiris10z
  Matrix::diag(d) <- 1e-8
  expect_equal(sparse_nn(d, 4), sparse_nn(dmiris10z, 4))
})

test_that("verbose serial Annoy indexes and queries every row across progress chunks", {
  rows <- seq_len(53L)
  x <- cbind(rows, rev(rows))
  model <- suppressMessages(umap(
    x,
    nn_method = "annoy",
    n_neighbors = 4,
    init = "random",
    n_epochs = 0,
    n_threads = 0,
    ret_model = TRUE,
    verbose = TRUE
  ))
  on.exit(unload_uwot(model, cleanup = FALSE))
  q <- suppressMessages(umap_transform(
    x[rev(rows), , drop = FALSE],
    model,
    n_epochs = 0,
    n_threads = 0,
    ret_extra = "nn",
    verbose = TRUE
  ))
  expect_equal(unname(q$nn[[1]]$idx[, 1]), rev(rows))
})

test_that("sparse training distances must supply enough nonself neighbors", {
  distances <- Matrix::sparseMatrix(i = 1:2, j = 2:1, x = 1, dims = c(6, 6))
  expect_error(
    umap(
      distances,
      n_neighbors = 3,
      init = "random",
      n_epochs = 0,
      n_threads = 0
    ),
    "only 1 defined distances"
  )
})
