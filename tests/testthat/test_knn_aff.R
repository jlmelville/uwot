library(uwot)

# The final graph no longer exposes the order of tied neighbors.
test_that("sparse neighbor ordering preserves ties and empty columns", {
  distances <- Matrix::sparseMatrix(
    i = c(1, 2, 4, 1, 3),
    j = c(1, 1, 1, 3, 3),
    x = c(4, 2, 2, 3, 1),
    dims = c(4, 3)
  )
  ordered <- order_sparse(distances)
  expect_identical(ordered$p, c(0L, 3L, 3L, 5L))
  expect_identical(ordered$i, c(1, 3, 0, 2, 0))
  expect_identical(ordered$x, c(2, 2, 4, 1, 3))
  expect_identical(ordered$dims, dim(distances))
})

# Symmetrization hides a transposed graph and can fill empty columns.
test_that("directed affinities omit self by ID and store only nonzero edges", {
  idx <- cbind(c(3L, 1L, 2L), c(4L, 2L, 1L), 3:1, 3:1)
  weights <- cbind(c(0.4, 1, 0.3), c(0, 1, 0.2), c(1, 0.7, 0), c(0.6, 0, 0.8))
  expected <- Matrix::sparseMatrix(
    i = c(2, 4, 1, 3, 1, 4),
    j = c(1, 1, 2, 2, 3, 3),
    x = c(0.2, 0.8, 0.3, 0.7, 0.4, 0.6),
    dims = c(4, 4)
  )
  result <- directed_graph(idx, weights)
  expect_true(methods::validObject(result))
  expect_identical(result, expected)

  # Providers can repeat IDs even though supplied neighbor tables cannot.
  idx[3, 1] <- 3L
  expect_identical(
    directed_graph(idx, weights),
    directed_graph(idx + 0, weights)
  )
})

test_that("the LargeVis half-sum preserves sparse slots even after underflow", {
  # Exercise the smallest weight directly, independently of calibration.
  tiny <- .Machine$double.xmin * .Machine$double.eps
  p <- Matrix::sparseMatrix(
    i = c(1, 2, 3),
    j = c(2, 3, 2),
    x = c(tiny, 0.7, 0.1),
    dims = c(4, 4),
    dimnames = list(letters[1:4], letters[1:4])
  )
  result <- symmetrize(p)
  expect_true(methods::validObject(result))
  expect_true(identical(result, 0.5 * (p + Matrix::t(p)), num.eq = FALSE))
})

test_that("sparse graphs retain weights for each neighbor", {
  expected_sparse <- matrix(0, nrow = 10, ncol = 10)
  for (i in seq_len(nrow(nn$idx))) {
    for (j in seq_len(ncol(nn$idx))) {
      expected_sparse[i, nn$idx[i, j]] <- 2
    }
  }
  expected_sparse <- Matrix::drop0(expected_sparse)

  res <- nng_to_sparse(nn$idx, val = 2)
  expect_equal(res, expected_sparse)

  weights <- matrix(1:40, nrow = 10, byrow = TRUE)
  expected_sparse_mv <- matrix(0, nrow = 10, ncol = 10)
  for (i in seq_len(nrow(nn$idx))) {
    expected_sparse_mv[i, nn$idx[i, ]] <- weights[i, ]
  }
  expect_equal(
    nng_to_sparse(nn$idx, weights),
    Matrix::drop0(expected_sparse_mv)
  )
})

test_that("the knn kernel returns symmetric affinities", {
  res <- perplexity_similarities(iris10, 4, kernel = "knn", nn = nn)$matrix
  expected_sym_nn_graph <- matrix(0, nrow = 10, ncol = 10)
  o3 <- 1 / 3
  o6 <- 1 / 6
  expected_sym_nn_graph[1, c(5, 6, 8, 10)] <- c(o3, o6, o3, o6)
  expected_sym_nn_graph[2, c(3, 4, 9, 10)] <- c(o3, o6, o6, o3)
  expected_sym_nn_graph[3, c(2, 4, 7, 9, 10)] <- c(o3, o3, o3, o6, o6)
  expected_sym_nn_graph[4, c(2, 3, 7, 9, 10)] <- c(o6, o3, o6, o3, o3)
  expected_sym_nn_graph[5, c(1, 6, 7, 8)] <- c(o3, o6, o6, o3)
  expected_sym_nn_graph[6, c(1, 5, 8)] <- c(o6, o6, o6)
  expected_sym_nn_graph[7, c(3, 4, 5, 8)] <- c(o3, o6, o6, o6)
  expected_sym_nn_graph[8, c(1, 5, 6, 7, 10)] <- c(o3, o3, o6, o6, o6)
  expected_sym_nn_graph[9, c(2, 3, 4)] <- c(o6, o6, o3)
  expected_sym_nn_graph[10, c(1, 2, 3, 4, 8)] <- c(o6, o3, o6, o3, o6)

  expect_equal(sum(res), 10)
  expect_true(Matrix::isSymmetric(res))
  expect_equal(
    as.matrix(res),
    expected_sym_nn_graph,
    tolerance = 1e-7
  )
})
