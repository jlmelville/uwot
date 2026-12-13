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
