# Exact graph checks, separate from timed children. Optional arguments are the
# benchmark scratch directory and dataset names with prepared kNN inputs.
suppressPackageStartupMessages(library(uwot))
stopifnot(identical(
  dirname(find.package("uwot")),
  normalizePath(Sys.getenv("R_LIBS_USER"))
))

check_union <- function(x) {
  for (mix in c(0, 0.35, 1)) {
    expected <- uwot:::fuzzy_set_union(x, mix)
    actual <- uwot:::fused_union_cpp(x, Matrix::t(x), mix)
    stopifnot(
      methods::validObject(actual),
      identical(actual, expected, num.eq = FALSE)
    )
  }
}

# Reciprocal weights differ, one-way edges include both orientations, and
# the diagonal, a stored zero, a product that underflows and an empty column
# exercise the output count and the subsequent fill.
x <- Matrix::sparseMatrix(
  i = c(1, 2, 3, 3, 4, 1, 4, 5, 2),
  j = c(2, 1, 2, 3, 1, 5, 5, 4, 4),
  x = c(.17, .63, .81, 1, .22, 0, 1e-200, 1e-200, .49),
  dims = c(6L, 6L),
  dimnames = list(letters[1:6], letters[1:6])
)
check_union(x)
check_union(Matrix::sparseMatrix(
  i = integer(),
  j = integer(),
  x = numeric(),
  dims = c(3L, 3L)
))

args <- commandArgs(trailingOnly = TRUE)
for (dataset in args[-1]) {
  path <- function(suffix) {
    file.path(args[1], paste0(dataset, "-", suffix, ".rds"))
  }
  nn <- readRDS(path("knn"))
  check_union(uwot:::smooth_knn_matrix(nn, n_threads = 4)$matrix)
  current <- readRDS(path("union-current"))
  for (method in c("cached", "fused")) {
    candidate <- readRDS(path(paste0("union-", method)))
    stopifnot(
      methods::validObject(candidate),
      identical(candidate, current, num.eq = FALSE)
    )
  }
  cat(
    dataset,
    nrow(current),
    "vertices,",
    length(current@x),
    "stored memberships\n"
  )
}
cat("Exact sparse graph checks passed\n")
