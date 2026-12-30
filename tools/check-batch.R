# Keep the two distance reductions comparable even if the compiler can fuse
# multiply-adds in only one of them. This affects just the reference check.
include <- normalizePath(c("src", "inst/include"), winslash = "/")
Sys.setenv(
  PKG_CXXFLAGS = paste(Sys.getenv("PKG_CXXFLAGS"), "-ffp-contract=off"),
  PKG_CPPFLAGS = paste(
    Sys.getenv("PKG_CPPFLAGS"),
    "-DRCPP_NO_RTTI",
    paste0('-I"', include, '"', collapse = " ")
  )
)
Rcpp::sourceCpp("tools/check-batch.cpp")
set.seed(42, kind = "Mersenne-Twister")
check_tau_seeds()
check_approx_pow()
check_lookup(1.8956059, 0.80063784, 1)
check_lookup(1.5769435, 0.89506088, 2)
for (ndim in c(1L, 2L, 3L, 5L, 10L, 32L)) {
  set.seed(8101)
  start <- matrix(runif(ndim * 67L, -10, 10), nrow = ndim)
  start[, 2] <- start[, 1]
  for (threads in c(1L, 4L)) {
    message("Checking ", ndim, " components, ", threads, " threads")
    set.seed(41)
    check_batch(as.vector(start), ndim, threads)
  }
}
