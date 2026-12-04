# See the Kang experiment in README.md. Each fit runs in its own process.
args <- commandArgs(TRUE)
action <- args[1]
work <- args[2]
suppressPackageStartupMessages(library(uwot))
stopifnot(identical(
  dirname(find.package("uwot")),
  normalizePath(Sys.getenv("R_LIBS_USER"))
))
path <- function(name) file.path(work, paste0(name, ".rds"))

if (action == "prepare") {
  root <- Sys.getenv("DRNB_HOME", "~/dev/datasets")
  read_matrix <- function(file) {
    as.matrix(data.table::fread(
      file.path(root, file),
      header = FALSE,
      nThread = 1
    ))
  }
  nn <- "nn/kang.16.euclidean.exact.torchknn."
  tr <- "triplets/kang.5.1337."
  features <- read_matrix("data/kang-data.csv")
  n <- nrow(features)
  ids <- seq_len(n)
  idx <- read_matrix(paste0(nn, "idx.csv")) + 1
  dist <- read_matrix(paste0(nn, "dist.csv"))
  stopifnot(
    identical(dim(features), c(13999L, 100L)),
    identical(dim(idx), c(n, 16L)),
    identical(dim(dist), dim(idx)),
    all(idx == floor(idx)),
    all(idx >= 1 & idx <= n),
    all(idx[, 1] == ids),
    all(apply(idx, 1, anyDuplicated) == 0L),
    all(is.finite(dist)),
    all(dist >= 0),
    all(dist[, -1] >= dist[, -16])
  )
  storage.mode(idx) <- "integer"
  dist[, 1] <- 0
  triplets <- function(kind) {
    raw <- read_matrix(paste0(tr, kind, ".csv"))
    stopifnot(identical(dim(raw), c(10L * n, 1L)))
    matrix(raw, ncol = 10L, byrow = TRUE)
  }
  targets <- triplets("idx") + 1
  input_dist <- triplets("euclidean")
  stopifnot(all(targets == floor(targets)), all(targets >= 1 & targets <= n))
  for (j in 2:16) {
    actual <- sqrt(rowSums((features - features[idx[, j], , drop = FALSE])^2))
    stopifnot(all(abs(actual - dist[, j]) < 1e-4))
  }
  for (j in 1:10) {
    actual <- sqrt(rowSums(
      (features - features[targets[, j], , drop = FALSE])^2
    ))
    stopifnot(all(abs(actual - input_dist[, j]) < 1e-5))
  }
  odd <- seq(1, 9, 2)
  lhs <- as.vector(targets[, odd])
  rhs <- as.vector(targets[, odd + 1])
  origin <- rep(ids, 5)
  order <- as.vector(sign(input_dist[, odd] - input_dist[, odd + 1]))
  keep <- lhs != origin & rhs != origin & lhs != rhs & order != 0
  set.seed(8102)
  query <- sort(sample.int(n, 4096L))
  saveRDS(
    list(
      query = query,
      truth = idx[query, -1],
      origin = origin[keep],
      lhs = lhs[keep],
      rhs = rhs[keep],
      order = order[keep]
    ),
    path("reference"),
    compress = FALSE
  )

  graph <- similarity_graph(
    nn_method = list(idx = idx, dist = dist),
    n_neighbors = 16L,
    n_threads = 4L,
    verbose = FALSE
  )
  set.seed(8101)
  init <- withCallingHandlers(
    optimize_graph_layout(
      graph,
      init = "spectral",
      n_epochs = 0,
      verbose = TRUE
    ),
    message = function(m) {
      if (grepl("random initialization|uniform random", conditionMessage(m))) {
        stop("Spectral initialization fell back to random")
      }
    }
  )
  stopifnot(identical(dim(init), c(n, 2L)), all(is.finite(init)))
  saveRDS(list(graph = graph, init = init), path("input"), compress = FALSE)
  warm <- similarity_graph(
    as.matrix(iris[, 1:4]),
    n_neighbors = 16L,
    nn_method = "fnn",
    n_threads = 1L,
    verbose = FALSE
  )
  saveRDS(list(graph = warm, init = init[seq_len(nrow(warm)), ]), path("warm"))
  cat(length(graph@x), "memberships;", sum(keep), "eligible triplets\n")
} else if (action == "fit") {
  mode <- match.arg(args[3], c("exact", "lookup"))
  fit <- function(x, epochs) {
    optimize_graph_layout(
      x$graph,
      init = x$init,
      n_components = 2L,
      min_dist = 0.5,
      spread = 1,
      n_epochs = epochs,
      n_sgd_threads = 4L,
      batch = TRUE,
      rng_type = "pcg",
      approx_pow = if (mode == "lookup") "lookup" else FALSE,
      verbose = FALSE
    )
  }
  set.seed(8103)
  invisible(fit(readRDS(path("warm")), 8L))
  x <- readRDS(path("input"))
  invisible(gc())
  set.seed(as.integer(args[4]))
  start <- proc.time()[["elapsed"]]
  y <- fit(x, 200L)
  seconds <- proc.time()[["elapsed"]] - start
  stopifnot(identical(dim(y), dim(x$init)), all(is.finite(y)))
  saveRDS(y, path("embedding"), compress = FALSE)
  cat(seconds, "\n")
} else if (action == "score") {
  ref <- readRDS(path("reference"))
  y <- readRDS(path("embedding"))
  nbr <- FNN::get.knnx(y, y[ref$query, , drop = FALSE], k = 16L)$nn.index
  nbr <- t(vapply(
    seq_along(ref$query),
    function(i) {
      head(nbr[i, nbr[i, ] != ref$query[i]], 15L)
    },
    integer(15)
  ))
  recall <- function(k) {
    mean(vapply(
      seq_along(ref$query),
      function(i) {
        sum(nbr[i, seq_len(k)] %in% ref$truth[i, seq_len(k)]) / k
      },
      numeric(1)
    ))
  }
  d2 <- function(target) rowSums((y[ref$origin, ] - y[target, ])^2)
  predicted <- sign(d2(ref$lhs) - d2(ref$rhs))
  agreement <- mean((predicted == ref$order) + 0.5 * (predicted == 0))
  options(digits = 12)
  cat(
    recall(5),
    recall(15),
    agreement,
    sum(predicted == 0),
    length(predicted),
    "\n"
  )
} else {
  stop("Unknown action")
}
