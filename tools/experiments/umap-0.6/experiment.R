# Run via run.py with a private install of the benchmark patch.
args <- commandArgs(trailingOnly = TRUE)
action <- args[1]
dataset <- args[2]
work <- args[3]
path <- function(suffix) file.path(work, paste0(dataset, "-", suffix, ".rds"))
suppressPackageStartupMessages(library(uwot))
stopifnot(identical(
  dirname(find.package("uwot")),
  normalizePath(Sys.getenv("R_LIBS_USER"))
))

if (action == "prepare") {
  if (dataset == "iris") {
    x <- as.matrix(iris[, 1:4])
    kn <- FNN::get.knn(x, k = 15)
    nn <- list(
      idx = cbind(seq_len(nrow(x)), kn$nn.index),
      dist = cbind(0, kn$nn.dist)
    )
    labels <- iris$Species
  } else {
    root <- Sys.getenv("DRNB_HOME", "~/dev/datasets")
    base <- file.path(
      root,
      "nn",
      paste0(dataset, ".16.euclidean.exact.torchknn.")
    )
    read_neighbors <- function(kind) {
      as.matrix(data.table::fread(
        paste0(base, kind, ".csv"),
        header = FALSE,
        nThread = 1
      ))
    }
    idx <- read_neighbors("idx")
    dist <- read_neighbors("dist")
    ids <- seq_len(nrow(idx))
    stopifnot(
      identical(dim(idx), c(70000L, 16L)),
      identical(dim(idx), dim(dist)),
      all(idx == floor(idx)),
      all(idx >= 0 & idx < length(ids)),
      all(idx[, 1] == ids - 1),
      all(is.finite(dist)),
      all(dist >= 0),
      all(dist[, -1] >= dist[, -16])
    )
    # The cache correctly identifies self but occasionally gives it nonzero distance.
    dist[, 1] <- 0
    storage.mode(idx) <- "integer"
    nn <- list(idx = idx + 1L, dist = dist)
    target <- read.csv(file.path(root, "data", paste0(dataset, "-target.csv")))
    stopifnot(identical(target$index, ids - 1L), !anyNA(target$class))
    labels <- target$class
  }
  saveRDS(nn, path("knn"), compress = FALSE)
  graph <- similarity_graph(
    nn_method = nn,
    n_neighbors = 16,
    n_threads = 4,
    verbose = FALSE
  )
  n <- nrow(nn$idx)
  stopifnot(nrow(graph) == n, all(diff(graph@p) > 0))
  set.seed(8101)
  init <- matrix(runif(2 * n, -10, 10), ncol = 2)
  set.seed(8102)
  query <- sort(sample.int(n, min(n, 4096L)))
  saveRDS(list(graph = graph, init = init), path("input"), compress = FALSE)
  saveRDS(
    list(query = query, truth = nn$idx[query, -1], labels = labels),
    path("neighbors"),
    compress = FALSE
  )
  cat(dataset, n, length(graph@x), "\n")
} else if (action == "prepare-dimensions") {
  ndim <- as.integer(args[4])
  stopifnot(ndim %in% c(3L, 10L))
  input <- readRDS(path("input"))
  n <- nrow(input$graph)
  set.seed(8101)
  init <- matrix(runif(n * ndim, -10, 10), nrow = n)
  stopifnot(identical(init[, 1:2], input$init))
  input$init <- init
  saveRDS(input, path(paste0("input-", ndim, "d")), compress = FALSE)
} else if (action == "prepare-spectral") {
  input <- readRDS(path("input"))
  ndim <- if (length(args) >= 4) as.integer(args[4]) else 2L
  stopifnot(ndim %in% c(2L, 3L, 10L))
  set.seed(8101)
  begin <- proc.time()[["elapsed"]]
  init <- withCallingHandlers(
    optimize_graph_layout(
      input$graph,
      init = "spectral",
      n_components = ndim,
      n_epochs = 0,
      verbose = TRUE
    ),
    message = function(m) {
      if (grepl("random initialization|uniform random", conditionMessage(m))) {
        stop("Spectral initialization fell back to random coordinates")
      }
    }
  )
  seconds <- proc.time()[["elapsed"]] - begin
  stopifnot(
    identical(dim(init), c(nrow(input$graph), ndim)),
    all(is.finite(init))
  )
  input$init <- init
  dest <- path(
    if (ndim == 2L) "spectral-input" else paste0("spectral-input-", ndim, "d")
  )
  saveRDS(input, dest, compress = FALSE)
  cat(seconds, tools::md5sum(dest), "\n")
} else if (action == "graph") {
  variant <- match.arg(args[4], c("current", "cached", "fused"))
  original <- uwot:::fuzzy_set_union
  union_s <- 0
  timed_union <- function(X, set_op_mix_ratio = 1) {
    stopifnot(set_op_mix_ratio == 1)
    force(X)
    start <- proc.time()[["elapsed"]]
    if (variant == "current") {
      result <- original(X, set_op_mix_ratio)
    } else {
      Xt <- Matrix::t(X)
      product <- X * Xt
      result <- Matrix::drop0(X + Xt - product)
    }
    union_s <<- union_s + proc.time()[["elapsed"]] - start
    result
  }
  profile_union <- length(args) == 4 || args[5] == "profile"
  if (profile_union) {
    assignInNamespace("fuzzy_set_union", timed_union, ns = "uwot")
  } else if (variant == "cached") {
    cached_union <- function(X, set_op_mix_ratio = 1) {
      stopifnot(set_op_mix_ratio == 1)
      Xt <- Matrix::t(X)
      product <- X * Xt
      Matrix::drop0(X + Xt - product)
    }
    assignInNamespace("fuzzy_set_union", cached_union, ns = "uwot")
  } else if (variant == "fused") {
    fused_union <- function(X, set_op_mix_ratio = 1) {
      uwot:::fused_union_cpp(X, Matrix::t(X), set_op_mix_ratio)
    }
    assignInNamespace("fuzzy_set_union", fused_union, ns = "uwot")
  }
  build <- function(nn) {
    similarity_graph(
      nn_method = nn,
      n_neighbors = 16,
      n_threads = 4,
      verbose = FALSE
    )
  }
  invisible(build(readRDS(file.path(work, "iris-knn.rds"))))
  nn <- readRDS(path("knn"))
  invisible(gc())
  union_s <- 0
  start <- proc.time()[["elapsed"]]
  result <- build(nn)
  graph_s <- proc.time()[["elapsed"]] - start
  artifact <- path(
    if (identical(args[5], "fused")) paste0("union-", variant) else "union"
  )
  saveRDS(result, artifact, compress = FALSE)
  cat(
    graph_s,
    if (profile_union) union_s else NA_real_,
    tools::md5sum(artifact),
    "\n"
  )
} else if (action == "fit") {
  method <- args[4]
  seed <- as.integer(args[5])
  epochs <- as.integer(args[6])
  threads <- as.integer(args[7])
  coefficients <- if (length(args) >= 9) {
    match.arg(args[9], c("exact", "lookup_both"))
  } else {
    method
  }
  rng <- if (method == "tau_profile") "tausworthe" else "pcg"
  Sys.unsetenv(c(
    "UWOT_BENCH_LUT",
    "UWOT_BENCH_RESEED",
    "UWOT_BENCH_ACCUMULATION"
  ))
  accumulation <- method %in% c("generic", "local_2d", "local_3d", "local_10d")
  if (accumulation) {
    Sys.setenv(UWOT_BENCH_ACCUMULATION = method)
  }
  if (coefficients == "lookup") {
    Sys.setenv(UWOT_BENCH_LUT = 1)
  } else if (coefficients == "lookup_both") {
    Sys.setenv(UWOT_BENCH_LUT = "both")
  }
  layout <- function(input, ne, nt, verbose = FALSE) {
    optimize_graph_layout(
      input$graph,
      init = input$init,
      n_components = ncol(input$init),
      n_epochs = ne,
      n_sgd_threads = nt,
      batch = TRUE,
      rng_type = rng,
      approx_pow = coefficients == "approx",
      verbose = verbose
    )
  }
  input_suffix <- if (length(args) >= 8) args[8] else "input"
  warm_suffix <- if (accumulation) {
    sub("^spectral-", "", input_suffix)
  } else {
    "input"
  }
  warm <- readRDS(file.path(work, paste0("iris-", warm_suffix, ".rds")))
  set.seed(8103)
  invisible(layout(warm, 8, threads, verbose = accumulation))
  input <- readRDS(path(input_suffix))
  if (method %in% c("pcg_profile", "tau_profile")) {
    Sys.setenv(UWOT_BENCH_RESEED = 1)
  }
  invisible(gc())
  set.seed(seed)
  begin <- proc.time()[["elapsed"]]
  embedding <- layout(input, epochs, threads)
  seconds <- proc.time()[["elapsed"]] - begin
  stopifnot(
    identical(dim(embedding), dim(input$init)),
    all(is.finite(embedding))
  )
  saveRDS(embedding, path("embedding"), compress = FALSE)
  cat(sprintf("%.6f\n", seconds))
} else if (action == "score") {
  ref <- readRDS(path("neighbors"))
  y <- readRDS(path("embedding"))
  idx <- FNN::get.knnx(y, y[ref$query, , drop = FALSE], k = 16)$nn.index
  nbr <- t(vapply(
    seq_along(ref$query),
    function(i) {
      head(idx[i, idx[i, ] != ref$query[i]], 15)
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
  purity <- mean(matrix(ref$labels[nbr], nrow(nbr)) == ref$labels[ref$query])
  options(digits = 10)
  # Fingerprint binary R doubles; file hash independent from timing and scoring.
  cat(recall(5), recall(15), purity, tools::md5sum(path("embedding")), "\n")
} else {
  stop("Unknown experiment action")
}
