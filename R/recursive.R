# Adapted from umap-learn 0.6.1, umap_.py and label_prop.py.
# Copyright (c) 2017 Leland McInnes. See inst/UMAP-LICENSE.txt.
recursive_base_size <- 1024L
recursive_ratio <- 4L

recursive_init <- function(X, V, a, b, n_epochs, verbose) {
  max_weight <- max(0, V@x)
  if (!is.finite(max_weight) || max_weight == 0 || min(V@x) < 0) {
    stop(
      "init = 'recursive' requires nonnegative finite weights and positive edges"
    )
  }
  # The Python initializer sees the active graph. Keep the original weights
  # for ret_extra, binary_edge_weights and the ordinary optimization path.
  if (is.null(n_epochs) || n_epochs <= 10) {
    n_epochs <- umap_epochs(nrow(V))
  }
  V@x[V@x < max_weight / n_epochs] <- 0
  graph <- Matrix::drop0(V)
  if (!isSymmetric(graph) || connected_components(graph)$n_components != 1) {
    stop(
      "init = 'recursive' requires a symmetric graph that stays connected ",
      "after pruning weak edges. Try init = 'spectral'"
    )
  }

  tsmessage("Initializing from recursive graph coarsening")
  n <- nrow(graph)
  rows <- if (n > 16384L) sort(sample.int(n, 16384L)) else seq_len(n)
  anchor <- recursive_anchor(X, rows)
  coords <- recursive_level(graph, graph, anchor, a, b, verbose = verbose)
  # Every level returns centered coordinates. A single flat axis is valid,
  # but the optimizer cannot separate a completely coincident start.
  if (all(coords == 0)) {
    stop(
      "Recursive initialization collapsed to a single point. Try init = 'spectral'"
    )
  }
  rownames(coords) <- rownames(X)
  coords
}

# One power iteration with eight oversamples. When there are more features
# than sampled observations, sketch the transpose as in randomized_svd.
recursive_anchor <- function(X, rows) {
  # Rounding before centering can erase all variation around a large offset.
  sample <- X[rows, , drop = FALSE]
  z <- sweep(sample, 2, colMeans(sample))
  wide <- ncol(z) > nrow(z)
  if (wide) {
    z <- t(z)
  }
  omega <- matrix(stats::rnorm(ncol(z) * 10L), nrow = ncol(z))
  q <- qr.Q(qr(z %*% crossprod(z, z %*% omega), LAPACK = TRUE))
  k <- min(2L, ncol(z))
  if (wide) {
    fit <- svd(crossprod(q, z), nu = 0, nv = k)
    u <- fit$v
  } else {
    fit <- svd(crossprod(q, z), nu = k, nv = 0)
    u <- q %*% fit$u
  }
  signs <- vapply(
    seq_len(k),
    function(j) {
      sign(u[which.max(abs(u[, j])), j])
    },
    numeric(1)
  )
  coords <- recursive_float(sweep(u, 2, fit$d[seq_len(k)] * signs, "*"))
  coords <- recursive_float(sweep(coords, 2, apply(coords, 2, min)))
  span <- apply(coords, 2, max)
  span[span == 0] <- 1
  coords <- recursive_float(10 * recursive_float(sweep(coords, 2, span, "/")))
  if (k == 1L) {
    coords <- cbind(coords, recursive_float(stats::runif(nrow(coords), 0, 10)))
  }
  sampled <- logical(nrow(X))
  sampled[rows] <- TRUE
  list(sampled = sampled, coords = coords)
}

# Carry only the means of sampled children. An empty group must not add
# a zero observation to its parent.
recursive_group_anchor <- function(membership, anchor) {
  groups <- membership[anchor$sampled, , drop = FALSE]
  count <- colSums(groups)
  sampled <- count > 0
  means <- groups[, sampled, drop = FALSE] %*% Diagonal(x = 1 / count[sampled])
  list(
    sampled = sampled,
    coords = recursive_float(as.matrix(crossprod(means, anchor$coords)))
  )
}

recursive_base <- function(graph, anchor, depth) {
  sampled <- anchor$sampled
  coords <- matrix(0, nrow(graph), 2)
  coords[sampled, ] <- anchor$coords
  if (any(!sampled)) {
    edges <- graph[sampled, !sampled, drop = FALSE]
    weight <- colSums(edges)
    estimates <- as.matrix(crossprod(edges, anchor$coords))
    estimates <- estimates / ifelse(weight == 0, 1, weight)
    if (any(weight == 0)) {
      estimates[weight == 0, ] <- rep(
        colMeans(anchor$coords),
        each = sum(weight == 0)
      )
    }
    coords[!sampled, ] <- recursive_float(estimates)
  }
  coords <- recursive_float(sweep(coords, 2, recursive_float(colMeans(coords))))
  span <- apply(coords, 2, function(x) {
    diff(stats::quantile(x, c(0.05, 0.95), names = FALSE))
  })
  span[span == 0] <- 1
  scale <- 3 * log10(nrow(graph)) * log2(depth + 1)
  recursive_float(sweep(coords, 2, scale / span, "*"))
}

# The partition uses normalized transitions, but subsequent aggregation
# needs the original summed edge mass, including edges inside a group.
recursive_transitions <- function(mass) {
  diag(mass) <- 0
  mass <- Matrix::drop0(mass)
  totals <- colSums(mass)
  directed <- mass %*% Diagonal(x = 1 / ifelse(totals == 0, 1, totals))
  reverse <- t(directed)
  graph <- methods::as(directed + reverse - directed * reverse, "generalMatrix")
  graph@x <- recursive_float(pmin(1, pmax(0, graph@x)))
  Matrix::drop0(graph)
}

# Spread hubs across equal-degree vertices instead of favoring early rows.
# Only a tie across the cutoff changes membership or consumes random draws.
recursive_hubs <- function(degree, k) {
  ranked <- order(-degree, method = "radix")
  hubs <- ranked[seq_len(k)]
  cutoff <- degree[ranked[k]]
  if (degree[ranked[k + 1L]] == cutoff) {
    tied <- degree[hubs] == cutoff
    hubs[tied] <- sample(which(degree == cutoff), sum(tied))
  }
  hubs
}

recursive_level <- function(
  graph,
  mass,
  anchor,
  a,
  b,
  verbose,
  depth = 1L,
  epochs = 50L,
  target = max(recursive_base_size, nrow(graph) %/% recursive_ratio)
) {
  n <- nrow(graph)
  if (n <= recursive_base_size) {
    return(recursive_base(graph, anchor, depth))
  }
  k <- min(target, n %/% 2L)
  tsmessage("Coarsening ", n, " vertices to ", k, " groups")
  hubs <- recursive_hubs(colSums(graph), k)
  seed <- as.integer(stats::runif(3, -2147483647, 2147483646))
  label <- recursive_labels(graph, hubs - 1L, seed, depth > 1L)
  membership <- sparseMatrix(
    i = seq_len(n),
    j = label + 1L,
    x = 1,
    dims = c(n, k)
  )
  reduced_mass <- crossprod(membership, mass %*% membership)
  reduced_graph <- recursive_transitions(reduced_mass)
  reduced_anchor <- recursive_group_anchor(membership, anchor)

  # Move each curve parameter toward one on descent. Only the reduced
  # graph is optimized here. The caller still owns the full-size fit.
  a <- a^0.25
  b <- b^0.25
  start <- recursive_level(
    reduced_graph,
    reduced_mass,
    reduced_anchor,
    a,
    b,
    verbose,
    depth + 1L,
    as.integer(epochs * sqrt(2)),
    k %/% recursive_ratio
  )
  layout <- recursive_fit(start, reduced_graph, a, b, epochs)
  recursive_expand(graph, label, layout, anchor)
}

recursive_fit <- function(start, graph, a, b, epochs) {
  n <- nrow(graph)
  # Projection order determines negative targets. Shuffling the sources
  # has no effect because Adam updates them together after each epoch.
  dirs <- matrix(stats::rnorm(2L * epochs), nrow = 2L)
  dirs <- sweep(dirs, 2, sqrt(colSums(dirs^2)), "/")
  key <- as.raw(sample.int(256L, 8L, replace = TRUE) - 1L)
  key[8] <- as.raw(bitwAnd(as.integer(key[8]), 127L))
  recursive_layout(
    start,
    graph,
    a,
    b,
    n %/% recursive_ratio > recursive_base_size,
    round(n / 2),
    dirs,
    key
  )
}

recursive_expand <- function(graph, label, layout, anchor) {
  own <- layout[label + 1L, , drop = FALSE]
  neighbors <- as.matrix(crossprod(graph, own)) / colSums(graph)
  expanded <- (own + neighbors) / 2
  center <- function(x) sweep(x, 2, colMeans(x))
  coords <- recursive_float(center(expanded))

  # Proper 2D Procrustes rotation, with no reflection or dilation.
  m <- crossprod(
    center(coords[anchor$sampled, , drop = FALSE]),
    center(anchor$coords)
  )
  a <- m[1, 1] + m[2, 2]
  b <- m[2, 1] - m[1, 2]
  radius <- sqrt(a * a + b * b)
  if (radius == 0) {
    return(coords)
  }
  rotation <- recursive_float(matrix(c(a, b, -b, a), 2) / radius)
  recursive_float(coords %*% rotation)
}
