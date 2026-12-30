stime <- function() {
  format(Sys.time(), "%T")
}

# message with a time stamp
# appears only if called from an environment where a logical verbose = TRUE
# OR force = TRUE
tsmessage <- function(
  ...,
  domain = NULL,
  appendLF = TRUE,
  force = FALSE,
  time_stamp = TRUE
) {
  verbose <- get0("verbose", envir = sys.parent())

  if (force || (!is.null(verbose) && verbose)) {
    msg <- ""
    if (time_stamp) {
      msg <- paste0(stime(), " ")
    }
    message(msg, ..., domain = domain, appendLF = appendLF)
    utils::flush.console()
  }
}

# pluralize("thread", 1) => "1 thread"
# pluralize("thread", 2) => "2 threads"
pluralize <- function(str, n, prefix = NULL, inc_num = TRUE) {
  if (n == 0) {
    return("")
  }
  ret <- paste0(str, ifelse(n != 1, "s", ""))
  if (inc_num) {
    ret <- paste0(n, " ", ret)
  }
  if (!is.null(prefix)) {
    ret <- paste0(prefix, " ", ret)
  }
  ret
}

# given a metric argument, returns a list containing:
# metrics - the input list with any members called "categorical" removed
# categoricals - a vector of the categorical ids
find_categoricals <- function(metrics) {
  res <- list(
    metrics = metrics
  )
  if (is.list(metrics)) {
    cat_pos <- grep("categorical", names(metrics))
    if (length(cat_pos) > 0) {
      cat_ids <- unlist(metrics[cat_pos])
      names(cat_ids) <- NULL
      res <- list(
        metrics = metrics[-cat_pos],
        categoricals = cat_ids
      )
    }
  }
  res
}

# Splits a list into its named and unnamed components:
# > lsplit_unnamed(list(1:10, pca_center = FALSE))
# $named
# $named$pca_center
# [1] FALSE
#
#
# $unnamed
# $unnamed[[1]]
#  [1]  1  2  3  4  5  6  7  8  9 10
lsplit_unnamed <- function(l) {
  lnames <- names(l)
  if (is.null(lnames)) {
    return(list(unnamed = l))
  }
  is_named <- lnames != ""
  nids <- which(is_named)
  uids <- which(!is_named)
  if (length(uids) == 0) {
    return(list(named = l[nids]))
  }

  list(
    named = l[nids],
    unnamed = l[uids]
  )
}

# Do work and update a progress bar
progress_for <- function(n, nchunks, fun) {
  message("0%   10   20   30   40   50   60   70   80   90   100%")
  message("[----|----|----|----|----|----|----|----|----|----|")
  remaining <- n
  chunk_end <- 0
  for (i in 1:nchunks) {
    chunk_start <- chunk_end + 1
    chunk_end <- chunk_start + round(remaining / (nchunks - i + 1)) - 1
    remaining <- remaining - (chunk_end - chunk_start + 1)
    fun(chunk_start, chunk_end)

    message("*", appendLF = FALSE)
    utils::flush.console()
  }
  message("|")
}

# Separate reductions avoid allocating a temporary vector the size of x.
has_infinite_values <- function(x) {
  length(x) > 0 && (!is.finite(min(x)) || !is.finite(max(x)))
}

check_input_values <- function(X) {
  if (is_sparse_matrix(X)) {
    if (!"x" %in% methods::slotNames(X)) {
      return(invisible(NULL))
    }
    X <- X@x
  }
  if (anyNA(X)) {
    stop("Missing values found in 'X'")
  }
  if (has_infinite_values(X)) {
    stop("Values in 'X' must be finite")
  }
}

is_finite_scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1 && is.finite(x)
}

check_nonnegative_scalar <- function(x, name) {
  if (!is_finite_scalar(x) || x < 0) {
    stop(name, " must be a finite non-negative number")
  }
}

check_positive_scalar <- function(x, name) {
  if (!is_finite_scalar(x) || x <= 0) {
    stop(name, " must be a finite positive number")
  }
}

use_direct_newton <- function(bandwidth_solver) {
  if (
    !is.character(bandwidth_solver) ||
      length(bandwidth_solver) != 1L ||
      !is.null(dim(bandwidth_solver)) ||
      !bandwidth_solver %in% c("compatible", "direct")
  ) {
    stop("bandwidth_solver must be 'compatible' or 'direct'")
  }
  bandwidth_solver == "direct"
}

match_uwot_method <- function(method) {
  match.arg(tolower(method), c("umap", "tumap", "largevis"))
}

check_largevis_kernel <- function(kernel, perplexity) {
  if (
    !is.character(kernel) ||
      length(kernel) != 1L ||
      !is.null(dim(kernel)) ||
      !kernel %in% c("gauss", "knn")
  ) {
    stop("kernel must be 'gauss' or 'knn'")
  }
  if (kernel == "gauss" && (!is_finite_scalar(perplexity) || perplexity < 1)) {
    stop("perplexity must be a finite number of at least 1")
  }
}

is_integer_scalar <- function(x) {
  is_finite_scalar(x) && abs(x) <= .Machine$integer.max && x == trunc(x)
}

check_n_neighbors <- function(x, n_vertices = Inf, name = "n_neighbors") {
  if (!is_integer_scalar(x) || x < 2) {
    stop(name, " must be an integer >= 2")
  }
  if (x > n_vertices) {
    stop(name, " cannot exceed the dataset size")
  }
}

check_dimension <- function(x, name) {
  if (!is_integer_scalar(x) || x < 1) {
    stop("'", name, "' must be a positive integer")
  }
}

resolve_search_threads <- function(x, name, verbose) {
  check_nonnegative_scalar(x, name)
  threads <- round(x)
  if (threads > .Machine$integer.max) {
    stop(name, " cannot exceed ", .Machine$integer.max, " after rounding")
  }
  if (threads != x) {
    tsmessage("Non-integer '", name, "' provided. Setting to ", threads)
  }
  as.integer(threads)
}

resolve_sgd_threads <- function(x, n_threads) {
  if (identical(x, "auto")) {
    x <- n_threads
  }
  if (!is_integer_scalar(x) || x < 0) {
    stop("n_sgd_threads must be a non-negative integer or 'auto'")
  }
  as.integer(x)
}

check_initial_embedding <- function(embedding, nr, nc) {
  if (!is.matrix(embedding) || nrow(embedding) != nr || ncol(embedding) != nc) {
    actual <- paste(dim(embedding), collapse = ", ")
    stop(sprintf(
      "Initial embedding has wrong dimensions, expected (%d, %d), got (%s)",
      nr,
      nc,
      actual
    ))
  }
  if (!is.numeric(embedding) || any(!is.finite(embedding))) {
    stop("Initial embedding coordinates must be finite numbers")
  }
}

is_sparse_matrix <- function(m) {
  methods::is(m, "sparseMatrix")
}

# Add the (named) values in l2 to l1.
# Use to override default values in l1 with user-supplied values in l2
lmerge <- function(l1, l2) {
  for (name in names(l2)) {
    l1[[name]] <- l2[[name]]
  }
  l1
}

range_scale <- function(x, min = 0, max = 1) {
  (x - min(x)) / (max(x) - min(x)) * (max - min) + min
}

is_installed <- function(pkgname) {
  requireNamespace(pkgname, quietly = TRUE)
  isNamespaceLoaded(pkgname)
}

is_win7 <- function() {
  sys_info <- Sys.info()
  sys_info[["sysname"]] == "Windows" &&
    strsplit(sys_info["release"], split = " ")$release[[1]] == "7"
}
