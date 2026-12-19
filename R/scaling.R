# Scale X according to various strategies
scale_input <- function(X, scale_type, ret_model = FALSE, verbose = FALSE) {
  if (is.null(scale_type)) {
    scale_type <- "none"
  } else if (is.logical(scale_type)) {
    scale_type <- ifelse(scale_type, "scale", "none")
  } else if (tolower(scale_type) == "z") {
    scale_type <- "scale"
  }

  scale_type <- match.arg(
    tolower(scale_type),
    c("none", "scale", "range", "colrange", "maxabs")
  )
  if (is_sparse_matrix(X) && scale_type %in% c("scale", "maxabs")) {
    warning("Centering sparse features creates a dense matrix")
    X <- as.matrix(X)
  }
  switch(
    scale_type,
    range = {
      tsmessage("Range scaling X")
      min_X <- min(X)
      if (is_sparse_matrix(X) && min_X != 0) {
        stop("Range scaling sparse features requires a zero minimum")
      }
      X <- X - min_X

      max_X <- max(X)
      X <- scale_by_extent(X, max_X)

      if (ret_model) {
        attr(X, "scaled:range:min") <- min_X
        attr(X, "scaled:range:max") <- max_X
      }
    },
    colrange = {
      tsmessage("Column range scaling X")
      if (is_sparse_matrix(X)) {
        # apply() would materialize the entire dense feature matrix.
        bounds <- sparse_column_ranges(X)
        if (any(bounds[1, ] != 0)) {
          stop(
            "Column scaling sparse features requires a zero minimum in every column"
          )
        }
        min_X <- bounds[1, ]
        max_X <- bounds[2, ]
      } else {
        min_X <- apply(X, 2, min)
        max_X <- apply(X, 2, max) - min_X
      }
      X <- scale_by_colrange(X, min_X, max_X)

      if (ret_model) {
        attr(X, "scaled:colrange:min") <- min_X
        attr(X, "scaled:colrange:max") <- max_X
      }
    },
    maxabs = {
      tsmessage("Normalizing by max-abs")
      X <- base::scale(X, scale = FALSE)
      max_abs <- max(abs(X))
      X <- scale_by_extent(X, max_abs)

      if (ret_model) {
        attr(X, "scaled:maxabs") <- max_abs
      }
    },
    scale = {
      tsmessage("Scaling to zero mean and unit variance")

      varf <- function(x) {
        sum((x - sum(x) / length(x))^2)
      }
      non_zero_var_cols <- apply(X, 2, varf) >= .Machine$double.xmin

      if (!any(non_zero_var_cols)) {
        stop("Matrix has zero variance")
      }
      X <- X[, non_zero_var_cols, drop = FALSE]
      tsmessage("Kept ", ncol(X), " non-zero-variance columns")
      X <- base::scale(X, scale = TRUE)

      attr(X, "scaled:nzvcols") <- which(non_zero_var_cols)
    }
  )
  X
}

# Preserve block options and resolve positions against the pre-scaling columns.
remap_scaled_block <- function(block, positions) {
  if (is.list(block)) {
    unnamed <- if (is.null(names(block))) {
      seq_along(block)
    } else {
      names(block) == ""
    }
    block[unnamed] <- lapply(block[unnamed], remap_scaled_block, positions)
    return(block)
  }
  if (is.null(block)) {
    return(NULL)
  }
  mapped <- unname(positions[block])
  if (anyNA(mapped)) {
    stop("Unknown column in metric block")
  }
  if (any(mapped == 0L)) {
    stop("Metric block selects a zero-variance column")
  }
  if (is.character(block)) block else mapped
}

attr_to_scale_info <- function(X) {
  Xattr <- attributes(X)
  Xattr <- Xattr[startsWith(names(Xattr), "scaled:")]
  if (length(Xattr) == 0) {
    Xattr <- NULL
  }
  Xattr
}

apply_scaling <- function(X, scale_info, verbose = FALSE) {
  if (!is.null(scale_info[["scaled:range:min"]])) {
    tsmessage("Applying training data range scaling")
    X <- X - scale_info[["scaled:range:min"]]
    X <- scale_by_extent(X, scale_info[["scaled:range:max"]])
  } else if (!is.null(scale_info[["scaled:maxabs"]])) {
    tsmessage("Applying training data max-abs scaling")
    X <- scale(X, center = scale_info[["scaled:center"]], scale = FALSE)
    X <- scale_by_extent(X, scale_info[["scaled:maxabs"]])
  } else if (!is.null(scale_info[["scaled:colrange:min"]])) {
    tsmessage("Applying training data column range scaling")
    X <- scale_by_colrange(
      X,
      scale_info[["scaled:colrange:min"]],
      scale_info[["scaled:colrange:max"]]
    )
  } else {
    tsmessage("Applying training data column filtering/scaling")
    X <- X[, scale_info[["scaled:nzvcols"]], drop = FALSE]
    X <- scale(
      X,
      center = scale_info[["scaled:center"]],
      scale = scale_info[["scaled:scale"]]
    )
  }

  X
}

scale_by_extent <- function(X, extent) {
  if (extent == 0) {
    stop("Cannot scale data: the training scale factor is zero")
  }
  X / extent
}

sparse_column_ranges <- function(X) {
  counts <- diff(X@p)
  column_range <- function(j) {
    values <- X@x[X@p[j] + seq_len(counts[j])]
    if (counts[j] < nrow(X)) range(0, values) else range(values)
  }
  bounds <- vapply(seq_len(ncol(X)), column_range, numeric(2))
  colnames(bounds) <- colnames(X)
  bounds
}

scale_by_colrange <- function(X, minima, ranges) {
  if (methods::is(X, "dgCMatrix") && all(minima == 0)) {
    # Keep implicit zeros, including for queries in constant training columns.
    ranges[ranges == 0] <- Inf
    X@x <- X@x / rep.int(ranges, diff(X@p))
    X@factors <- list()
    return(X)
  }
  X <- sweep(X, 2, minima)
  constant <- ranges == 0
  if (any(constant)) {
    # A feature constant during training contributes zero for every query.
    X[, constant] <- 0
    ranges[constant] <- 1
  }
  sweep(X, 2, ranges, `/`)
}

# Remove scaling attributes from a matrix
# if the `scale` parameter is set then these attributes are assumed to have
# been applied by uwot's internals and the equivalent scaling will be applied
# to new data in umap_transform. However, these attributes could have been
# applied by manually scaling the data before running any code in uwot, in which
# case we should not save them as part of the model. This function is called
# before applying any other scaling
remove_scaling_attrs <- function(X) {
  uwot_attrs <- c(
    "scaled:range:min",
    "scaled:range:max",
    "scaled:colrange:min",
    "scaled:colrange:max",
    "scaled:maxabs",
    "scaled:nzvcols",
    "scaled:center",
    "scaled:scale"
  )
  attrs <- names(attributes(X))
  for (attr in attrs) {
    if (attr %in% uwot_attrs) {
      attributes(X)[[attr]] <- NULL
    }
  }
  X
}
