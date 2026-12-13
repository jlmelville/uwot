#' Save or Load a Model
#'
#' Save a UMAP model to a file or restore it for use with
#' \code{\link{umap_transform}}.
#'
#' @details Only load models from sources you trust. Loading extracts the
#'   archive and restores R objects with \code{\link{readRDS}}. Using these
#'   objects can run R code. Compressed files can require much more temporary
#'   disk space and memory than the size of the archive suggests.
#'
#'   Models fitted with precomputed neighbors and no search index can be
#'   saved with \code{\link{saveRDS}} and restored with \code{\link{readRDS}}.
#'   Supply query neighbors to \code{\link{umap_transform}} after restoring.
#'
#'   If any model file (such as a neighbor index) is 8 GiB or larger,
#'   saving and loading the archive requires GNU tar or bsdtar. uwot looks for
#'   these tools on the system, including the tar supplied with Windows.
#' @param model a UMAP model created by \code{\link{umap}}.
#' @param file name of the file where the model is to be saved or read from.
#' @param unload if \code{TRUE}, unload all nearest neighbor indexes for the
#'   model. The \code{model} will no longer be valid for use in
#'   \code{\link{umap_transform}} and the temporary working directory used
#'   during model saving will be deleted. You will need to reload the model with
#'   \code{load_uwot} to use the model. If \code{FALSE}, then the model can be
#'   re-used without reloading, but you must manually unload the NN index when
#'   you are finished using it if you want to delete the temporary working
#'   directory. To unload manually, use \code{\link{unload_uwot}}. The absolute
#'   path of the working directory is found in the \code{mod_dir} item of the
#'   return value.
#' @param verbose if \code{TRUE}, log information to the console.
#' @return \code{model} with one extra item: \code{mod_dir}, which contains the
#'   path to the working directory. If \code{unload = FALSE} then this directory
#'   still exists after this function returns, and can be cleaned up with
#'   \code{\link{unload_uwot}}. If you don't care about cleaning up this
#'   directory, or \code{unload = TRUE}, then you can ignore the return value.
#' @examples
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{load_uwot}}, \code{\link{unload_uwot}}
#' @export
save_uwot <- function(model, file, unload = FALSE, verbose = FALSE) {
  with_archive_locale(file, save_uwot_model(model, file, unload, verbose))
}

save_uwot_model <- function(model, file, unload, verbose) {
  if (!all_nn_indices_are_loaded(model)) {
    stop("cannot save: NN index is unloaded")
  }

  wd <- getwd()
  if (!dir.exists(dirname(file))) {
    stop(
      "Cannot save model archive: destination directory does not exist: ",
      dirname(file),
      call. = FALSE
    )
  }
  model_file <- abspath(file)
  if (file.exists(model_file)) {
    stop("model file ", model_file, " already exists")
  }

  mod_dir <- enc2utf8(tempfile(pattern = "dir"))
  uwot_dir <- file.path(mod_dir, "uwot")
  if (!dir.create(uwot_dir, recursive = TRUE)) {
    stop("Cannot create temporary model directory: ", mod_dir)
  }
  archive <- tempfile(pattern = ".uwot-", tmpdir = dirname(model_file))
  saved_annoy <- list()
  saved <- FALSE
  on.exit({
    setwd(wd)
    unlink(archive)
    if (!saved) {
      unlink(mod_dir, recursive = TRUE)
      # On Windows a live Annoy index can still map a staging file.
      for (path in names(saved_annoy)) {
        if (file.exists(path)) {
          remember_annoy_backing(saved_annoy[[path]], path, mod_dir)
        }
      }
    }
  })

  # save model file to tempdir/uwot/model
  model_tmpfname <- file.path(uwot_dir, "model")
  metadata <- model
  metadata$nn_index <- NULL
  metadata$mod_dir <- NULL
  saveRDS(metadata, file = model_tmpfname)

  # save each nn index inside tempdir/uwot/model
  indices <- model_nn_indices(model)
  for (i in seq_along(indices)) {
    nn_index <- indices[[i]]
    if (
      startsWith(nn_index$type, "annoy") ||
        startsWith(nn_index$type, "hnsw")
    ) {
      nn_tmpfname <- file.path(uwot_dir, paste0("nn", i))
      nn_meta_tmpfname <- file.path(uwot_dir, paste0("nn-meta", i))
      if (startsWith(nn_index$type, "annoy")) {
        annoy_save(nn_index$ann, nn_tmpfname)
        release_annoy_backing(annoy_backing(nn_index$ann), unload = FALSE)
        saved_annoy[[nn_tmpfname]] <- nn_index$ann
      } else {
        nn_index$ann$save(nn_tmpfname)
        if (!hnsw_index_complete(nn_tmpfname)) {
          stop("Could not save nearest neighbor index: ", nn_tmpfname)
        }
      }

      # save metadata wrapper around the index separately
      meta_data <- nn_index
      meta_data$ann <- NULL
      saveRDS(meta_data, file = nn_meta_tmpfname)
    } else if (startsWith(nn_index$type, "nndescent")) {
      nn_tmpfname <- file.path(uwot_dir, paste0("nn", i))
      saveRDS(nn_index, file = nn_tmpfname)
    } else {
      stop("unsupported nn index type: ", model$nn_index$type)
    }
  }

  setwd(mod_dir)
  status <- tryCatch(
    write_model_archive(archive),
    error = function(e) {
      stop(
        "Could not create model archive ",
        model_file,
        ": ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  setwd(wd)
  if (status != 0L) {
    stop(
      "Could not create model archive ",
      model_file,
      ": tar exited with status ",
      status,
      ". See tar output for details.",
      call. = FALSE
    )
  }
  if (file.exists(model_file)) {
    stop("model file ", model_file, " already exists")
  }
  renamed <- tryCatch(file.rename(archive, model_file), warning = function(w) {
    stop(
      "Could not rename temporary archive to ",
      model_file,
      ": ",
      conditionMessage(w),
      call. = FALSE
    )
  })
  if (!renamed) {
    stop(
      "Could not rename temporary archive ",
      archive,
      " to ",
      model_file,
      call. = FALSE
    )
  }
  saved <- TRUE
  if (!is.null(model$mod_dir) && dir.exists(model$mod_dir)) {
    # Only remove the model's own staging files. The caller may have saved
    # the archive or placed other files in the old working directory.
    old_uwot <- file.path(model$mod_dir, "uwot")
    members <- list.files(uwot_dir)
    if (
      dir.exists(old_uwot) &&
        normalizePath(old_uwot) == normalizePath(dirname(model_file))
    ) {
      members <- setdiff(members, basename(model_file))
    }
    unlink(file.path(old_uwot, members))
    for (dir in c(old_uwot, model$mod_dir)) {
      if (!length(list.files(dir, all.files = TRUE, no.. = TRUE))) {
        unlink(dir, recursive = TRUE)
      }
    }
  }
  model$mod_dir <- mod_dir
  if (unload) {
    unload_uwot(model, cleanup = TRUE, verbose = verbose)
  }
  model
}

#' Save or Load a Model
#'
#' Restore a model written by \code{\link{save_uwot}} for use with
#' \code{\link{umap_transform}}.
#'
#' @inherit save_uwot details
#' @param file name of the file where the model is to be saved or read from.
#' @param verbose if \code{TRUE}, log information to the console.
#' @return The model saved at \code{file}, for use with
#'   \code{\link{umap_transform}}. Additionally, it contains an extra item:
#'   \code{mod_dir}, which contains the path to the temporary working directory
#'   used during loading of the model. This directory cannot be removed until
#'   this model has been unloaded by using \code{\link{unload_uwot}}.
#' @examples
#' library(RSpectra)
#'
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{save_uwot}}, \code{\link{unload_uwot}}
#' @export
load_uwot <- function(file, verbose = FALSE) {
  with_archive_locale(file, load_uwot_model(file, verbose))
}

is_named_model_list <- function(x) {
  typeof(x) == "list" &&
    !is.object(x) &&
    !isS4(x) &&
    is.null(dim(x)) &&
    !is.null(names(x)) &&
    length(x) > 0L &&
    !anyNA(names(x)) &&
    all(nzchar(names(x)))
}

read_model_record <- function(path) {
  record <- readRDS(path)
  if (!is_named_model_list(record) || anyDuplicated(names(record))) {
    stop("Invalid ", basename(path), " record in model archive")
  }
  record
}

load_uwot_model <- function(file, verbose) {
  # create directory to store files in
  mod_dir <- enc2utf8(tempfile(pattern = "dir"))
  tsmessage("Creating temp directory ", mod_dir)
  if (!dir.create(mod_dir)) {
    stop("Cannot create temporary model directory: ", mod_dir)
  }
  opened_annoy <- list()
  on.exit({
    # Windows keeps index files locked until their mappings are released.
    for (index in opened_annoy) {
      index$unload()
    }
    unlink(mod_dir, recursive = TRUE)
  })

  extract_model_archive(abspath(file), mod_dir, verbose)

  model_fname <- file.path(mod_dir, "uwot/model")
  if (!file.exists(model_fname)) {
    stop("Can't find model in ", file)
  }
  model <- read_model_record(model_fname)
  # Several feature blocks can use the same metric.
  metrics <- model[["metric"]]
  if (!is_named_model_list(metrics)) {
    stop("Invalid metric list in model archive")
  }

  nn_method <- model[["nn_method"]]
  if (is.null(nn_method)) {
    nn_method <- "annoy"
  } else if (
    !is.character(nn_method) ||
      is.object(nn_method) ||
      !is.null(dim(nn_method)) ||
      length(nn_method) != 1L ||
      is.na(nn_method)
  ) {
    stop("Invalid nn_method in model archive")
  }
  nn_method <- match.arg(tolower(nn_method), c("annoy", "hnsw", "nndescent"))
  model$nn_method <- nn_method
  # Older models kept the original spelling of the requested metric.
  names(metrics) <- tolower(names(metrics))
  indices <- vector("list", length(metrics))
  for (i in seq_along(metrics)) {
    nn_fname <- file.path(mod_dir, paste0("uwot/nn", i))
    if (!file.exists(nn_fname)) {
      stop("Can't find nearest neighbor index ", nn_fname, " in ", file)
    }
    metric <- names(metrics)[[i]]
    if (nn_method == "nndescent") {
      idx <- read_model_record(nn_fname)
      if (
        !identical(idx[["type"]], "nndescentv1") ||
          is.null(idx[["ann"]]) ||
          !identical(idx[["metric"]], metric)
      ) {
        stop("Invalid NN-Descent index ", i, " in ", file)
      }
      check_dimension(idx[["ndim"]], "ndim")
      indices[[i]] <- idx
      next
    }
    meta_path <- file.path(mod_dir, paste0("uwot/nn-meta", i))
    meta <- if (file.exists(meta_path)) read_model_record(meta_path)
    type <- meta[["type"]]
    if (
      !is.null(type) &&
        (!is.character(type) || !isTRUE(startsWith(type, nn_method)))
    ) {
      stop("nn_method does not match nearest neighbor index ", i, " in ", file)
    }
    choices <- if (nn_method == "annoy") annoy_metrics else hnsw_metrics
    metric <- match.arg(metric, choices)
    if (!is.null(meta[["metric"]]) && !identical(meta[["metric"]], metric)) {
      stop("Metric does not match nearest neighbor index ", i, " in ", file)
    }
    names(metrics)[[i]] <- metric
    ndim <- meta[["ndim"]]
    if (is.null(ndim)) {
      # Legacy archives describe the index via the fitted metric.
      block <- metrics[[i]]
      ndim <- if (is.list(block)) block[["ndim"]] else length(block)
    }
    check_dimension(ndim, "ndim")
    if (nn_method == "annoy") {
      if (file.size(nn_fname) == 0) {
        stop("Empty Annoy index ", i, " in ", file)
      }
      ann <- create_ann(metric, ndim = ndim)
      opened_annoy[[i]] <- ann
      # RcppAnnoy's load() can return NULL even on failure.
      ann$load(nn_fname)
      if (ann$getNTrees() < 1) {
        stop("Could not load Annoy index ", i, " in ", file)
      }
      if (
        !is.null(model$embedding) && ann$getNItems() != nrow(model$embedding)
      ) {
        stop("Annoy index ", i, " does not match the number of training rows")
      }
    } else {
      ann <- hnsw_load(metric, ndim = ndim, filename = nn_fname)
    }
    indices[[i]] <- list(
      ann = ann,
      type = paste0(nn_method, "v1"),
      metric = metric,
      ndim = ndim
    )
  }
  model$metric <- metrics
  model$nn_index <- if (length(indices) == 1L) indices[[1]] else indices
  model$mod_dir <- mod_dir
  on.exit(NULL)
  model
}


#' Unload a Model
#'
#' Unloads the UMAP model. This prevents the model being used with
#' \code{\link{umap_transform}}, but allows the temporary working directory
#' associated with saving or loading the model to be removed.
#'
#' @param model a UMAP model create by \code{\link{umap}}.
#' @param cleanup if \code{TRUE}, attempt to delete the temporary working
#'   directory that was used in either the save or load of the model.
#' @param verbose if \code{TRUE}, log information to the console.
#'
#' @examples
#' iris_train <- iris[c(1:10, 51:60), ]
#' iris_test <- iris[100:110, ]
#'
#' # create model
#' model <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#'
#' # save without unloading: this leaves behind a temporary working directory
#' model_file <- tempfile("iris_umap")
#' model <- save_uwot(model, file = model_file)
#'
#' # The model can continue to be used
#' test_embedding <- umap_transform(iris_test, model)
#'
#' # To manually unload the model from memory when finished and to clean up
#' # the working directory (this doesn't touch your model file)
#' unload_uwot(model)
#'
#' # At this point, model cannot be used with umap_transform, this would fail:
#' # test_embedding2 <- umap_transform(iris_test, model)
#'
#' # restore the model: this also creates a temporary working directory
#' model2 <- load_uwot(file = model_file)
#' test_embedding2 <- umap_transform(iris_test, model2)
#'
#' # Unload and clean up the loaded model temp directory
#' unload_uwot(model2)
#'
#' # clean up the model file
#' unlink(model_file)
#'
#' # save with unloading: this deletes the temporary working directory but
#' # doesn't allow the model to be re-used
#' model3 <- umap(iris_train, ret_model = TRUE, n_epochs = 20)
#' model_file3 <- tempfile("iris_umap")
#' model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
#'
#' @seealso \code{\link{save_uwot}}, \code{\link{load_uwot}}
#' @export
unload_uwot <- function(model, cleanup = TRUE, verbose = FALSE) {
  for (index in model_nn_indices(model)) {
    if (!is.list(index) || nn_is_annoy(index)) {
      tsmessage("Unloading NN index: model will be invalid")
      ann <- get_rcppannoy(index)
      ann$unload()
      release_annoy_backing(annoy_backing(ann), unload = FALSE)
    }
  }

  if (cleanup) {
    if (is.null(model$mod_dir)) {
      tsmessage("Model is missing temp dir location, can't clean up")
      return()
    } else {
      mod_dir <- model$mod_dir
      if (!file.exists(mod_dir)) {
        tsmessage("model temp dir location '", mod_dir, "' no longer exists")
        return()
      }
      tsmessage("Deleting temp model dir ", mod_dir)
      res <- unlink(mod_dir, recursive = TRUE)
      if (res != 0) {
        tsmessage("Unable to delete tempdir ", mod_dir)
      }
    }
  }
}

model_nn_indices <- function(model) {
  index <- model$nn_index
  if (is.null(index)) {
    return(list())
  }
  if (is.list(index) && is.null(index$type)) index else list(index)
}

all_nn_indices_are_loaded <- function(model) {
  indices <- model_nn_indices(model)
  if (!length(indices)) {
    stop("Invalid model: has no 'nn_index'")
  }
  for (index in indices) {
    if (!is.list(index) || nn_is_annoy(index)) {
      if (get_rcppannoy(index)$getNTrees() == 0) return(FALSE)
    } else if (!(index$type %in% c("hnswv1", "nndescentv1"))) {
      stop("Invalid model: has unknown 'nn_index' type ", index$type)
    }
  }
  TRUE
}

abspath <- function(filename) {
  file.path(normalizePath(dirname(filename)), basename(filename))
}
