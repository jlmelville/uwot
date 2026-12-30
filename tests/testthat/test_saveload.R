library(uwot)
library(RSpectra)

test_that("can save and load simple model", {
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE
  )
  fit_version <- as.character(utils::packageVersion("uwot"))
  expect_identical(model$uwot_version, fit_version)
  expect_identical(model$nn_method, "annoy")

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname)
  expect_true(file.exists(mod_fname))

  archive_hash <- tools::md5sum(mod_fname)
  expect_error(save_uwot(model, mod_fname, unload = TRUE), "already exists")
  expect_identical(tools::md5sum(mod_fname), archive_hash)

  # Can use model after saving
  set.seed(1337)
  res_trans <- umap_transform(iris10, model)
  expect_ok_matrix(res_trans)

  # Clean up temp dir from saving
  expect_true(file.exists(model$mod_dir))
  unload_uwot(model)
  expect_false(file.exists(model$mod_dir))
  # Can't use transform now model is unloaded
  expect_error(umap_transform(iris10, model), "is unloaded")

  expect_error(save_uwot(model, tempfile()), "is unloaded")

  modelload <- load_uwot(file = mod_fname)
  expect_identical(modelload$uwot_version, fit_version)
  set.seed(1337)
  resload_trans <- umap_transform(iris10, modelload)
  expect_ok_matrix(resload_trans)

  expect_equal(resload_trans, res_trans)
  if (file.exists(mod_fname)) {
    unlink(mod_fname)
  }

  # Clean up temp dir from loading
  expect_true(file.exists(modelload$mod_dir))
  unload_uwot(modelload)
  expect_false(file.exists(modelload$mod_dir))
})


test_that("an archived model without uwot_version or nn_method can still project", {
  model <- fit_small_model(seed = 42)
  expected <- umap_transform(iris10, model, n_epochs = 0)
  model$uwot_version <- NULL
  model$nn_method <- NULL

  archive <- tempfile()
  on.exit(unlink(archive))
  save_uwot(model, archive, unload = TRUE)
  loaded <- load_uwot(archive)
  on.exit(unload_uwot(loaded), add = TRUE)

  expect_null(loaded$uwot_version)
  expect_identical(loaded$nn_method, "annoy")
  expect_equal(umap_transform(iris10, loaded, n_epochs = 0), expected)
})

test_that("Annoy model names resolve without changing feature blocks", {
  blocks <- list(Cos = 1:2, Cor = c("Petal.Length", "Petal.Width"))
  model <- fit_small_model(nn_method = "Annoy", metric = blocks)
  expected <- umap_transform(iris10, model, n_epochs = 0)
  names(blocks) <- c("cosine", "correlation")
  expect_identical(model$nn_method, "annoy")
  expect_identical(model$metric, blocks)

  # Simulate an older fit which saved the requested spellings.
  model$nn_method <- "Ann"
  names(model$metric) <- c("Cosine", "cor")
  archive <- tempfile()
  on.exit(unlink(archive))
  save_uwot(model, archive, unload = TRUE)
  loaded <- load_uwot(archive)
  on.exit(unload_uwot(loaded), add = TRUE)
  expect_identical(loaded$nn_method, "annoy")
  expect_identical(loaded$metric, blocks)
  expect_equal(umap_transform(iris10, loaded, n_epochs = 0), expected)
})

test_that("the large-member archive path round-trips an Annoy model", {
  pax <- find_pax_tar()
  if (Sys.getenv("GITHUB_ACTIONS") != "true") {
    skip_if(is.null(pax), "GNU tar or bsdtar is required")
  }
  expect_false(is.null(pax))
  lookups <- 0L
  local_mocked_bindings(
    ustar_size_limit = 1,
    find_pax_tar = function() {
      lookups <<- lookups + 1L
      pax
    }
  )
  archive <- tempfile("model archive ")
  on.exit(unlink(archive))
  model <- save_uwot(fit_small_model(), archive)
  on.exit(unload_uwot(model), add = TRUE)
  expect_equal(lookups, 1L)
  reloaded <- load_uwot(archive)
  on.exit(unload_uwot(reloaded), add = TRUE)
  expect_equal(lookups, 2L)
  set.seed(77)
  expected <- umap_transform(iris10, model, n_epochs = 4, n_threads = 1)
  set.seed(77)
  expect_equal(
    umap_transform(iris10, reloaded, n_epochs = 4, n_threads = 1),
    expected
  )
})

test_that("a large archive with small members still loads without a PAX tool", {
  archive <- tempfile()
  on.exit(unlink(archive))
  saved <- save_uwot(fit_small_model(), archive, unload = TRUE)
  local_mocked_bindings(ustar_size_limit = 1, find_pax_tar = function() NULL)
  model <- load_uwot(archive)
  on.exit(unload_uwot(model), add = TRUE)
  expect_equal(model$embedding, saved$embedding)

  dest <- tempfile()
  expect_error(save_uwot(model, dest), "uwot/.*8 GiB.*GNU tar or bsdtar")
  expect_false(file.exists(dest))
})

test_that("Windows tar round-trips models with Unicode archive paths", {
  skip_if(.Platform$OS.type != "windows")
  skip_if(getRversion() < "4.2.0", "requires UTF-8 locale support on Windows")
  tar <- file.path(Sys.getenv("SystemRoot"), "System32", "tar.exe")
  skip_if_not(file.exists(tar), "Windows tar is unavailable")
  old_tar <- Sys.getenv("TAR", unset = NA_character_)
  on.exit(
    if (is.na(old_tar)) Sys.unsetenv("TAR") else Sys.setenv(TAR = old_tar)
  )
  # Windows environment names are case-insensitive: this selects the built-in
  # bsdtar for both creation and extraction, even if Rtools is on PATH.
  Sys.setenv(TAR = tar)
  root <- enc2utf8(paste0(tempfile(), " caf\u00e9 \u6771\u4eac"))
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  archive <- file.path(root, "model \u6771\u4eac.tar")
  round_trip <- function() {
    wd <- getwd()
    model <- fit_small_model()
    expected <- query_neighbors(model)
    save_uwot(model, archive, unload = TRUE)
    restored <- load_uwot(archive)
    on.exit(unload_uwot(restored))
    expect_equal(query_neighbors(restored), expected)
    expect_equal(getwd(), wd)
    unlink(archive)
  }
  round_trip()
  local_mocked_bindings(ustar_size_limit = 1)
  round_trip()
  old_locale <- Sys.getlocale("LC_CTYPE")
  on.exit(Sys.setlocale("LC_CTYPE", old_locale), add = TRUE)
  Sys.setlocale("LC_CTYPE", "C")
  previous_wd <- setwd(root)
  on.exit(setwd(previous_wd), add = TRUE, after = FALSE)
  archive <- "relative.tar"
  round_trip()
  expect_identical(Sys.getlocale("LC_CTYPE"), "C")
})

test_that("can save and load mixed distance model", {
  set.seed(1337)
  jiris10 <- jitter(iris10)
  metric2 <- list(
    "euclidean" = c(1, 2),
    "cosine" = c("Petal.Length", "Petal.Width")
  )
  model <- umap(
    jiris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = metric2,
    verbose = FALSE,
    n_threads = 0,
    ret_nn = TRUE,
    ret_model = TRUE
  )

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname)
  expect_true(file.exists(mod_fname))

  # Can use model after saving
  set.seed(1337)
  res_trans <- umap_transform(jiris10, model)
  expect_ok_matrix(res_trans)

  # Clean up temp dir from saving
  expect_true(file.exists(model$mod_dir))
  unload_uwot(model)
  expect_false(file.exists(model$mod_dir))
  # Can't use transform now model is unloaded
  expect_error(umap_transform(iris10, model), "is unloaded")

  modelload <- load_uwot(file = mod_fname)
  set.seed(1337)
  resload_trans <- umap_transform(jiris10, modelload)
  expect_ok_matrix(resload_trans)

  expect_equal(resload_trans, res_trans)
  if (file.exists(mod_fname)) {
    unlink(mod_fname)
  }

  # Clean up temp dir from loading
  expect_true(file.exists(modelload$mod_dir))
  unload_uwot(modelload)
  expect_false(file.exists(modelload$mod_dir))
})

test_that("unloading a model on save", {
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE
  )

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname, unload = TRUE)
  expect_false(file.exists(model$mod_dir))

  # Trying to transform with a model that got unloaded won't work
  expect_error(umap_transform(iris10, model), "is unloaded")

  modelload <- load_uwot(file = mod_fname)
  # Clean up temp dir from loading
  expect_true(file.exists(modelload$mod_dir))
  # Can avoid cleaning up if you really want that
  unload_uwot(modelload, cleanup = FALSE)
  expect_true(file.exists(modelload$mod_dir))
  # Can unload multiple times
  unload_uwot(modelload, cleanup = TRUE)
  expect_false(file.exists(modelload$mod_dir))
})

# #88
test_that("save-load-save", {
  set.seed(1337)
  X <- matrix(rnorm(100), 10, 10)

  model <- uwot::umap(X, n_neighbors = 4, ret_model = TRUE)
  model_file <- tempfile(tmpdir = tempdir())
  model <- uwot::save_uwot(model, file = model_file)
  model2 <- uwot::load_uwot(file = model_file)
  new_file <- tempfile(tmpdir = tempdir())
  uwot::save_uwot(model2, file = new_file)
  expect_true(file.exists(new_file))

  modelm <- uwot::umap(
    X,
    n_neighbors = 4,
    metric = list("euclidean" = 1:5, "euclidean" = 6:10),
    ret_model = TRUE
  )
  modelm_file <- tempfile(tmpdir = tempdir())
  modelm <- uwot::save_uwot(modelm, file = modelm_file)
  modelm2 <- uwot::load_uwot(file = modelm_file)
  new_filem <- tempfile(tmpdir = tempdir())
  uwot::save_uwot(modelm2, file = new_filem)
  expect_true(file.exists(new_filem))
})

# #117 correlation metric not correctly restored
test_that("reload-correlation", {
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "correlation",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE,
    ret_extra = c("nn")
  )
  expect_equal(names(model$metric), "correlation")
  expect_equal(model$nn_index$metric, "correlation")

  set.seed(1337)
  transformed_before_reload <-
    umap_transform(iris10, model, n_epochs = 2, ret_extra = c("nn"))

  expect_angular_distances(
    transformed_before_reload$nn$correlation$dist,
    model$nn$correlation$dist,
    tolerance = 1e-7
  )

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname, unload = TRUE)

  modelload <- load_uwot(file = mod_fname)

  expect_equal(names(modelload$metric), "correlation")
  expect_equal(modelload$nn_index$metric, "correlation")

  set.seed(1337)
  transformed_after_reload <-
    umap_transform(iris10, modelload, n_epochs = 2, ret_extra = c("nn"))
  expect_angular_distances(
    transformed_after_reload$nn$correlation$dist,
    model$nn$correlation$dist,
    tolerance = 1e-7
  )
  expect_identical(transformed_after_reload$nn, transformed_before_reload$nn)

  if (file.exists(mod_fname)) {
    unlink(mod_fname)
  }
  expect_true(file.exists(modelload$mod_dir))
  unload_uwot(modelload)
  expect_false(file.exists(modelload$mod_dir))
})

test_that("save-load hnsw", {
  testthat::skip_if_not_installed("RcppHNSW")
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE,
    ret_extra = c("nn"),
    nn_method = "hnsw"
  )
  expect_equal(model$nn_method, "hnsw")

  set.seed(1337)
  transformed_before_reload <-
    umap_transform(iris10, model, n_epochs = 2, ret_extra = c("nn"))

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname, unload = TRUE)

  modelload <- load_uwot(file = mod_fname)

  expect_equal(modelload$nn_method, "hnsw")

  set.seed(1337)
  transformed_after_reload <-
    umap_transform(iris10, modelload, n_epochs = 2, ret_extra = c("nn"))

  if (file.exists(mod_fname)) {
    unlink(mod_fname)
  }
  expect_true(file.exists(modelload$mod_dir))
  unload_uwot(modelload)
  expect_false(file.exists(modelload$mod_dir))

  expect_equal(model$nn$euclidean$idx, modelload$nn$euclidean$idx)
  expect_equal(model$nn$euclidean$dist, modelload$nn$euclidean$dist)

  expect_equal(
    transformed_before_reload$nn$euclidean$idx,
    transformed_after_reload$nn$euclidean$idx
  )
  expect_equal(
    transformed_before_reload$nn$euclidean$dist,
    transformed_after_reload$nn$euclidean$dist,
    tolerance = 1e-7
  )

  expect_equal(
    transformed_before_reload$embedding,
    transformed_after_reload$embedding
  )
})

test_that("save-load nndescent", {
  testthat::skip_if_not_installed("rnndescent")
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE,
    ret_extra = c("nn"),
    nn_method = "nndescent"
  )
  expect_equal(model$nn_method, "nndescent")

  set.seed(1337)
  transformed_before_reload <-
    umap_transform(iris10, model, n_epochs = 2, ret_extra = c("nn"))

  mod_fname <- tempfile(tmpdir = tempdir())
  model <- save_uwot(model, file = mod_fname, unload = TRUE)

  modelload <- load_uwot(file = mod_fname)

  expect_equal(modelload$nn_method, "nndescent")

  set.seed(1337)
  transformed_after_reload <-
    umap_transform(iris10, modelload, n_epochs = 2, ret_extra = c("nn"))

  if (file.exists(mod_fname)) {
    unlink(mod_fname)
  }
  expect_true(file.exists(modelload$mod_dir))
  unload_uwot(modelload)
  expect_false(file.exists(modelload$mod_dir))

  expect_equal(model$nn$euclidean$idx, modelload$nn$euclidean$idx)
  expect_equal(model$nn$euclidean$dist, modelload$nn$euclidean$dist)

  expect_equal(
    transformed_before_reload$nn$euclidean$idx,
    transformed_after_reload$nn$euclidean$idx
  )
  expect_equal(
    transformed_before_reload$nn$euclidean$dist,
    transformed_after_reload$nn$euclidean$dist,
    tolerance = 1e-7
  )

  expect_equal(
    transformed_before_reload$embedding,
    transformed_after_reload$embedding
  )

  mod_fname2 <- tempfile(tmpdir = tempdir())
  saveRDS(modelload, mod_fname2)
  modelload2 <- readRDS(mod_fname2)
  expect_equal(modelload2$nn_method, "nndescent")
  set.seed(1337)
  transformed_after_reload2 <-
    umap_transform(iris10, modelload2, n_epochs = 2, ret_extra = c("nn"))
  expect_equal(
    transformed_after_reload$nn$euclidean$idx,
    transformed_after_reload2$nn$euclidean$idx
  )
  expect_equal(
    transformed_after_reload$nn$euclidean$dist,
    transformed_after_reload2$nn$euclidean$dist,
    tolerance = 1e-7
  )
  expect_equal(
    transformed_after_reload$embedding,
    transformed_after_reload2$embedding
  )
  if (file.exists(mod_fname2)) {
    unlink(mod_fname2)
  }
})

# 131: can't use a relative path for saving
test_that("save-load relative path", {
  set.seed(1337)
  model <- umap(
    iris10,
    n_neighbors = 4,
    n_epochs = 2,
    init = "spca",
    metric = "euclidean",
    verbose = FALSE,
    n_threads = 0,
    ret_model = TRUE
  )
  # remember to go back to the original working directory
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)

  # move to a temp directory for this test
  test_dir <- tempfile("test_relative_path_")
  dir.create(test_dir)
  setwd(test_dir)

  # Test 1: relative path no sub-folders
  rel_path <- "model.uwot"
  model <- save_uwot(model, file = rel_path)
  expect_true(file.exists(rel_path))

  modelload <- load_uwot(file = rel_path)
  set.seed(1337)
  resload_trans <- umap_transform(iris10, modelload)
  expect_ok_matrix(resload_trans)

  # Test 2: Relative path within a sub-folder
  dir.create("my_folder")
  rel_sub_path <- file.path("my_folder", "model.uwot")
  model <- save_uwot(model, file = rel_sub_path)
  expect_true(file.exists(rel_sub_path))

  modelload <- load_uwot(file = rel_sub_path)
  set.seed(1337)
  resload_trans <- umap_transform(iris10, modelload)
  expect_ok_matrix(resload_trans)
})

for (backend in c("annoy", "hnsw", "nndescent")) {
  test_that(paste("repeated saves replace staging files for", backend), {
    if (backend == "hnsw") {
      skip_if_not_installed("RcppHNSW")
    }
    if (backend == "nndescent") {
      skip_if_not_installed("rnndescent")
    }
    archives <- c(tempfile(), tempfile())
    on.exit(unlink(archives))
    blocks <- list(euclidean = 1:2, euclidean = 3:4)
    m <- fit_small_model(nn_method = toupper(backend), metric = blocks)
    expect_identical(m$nn_method, backend)
    query <- function(m) {
      umap_transform(
        iris10,
        m,
        ret_extra = "nn",
        n_epochs = 0,
        n_threads = 0
      )$nn
    }
    expected <- query(m)
    m <- save_uwot(m, archives[1])
    previous <- m$mod_dir
    # Older archives kept the original case in the model.
    m$nn_method <- toupper(backend)
    names(m$metric) <- c("Euclidean", "EUCLIDEAN")
    m <- save_uwot(m, archives[2])
    expect_false(dir.exists(previous))
    expect_true(all(file.exists(archives)))
    metadata <- readRDS(file.path(m$mod_dir, "uwot", "model"))
    expect_null(metadata$nn_index)
    expect_equal(query(m), expected)
    expect_invisible(unload_uwot(m))
    expect_false(dir.exists(m$mod_dir))
    if (backend == "annoy") {
      expect_error(query(m), "is unloaded")
    } else {
      expect_equal(query(m), expected)
    }
    for (archive in archives) {
      restored <- load_uwot(archive)
      expect_identical(restored$nn_method, backend)
      expect_identical(restored$metric, blocks)
      expect_equal(query(restored), expected)
      unload_uwot(restored)
    }
  })
}

test_that("a native index write failure preserves the archive and live model", {
  archive <- tempfile()
  on.exit(unlink(archive))
  for (backend in c("annoy", "hnsw")) {
    if (backend == "hnsw" && !requireNamespace("RcppHNSW", quietly = TRUE)) {
      next
    }
    m <- fit_small_model(nn_method = backend)
    expected <- query_neighbors(m)
    # Direct the real backend to a missing parent inside the staging folder.
    failed <- m
    native <- m$nn_index$ann
    failed$nn_index$ann <- list(
      save = function(file) {
        native$save(file.path(dirname(file), "absent", "nn1"))
      }
    )
    if (backend == "annoy") {
      failed$nn_index$ann$getNTrees <- native$getNTrees
    }
    expect_error(
      save_uwot(failed, archive, unload = TRUE),
      "Could not save nearest neighbor index|[Uu]nable to open|[Cc]annot open"
    )
    expect_false(file.exists(archive))
    expect_equal(query_neighbors(m), expected)
    unload_uwot(m, cleanup = FALSE)
  }
})

test_that("saving inside the old working directory preserves the new archive", {
  first <- tempfile()
  on.exit(unlink(first))
  m <- save_uwot(fit_small_model(), first)
  expected <- query_neighbors(m)
  old_dir <- m$mod_dir
  on.exit(unlink(old_dir, recursive = TRUE), add = TRUE)
  second <- file.path(old_dir, "backup.tar")
  saved <- save_uwot(m, second, unload = TRUE)
  expect_false(dir.exists(saved$mod_dir))
  expect_identical(list.files(old_dir), "backup.tar")
  restored <- load_uwot(second)
  expect_equal(query_neighbors(restored), expected)
  unload_uwot(restored)
})

test_that("an Annoy write diagnostic rejects a nonempty staged file", {
  m <- fit_small_model()
  expected <- query_neighbors(m)
  archive <- tempfile()
  on.exit(unload_uwot(m, cleanup = FALSE))
  failed <- m
  proxy <- new.env(parent = emptyenv())
  proxy$getNTrees <- m$nn_index$ann$getNTrees
  proxy$save <- function(path) {
    writeBin(as.raw(1:12), path)
    # Use the real RcppAnnoy diagnostic while a partial staged file exists.
    m$nn_index$ann$save(file.path(dirname(path), "absent", "nn1"))
  }
  failed$nn_index$ann <- proxy
  outer <- utils::capture.output(
    {
      expect_error(save_uwot(failed, archive, unload = TRUE), "Unable to open")
      message("outer sink restored")
    },
    type = "message"
  )
  expect_true("outer sink restored" %in% outer)
  expect_false(file.exists(archive))
  expect_equal(query_neighbors(m), expected)
})

test_that("HNSW saves reject a partial header, base table or final record", {
  skip_if_not_installed("RcppHNSW")
  m <- fit_small_model(nn_method = "hnsw")
  expected <- query_neighbors(m)
  archive <- tempfile()
  m <- save_uwot(m, archive)
  on.exit({
    unload_uwot(m)
    unlink(archive)
  })
  path <- file.path(m$mod_dir, "uwot", "nn1")
  index <- readBin(path, "raw", n = file.size(path))
  expect_true(hnsw_index_complete(path))

  failed <- m
  failed$nn_index$ann <- list(save = function(path) {
    writeBin(index[seq_len(n)], path)
  })
  for (n in c(1L, length(index) %/% 2L, length(index) - 1L)) {
    dest <- tempfile()
    expect_error(
      save_uwot(failed, dest, unload = TRUE),
      "Could not save nearest neighbor index"
    )
    expect_false(file.exists(dest))
    expect_true(file.exists(path))
  }
  expect_equal(query_neighbors(m), expected)
})

test_that("saving distinguishes precomputed neighbors from a missing index", {
  path <- tempfile()
  model <- fit_small_model(NULL, nn_method = nn)
  expect_error(save_uwot(model, path), "precomputed.*saveRDS.*readRDS")
  expect_false(file.exists(path))
  expect_error(save_uwot(list(), path), "Invalid model.*nn_index")
  expect_invisible(unload_uwot(model))
  model$mod_dir <- tempfile()
  expect_invisible(unload_uwot(model))
})

test_that("saving precomputed neighbors preserves a shared search index", {
  original <- fit_small_model(ret_nn = TRUE)
  on.exit(unload_uwot(original))
  expected <- query_neighbors(original)
  graph <- original$nn[[1]]
  graph$index <- original$nn_index
  model <- fit_small_model(NULL, nn_method = graph)
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)

  # Older models stored the supplied graph itself in nn_method.
  for (method in list(model$nn_method, graph)) {
    model$nn_method <- method
    expect_error(
      save_uwot(model, path, unload = TRUE),
      "precomputed neighbors and a search index"
    )
    expect_false(file.exists(path))
    expect_equal(query_neighbors(original), expected)
  }
})
