test_that("an incomplete model archive leaves no extraction directory", {
  archive <- tempfile(fileext = ".tar")
  on.exit(unlink(archive))
  utils::tar(archive, files = character(), tar = "internal")

  before <- list.dirs(tempdir(), recursive = FALSE)
  expect_error(load_uwot(archive), "Can't find model")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)
})

test_that("model loading checks each serialized record before using it", {
  fixture <- tempfile()
  dir.create(fixture)
  old_wd <- setwd(fixture)
  on.exit({
    setwd(old_wd)
    unlink(fixture, recursive = TRUE)
  })
  dir.create("uwot")
  model <- list(metric = list(euclidean = 1:4), nn_method = "nndescent")
  saveRDS(new.env(parent = emptyenv()), "uwot/nn1")
  check_invalid <- function(record, error) {
    saveRDS(record, "uwot/model")
    utils::tar("bad.tar", files = "uwot", tar = "internal")
    expect_error(load_uwot("bad.tar"), error)
  }
  check_invalid(new.env(parent = emptyenv()), "Invalid model record")
  check_invalid(structure(model, class = "other"), "Invalid model record")
  check_invalid(list(metric = list(1:4)), "Invalid.*metric")
  check_invalid(list(metric = list()), "Invalid.*metric")
  check_invalid(c(model, list(nn_method = "annoy")), "Invalid model record")
  model$nn_method <- c("annoy", "hnsw")
  check_invalid(model, "Invalid.*nn_method")
  model$nn_method <- "nndescent"
  check_invalid(model, "Invalid nn1 record")
})

test_that("a failed load releases Annoy indexes opened earlier in the archive", {
  fixture <- tempfile()
  dir.create(fixture)
  old_wd <- setwd(fixture)
  on.exit({
    setwd(old_wd)
    unlink(fixture, recursive = TRUE)
  })

  dir.create("uwot")
  model <- list(
    metric = list(euclidean = 1:4, manhattan = 1:4),
    embedding = matrix(0, 1, 2)
  )
  saveRDS(model, "uwot/model")
  ann <- methods::new(RcppAnnoy::AnnoyEuclidean, 4L)
  ann$addItem(0L, iris10[1, ])
  ann$build(1L)
  ann$save("uwot/nn1")
  ann$unload()
  utils::tar("incomplete.tar", files = "uwot", tar = "internal")

  before <- list.dirs(tempdir(), recursive = FALSE)
  expect_error(load_uwot("incomplete.tar"), "Can't find nearest neighbor index")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)

  file.create("uwot/nn2")
  utils::tar("empty.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("empty.tar"), "Empty Annoy index 2")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)

  second <- methods::new(RcppAnnoy::AnnoyManhattan, 4L)
  second$addItem(0L, iris10[1, ])
  second$addItem(1L, iris10[2, ])
  second$build(1L)
  second$save("uwot/nn2")
  second$unload()
  utils::tar("mismatch.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("mismatch.tar"), "Annoy index 2.*training rows")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)

  saveRDS(new.env(parent = emptyenv()), "uwot/nn-meta2")
  utils::tar("bad-meta.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("bad-meta.tar"), "Invalid nn-meta2 record")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)

  saveRDS(list(ndim = 4.5), "uwot/nn-meta2")
  utils::tar("bad-dim.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("bad-dim.tar"), "ndim.*positive integer")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)

  saveRDS(list(type = "hnswv1"), "uwot/nn-meta2")
  utils::tar("wrong-backend.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("wrong-backend.tar"), "nn_method does not match")

  saveRDS(list(metric = "cosine"), "uwot/nn-meta2")
  utils::tar("wrong-metric.tar", files = "uwot", tar = "internal")
  expect_error(load_uwot("wrong-metric.tar"), "Metric does not match")
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)
})

test_that("parallel Annoy search stops if its index cannot be loaded", {
  # RcppAnnoy writes to the message stream before uwot raises the error.
  previous <- getConnection(sink.number(type = "message"))
  on.exit(sink(previous, type = "message"))
  expect_error(
    utils::capture.output(
      annoy_search_parallel_cpp(tempfile(), iris10, 2, 10, "euclidean", 2),
      type = "message"
    ),
    "Could not load Annoy index"
  )
})

test_that("an extraction failure is reported before reading model files", {
  archive <- tempfile(fileext = ".tar")
  on.exit(unlink(archive), add = TRUE)
  utils::tar(archive, files = character(), tar = "internal")

  # Use a quiet external command to exercise tar's nonzero exit status.
  old_tar <- Sys.getenv("TAR", unset = NA_character_)
  on.exit(
    if (is.na(old_tar)) Sys.unsetenv("TAR") else Sys.setenv(TAR = old_tar),
    add = TRUE
  )
  Sys.setenv(
    TAR = paste(
      shQuote(file.path(R.home("bin"), "Rscript")),
      "--vanilla -e",
      shQuote("quit(status=1L)"),
      "--args"
    )
  )
  before <- list.dirs(tempdir(), recursive = FALSE)
  expect_error(
    suppressWarnings(load_uwot(archive)),
    "Could not extract model archive .*tar exited with status 1"
  )
  expect_equal(list.dirs(tempdir(), recursive = FALSE), before)
})
