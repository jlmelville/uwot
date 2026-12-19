# Run against an installed build. Interrupt only the child, after two epochs.
message("Testing ", find.package("uwot"))
optimize <- function(n, project) {
  x <- seq_len(n)
  nn <- list(
    idx = outer(x - 1L, 0:9, "+") %% n + 1L,
    dist = matrix(rep(0:9, each = n), nrow = n)
  )
  fit <- function(epochs, callback = NULL) {
    uwot::umap(
      NULL,
      nn_method = nn,
      init = "random",
      n_epochs = epochs,
      ret_model = TRUE,
      epoch_callback = callback,
      n_threads = 1,
      seed = 42
    )
  }
  if (project) {
    model <- fit(0)
  }
  last <- 0
  report <- function(epoch, ...) {
    last <<- epoch
    if (epoch == 2) cat("ready\n")
  }
  tryCatch(
    {
      if (project) {
        uwot::umap_transform(
          model = model,
          nn_method = nn,
          n_epochs = 2000,
          n_threads = 1,
          epoch_callback = report,
          seed = 42
        )
      } else {
        fit(2000, report)
      }
      paste("returned at epoch", last)
    },
    interrupt = function(e) "interrupted"
  )
}

check_interrupt <- function(n, project) {
  child <- callr::r_bg(optimize, list(n, project), stdout = "|", stderr = "|")
  on.exit(if (child$is_alive()) child$kill())
  child$poll_io(30000)
  if (!identical(child$read_output_lines(n = 1), "ready")) {
    stop(
      "Child did not start optimization: ",
      paste(child$read_error_lines(), collapse = "\n")
    )
  }
  Sys.sleep(0.05)
  child$interrupt()
  child$wait(10000)
  if (child$is_alive()) {
    stop("Interrupt timed out")
  }
  result <- child$get_result()
  message(if (project) "Projection" else "Fit", ", ", n, " rows: ", result)
  stopifnot(identical(result, "interrupted"))
}

# The smaller graph polls at epoch boundaries. The larger one also polls
# between windows of 65,536 edges.
for (n in c(2000L, 10000L)) {
  check_interrupt(n, project = FALSE)
  check_interrupt(n, project = TRUE)
}
