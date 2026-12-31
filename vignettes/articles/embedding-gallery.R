# Keep the ordered, linked table as the source for both the page and the viewer.
embedding_gallery <- function(directory, datasets, methods, size = 480L) {
  tags <- htmltools::tags
  id <- basename(directory)
  stopifnot(
    length(datasets) > 0L,
    length(methods) >= 2L,
    length(names(datasets)) == length(datasets),
    length(names(methods)) == length(methods),
    !anyDuplicated(names(datasets)),
    !anyDuplicated(names(methods))
  )

  targets <- paste(id, c("table", "viewer", names(datasets)), sep = "-")
  names(targets) <- c("full-table", "comparison-widget", names(datasets))
  rows <- lapply(names(datasets), function(dataset) {
    cells <- lapply(names(methods), function(method) {
      path <- file.path(directory, method, paste0(dataset, ".png"))
      if (!file.exists(path)) {
        stop("Missing gallery image: ", path)
      }
      tags$td(tags$a(
        href = path,
        `aria-description` = datasets[[dataset]],
        tags$img(
          src = path,
          alt = paste(dataset, methods[[method]], sep = ", "),
          width = size,
          height = size,
          loading = "lazy"
        )
      ))
    })
    tags$tr(
      id = targets[[dataset]],
      tags$th(scope = "row", dataset),
      cells
    )
  })

  # pkgdown copies assets to the site root. Only gallery articles load them.
  markup <- htmltools::tagList(
    tags$link(rel = "stylesheet", href = "../embedding-gallery.css"),
    tags$div(
      class = "embedding-gallery",
      id = id,
      tags$div(
        class = "eg-table",
        id = targets[["full-table"]],
        role = "region",
        `aria-label` = "All datasets and methods",
        tabindex = "0",
        tags$table(
          `aria-label` = "Embeddings by dataset and method",
          tags$thead(tags$tr(
            tags$th(scope = "col", "Dataset"),
            lapply(methods, function(label) tags$th(scope = "col", label))
          )),
          tags$tbody(rows)
        )
      ),
      tags$div(
        class = "eg-viewer",
        id = targets[["comparison-widget"]],
        role = "region",
        `aria-label` = "Comparison widget",
        hidden = NA
      )
    ),
    tags$script(src = "../embedding-gallery.js", defer = NA)
  )
  # pkgdown's Markdown export drops row IDs. Point readers back to the HTML.
  article <- tools::file_path_sans_ext(knitr::current_input())
  links <- sprintf("[%s]: %s.html#%s", names(targets), article, targets)
  knitr::asis_output(paste(
    c(knitr::raw_html(as.character(markup)), links),
    collapse = "\n"
  ))
}
