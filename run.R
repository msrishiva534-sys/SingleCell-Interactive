# RStudio: open this file and click Source. No setwd() needed.
# Terminal: Rscript run.R   or   Rscript run.R 3838  (no browser with a port)
local({
  # source() records its path in a call frame. Only Rscript passes --file.
  files <- unlist(lapply(sys.frames(), function(frame) {
    get0("ofile", envir = frame, inherits = FALSE)
  }), use.names = FALSE)
  sourced <- length(files) > 0L
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script <- if (sourced) tail(files, 1L) else cli
  locations <- c(if (length(script)) dirname(path.expand(script)), getwd())
  valid <- vapply(locations, function(d) {
    all(file.exists(file.path(d, c("app.R", "R/import.R", "data/classroom/counts.csv"))))
  }, logical(1))
  if (!any(valid)) stop("Open the extracted Pencil-Lab.Rproj, then source run.R from that folder.", call. = FALSE)
  app_dir <- normalizePath(locations[which(valid)[1]], mustWork = TRUE)
  if (getRversion() < "4.3.0") stop("Pencil Lab needs R 4.3 or later.", call. = FALSE)

  # Core app plus the CRAN packages for neighbors, UMAP and Leiden. Cell typing,
  # scran, SCTransform and artifact backends stay optional: tools/setup_annotation.R.
  needed <- c("shiny", "Matrix", "ggplot2", "DT", "jsonlite", "zip", "digest",
              "callr", "uwot", "igraph", "plotly", "irlba")
  unavailable <- function() needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  missing <- unavailable()
  if (length(missing)) {
    lib <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
    if (is.na(lib) || !nzchar(lib)) lib <- .libPaths()[1]
    lib <- path.expand(lib)
    if (!dir.exists(lib)) dir.create(lib, recursive = TRUE, showWarnings = FALSE)
    if (file.access(lib, 2L) != 0L) stop("R cannot write to the package library ", lib, call. = FALSE)
    .libPaths(c(lib, .libPaths()))
    message("Installing missing packages: ", paste(missing, collapse = ", "))
    utils::install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
    missing <- unavailable()
    if (length(missing)) stop("R could not load ", paste(missing, collapse = ", "),
                               ". Check the installation messages above and restart R.", call. = FALSE)
  }

  args <- if (sourced || interactive()) character() else commandArgs(trailingOnly = TRUE)
  port <- NULL  # Let Shiny pick an available local port.
  if (length(args)) {
    if (length(args) != 1L || !grepl("^[0-9]{1,5}$", args[1]) ||
        as.integer(args[1]) < 1L || as.integer(args[1]) > 65535L)
      stop("Use Rscript run.R or Rscript run.R <port>.", call. = FALSE)
    port <- as.integer(args[1])
  }
  message("Starting Pencil Lab in ", app_dir, ". Stop it with Esc in RStudio or Ctrl+C in Terminal.")
  shiny::runApp(appDir = app_dir, host = "127.0.0.1", port = port, launch.browser = !length(args))
})
