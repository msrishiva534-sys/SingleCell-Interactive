# RStudio: open this file and click Source. No setwd() needed.
# Terminal: Rscript run.R   or   Rscript run.R 3838  (no browser with a port)
local({
  # source() records its path in a call frame. Only Rscript passes --file.
  files <- unlist(lapply(sys.frames(), function(frame) {
    get0("ofile", envir = frame, inherits = FALSE)
  }), use.names = FALSE)
  sourced <- length(files) > 0L
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  # Rscript on macOS can encode a space as ~+~. Prefer a literal existing filename.
  if (length(cli) && !file.exists(cli[1L])) cli <- gsub("~+~", " ", cli, fixed = TRUE)
  script <- if (sourced) tail(files, 1L) else cli
  locations <- c(if (length(script)) dirname(path.expand(script)), getwd())
  valid <- vapply(locations, function(d) {
    all(file.exists(file.path(d, c("app.R", "R/import.R", "data/classroom/counts.csv"))))
  }, logical(1))
  if (!any(valid)) stop("Open the extracted SingleCell-Interactive.Rproj, then source run.R from that folder.", call. = FALSE)
  app_dir <- normalizePath(locations[which(valid)[1]], mustWork = TRUE)
  if (getRversion() < "4.3.0") stop("SingleCell Interactive needs R 4.3 or later.", call. = FALSE)

  # The core makes the wizard usable even before optional analysis packages are installed.
  source(file.path(app_dir, "R", "setup_plan.R"), local = TRUE)
  source(file.path(app_dir, "R", "setup_versions.R"), local = TRUE)
  root <- pl_setup_environment(create = TRUE)
  needed <- pl_setup_core()
  # Avoid loading an outdated dependency until version mismatches have been repaired.
  missing <- needed[!vapply(needed, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(missing)) {
    lib <- file.path(root, "rlib")
    message("Installing missing packages: ", paste(missing, collapse = ", "))
    utils::install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
  }
  pl_match_versions(needed, project = app_dir)
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("R could not load ", paste(missing, collapse = ", "),
                            ". Check the installation messages above and restart R.", call. = FALSE)

  args <- if (sourced || interactive()) character() else commandArgs(trailingOnly = TRUE)
  port <- NULL  # Let Shiny pick an available local port.
  if (length(args)) {
    if (length(args) != 1L || !grepl("^[0-9]{1,5}$", args[1]) ||
        as.integer(args[1]) < 1L || as.integer(args[1]) > 65535L)
      stop("Use Rscript run.R or Rscript run.R <port>.", call. = FALSE)
    port <- as.integer(args[1])
  }
  message("Starting SingleCell Interactive in ", app_dir, ". Stop it with Esc in RStudio or Ctrl+C in Terminal.")
  # Keep this preference local to the launcher, including when sourced in RStudio.
  prior <- options(pencil.first.launch = pl_setup_first())
  on.exit(options(prior), add = TRUE)
  shiny::runApp(appDir = app_dir, host = "127.0.0.1", port = port, launch.browser = !length(args))
})
