# RStudio: click Source. On Apple silicon R 4.6 choose Open App or Manage Storage.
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
  source(file.path(app_dir, "R", "setup_macos.R"), local = TRUE)
  # Bootstrap must also record the packages installed before the wizard opens.
  source(file.path(app_dir, "R", "setup_demos.R"), local = TRUE)
  source(file.path(app_dir, "R", "setup_storage.R"), local = TRUE)
  # Offer cleanup before any package is loaded or installed. Shiny and batch jobs
  # cannot initiate removal. A cancelled dialog must not reinstall Basic.
  desktop <- sourced && interactive() && pl_mac_supported() &&
    !any(nzchar(Sys.getenv(c("PENCIL_RUNTIME", "PENCIL_SETUP_HOME"))))
  if (desktop) {
    source(file.path(app_dir, "R", "setup_storage_rstudio.R"), local = TRUE)
    proceed <- tryCatch(pl_source_launch(app_dir), error = function(e) {
      message(conditionMessage(e))
      try(pl_source_dialog("info", conditionMessage(e)), silent = TRUE)
      FALSE
    })
    if (!isTRUE(proceed)) return(invisible(NULL))
  }
  root <- pl_setup_environment(create = TRUE)
  needed <- pl_setup_core()
  # Select the Mac library before looking for jsonlite or contacting current CRAN.
  pl_mac_start(app_dir)
  # Pass counts to Setup for this launch only, without saving paths or changing user files.
  startup <- NULL
  if (pl_mac_active()) {
    # Serialize launches that could otherwise replace the same package directory.
    if (length(pl_mac_plan(needed, app_dir)$drift)) {
      release <- pl_setup_acquire(root)
      # Report only successful installs. Always release the lock on a failed download.
      record <- function(counts) startup <<- counts
      tryCatch(pl_mac_install(needed, app_dir, report = record), finally = release())
    }
    pl_match_versions(needed, project = app_dir, check_only = TRUE)
  } else {
    # Avoid loading an outdated dependency until version mismatches have been repaired.
    missing <- needed[!vapply(needed, function(p) nzchar(system.file(package = p)), logical(1))]
    if (length(missing)) {
      lib <- file.path(root, "rlib")
      message("Installing missing packages: ", paste(missing, collapse = ", "))
      utils::install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
    }
    pl_match_versions(needed, project = app_dir)
  }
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
  prior <- options(pencil.first.launch = pl_setup_first(), singlecell.startup = startup,
                   pencil.project = app_dir,
                   singlecell.source.storage = desktop)
  on.exit(options(prior), add = TRUE)
  request <- shiny::runApp(appDir = app_dir, host = "127.0.0.1", port = port, launch.browser = !length(args))
  # Shiny has stopped, including its browser tabs. Require a second, local
  # confirmation and recheck ownership under the existing installer lock.
  if (desktop && is.list(request) && isTRUE(request$singlecell_storage) &&
      is.list(request$preview) && identical(request$preview$mode, "uninstall")) {
    outcome <- tryCatch(pl_storage_source_finish(root, request),
      error = function(e) paste("Storage removal did not complete.", conditionMessage(e)))
    if (is.character(outcome)) {
      message(outcome)
      pl_storage_native_dialog(outcome, confirm = FALSE)
    }
  }
})
