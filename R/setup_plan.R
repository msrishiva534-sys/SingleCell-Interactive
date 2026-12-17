# The launcher uses this file before Shiny or any optional package is loaded.
pl_setup_core <- function() {
  c("shiny", "Matrix", "ggplot2", "DT", "jsonlite", "zip", "digest", "callr",
    "uwot", "igraph", "plotly", "irlba")
}

pl_setup_root <- function() {
  # An explicit location also lets tests isolate installation from a researcher's files.
  for (key in c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME")) {
    path <- Sys.getenv(key)
    if (nzchar(path)) return(path.expand(path))
  }
  # Keep compiled packages in a separate library for each R series and CPU.
  series <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
  arch <- if (R.version$arch == "aarch64") "arm64" else R.version$arch
  # Leave existing packages, models and verified datasets in place across the name change.
  runtime <- function(name) {
    base <- if (Sys.info()[["sysname"]] == "Darwin")
      file.path(path.expand("~/Library/Application Support"), name) else tools::R_user_dir(name, "data")
    file.path(base, paste0("runtime-r", series, "-", arch))
  }
  current <- runtime("SingleCellInteractive")
  previous <- runtime("PencilLab")
  if (!dir.exists(current) && dir.exists(previous)) previous else current
}

# Only a clean installation on a matching Mac selects the dedicated binary library.
pl_mac_library <- function(root = pl_setup_root()) file.path(root, "macos-arm64-r46")
pl_mac_active <- function() dir.exists(pl_mac_library())

pl_setup_environment <- function(create = FALSE) {
  root <- pl_setup_root()
  # Respect deliberately configured locations. Ordinary installs use permanent user storage.
  defaults <- c(PENCIL_CACHE = "references", PENCIL_CELLTYPIST_MODELS = "models",
                CELLTYPIST_FOLDER = "celltypist", GYPSUM_CACHE_DIR = "gypsum")
  for (key in names(defaults)) {
    if (!nzchar(Sys.getenv(key))) do.call(Sys.setenv, setNames(list(file.path(root, defaults[[key]])), key))
  }
  lib <- file.path(root, "rlib")
  if (create && !dir.exists(lib)) dir.create(lib, showWarnings = FALSE, recursive = TRUE, mode = "0700")
  if (create && file.access(lib, 2L) != 0L) stop("Cannot write to the SingleCell Interactive library at ", lib)
  # Retain the original system/user libraries for dependencies that are already usable.
  # Existing installations may have two additional, version-matched library directories.
  # Append only those already present. New package installations always target rlib.
  # Only repaired packages live in this override. The original library stays intact.
  candidates <- c(pl_mac_library(root), file.path(root, "resolved"), lib, file.path(root, c("test-rlib", "user-rlib")))
  .libPaths(c(candidates[dir.exists(candidates)], .libPaths()))
  # Reuse the original configured runtime without activating a shell script.
  py <- file.path(root, "venv", "bin", "python")
  if (!nzchar(Sys.getenv("PENCIL_CELLTYPIST_PYTHON")) && file.exists(py))
    Sys.setenv(PENCIL_CELLTYPIST_PYTHON = py)
  invisible(root)
}

pl_setup_marker <- function(root = pl_setup_root()) file.path(root, "setup-v1.txt")
pl_setup_first <- function(root = pl_setup_root()) !file.exists(pl_setup_marker(root))

pl_setup_groups <- function() c(analysis = "Analysis methods", singler = "SingleR", celltypist = "CellTypist")

# Convert UI inputs to a fixed allowlist. No URL, shell command or install path comes from the browser.
pl_setup_plan <- function(mode = "basic", groups = NULL, demos = NULL, root = pl_setup_root()) {
  allowed <- names(pl_setup_groups())
  catalog <- pl_demo_catalog()
  if (!is.character(mode) || length(mode) != 1L || !mode %in% c("basic", "full", "custom") ||
      !all(groups %in% allowed) || !all(demos %in% names(catalog))) stop("Choose a listed setup option.")
  # Recompute groups from the mode so hidden checkboxes cannot add unrequested packages.
  groups <- switch(mode, basic = character(), full = allowed, custom = intersect(allowed, groups))
  demos <- intersect(names(catalog), demos)
  # Count each selected archive once. Verified copies need no more network transfer.
  missing <- demos[!vapply(demos, function(id) isTRUE(pl_demo_status(id, root)$ok), logical(1))]
  list(mode = mode, groups = groups, demos = demos, steps = c("core", groups, demos),
       bytes = sum(vapply(catalog[missing], function(x) x$bytes, numeric(1))))
}

# A directory creation is atomic across the independent Shiny sessions on this machine.
pl_setup_acquire <- function(root) {
  lock <- file.path(root, "setup.lock")
  if (!dir.exists(root)) dir.create(root, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  if (!dir.create(lock, showWarnings = FALSE, mode = "0700")) {
    # A killed installer may leave its owner record behind. Never evict a live worker.
    owner <- file.path(lock, "pid")
    pid <- tryCatch(as.integer(readLines(owner, n = 1L, warn = FALSE)), error = function(e) NA_integer_)
    # First launch can stop before ps exists. On Unix signal zero only tests liveness.
    stale <- length(pid) == 1L && !is.na(pid) && pid > 0L &&
      (if (.Platform$OS.type == "unix") isFALSE(tools::pskill(pid, signal = 0L))
       else requireNamespace("ps", quietly = TRUE) && !pid %in% ps::ps_pids())
    retired <- tempfile("stopped-", root)
    if (stale && file.rename(lock, retired)) {
      unlink(retired, recursive = TRUE)
      return(pl_setup_acquire(root))
    }
    stop("Setup is already running or the setup folder is unavailable. Check ", lock)
  }
  writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
  # Only remove this worker's lock, never the package library or user data.
  function() unlink(lock, recursive = TRUE)
}

pl_setup_step <- function(step, verify, root) {
  if (step == "core") {
    # Use the lock to check the same dependency set on every launch and verification.
    pl_match_versions(pl_setup_core(), check_only = verify)
    # Loading catches a missing shared library even if a package directory exists.
    deps <- pl_setup_core()
    missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Relaunch through run.R to install or repair ", paste(missing, collapse = ", "))
    return(sprintf("Loaded %d core R packages.", length(deps)))
  }
  if (step %in% names(pl_setup_groups())) {
    # Verification reaches the same functional probes but cannot install or fetch resources.
    result <- pl_setup_backends(group = step, check_only = verify, probe = TRUE)
    describe <- function(x) paste(names(x), x, sep = " · ", collapse = " / ")
    if (!isTRUE(result$ok)) stop(describe(result$errors))
    return(describe(result$details))
  }
  if (!step %in% names(pl_demo_catalog())) stop("Unknown example.")
  state <- if (verify) pl_demo_status(step, root) else pl_demo_install(step, root)
  if (!isTRUE(state$ok)) stop(state$reason)
  paste(pl_demo_catalog()[[step]]$label, "· SHA-256 verified")
}

# Only a successful install dismisses first-run setup. A partial failure stays visible on restart.
pl_setup_execute <- function(plan, verify = FALSE, handler = pl_setup_step, progress = function(...) NULL) {
  root <- pl_setup_root()
  if (!verify) {
    release <- pl_setup_acquire(root)
    on.exit(release(), add = TRUE)
    pl_setup_environment(create = TRUE)
  }
  errors <- results <- character()
  labels <- c(core = "Core packages", pl_setup_groups(), vapply(pl_demo_catalog(), function(x) x$label, character(1)))
  # A bad Python installation must not block unrelated, explicitly selected examples.
  for (i in seq_along(plan$steps)) {
    step <- plan$steps[[i]]
    progress(i, length(plan$steps), labels[[step]])
    value <- tryCatch(handler(step, verify, root), error = identity)
    if (inherits(value, "error")) errors[step] <- conditionMessage(value) else results[step] <- value
  }
  if (!verify && !length(errors) && pl_setup_first(root)) {
    marker <- tempfile("finished-", root)
    writeLines(c("Setup v1", plan$steps), marker)
    if (!file.rename(marker, pl_setup_marker(root))) stop("Could not record successful setup in ", root)
  }
  list(ok = !length(errors), results = results, errors = errors)
}

# Child processes inherit the configured library paths. Only setup inputs cross this boundary.
pl_setup_worker <- function(project, plan, verify, progress_file) {
  setwd(project)
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = globalenv())
  pl_setup_environment()
  pl_setup_execute(plan, verify, progress = function(i, n, label) {
    writeLines(sprintf("Working · %d of %d · %s", i, n, label), progress_file)
  })
}
