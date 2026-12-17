# Run with Rscript --vanilla tests/setup-python-archive.R. No external requests.
# Each case owns an empty directory and stubs only downloads and subprocesses.
local({
  source("R/setup_python.R", local = TRUE)
  cache <- tempfile("Python archive tests ")
  on.exit(unlink(cache, recursive = TRUE))
  pl_cache_dir <- function() cache
  # Block the original host, then supply a deliberately corrupt release copy.
  offline <- function(...) stop("Upstream unreachable")
  pl_release_asset <- function(name, folder, download) {
    stopifnot(identical(download, offline), name == "cpython-macos-arm64-py312.tar.gz")
    attempts <<- c(attempts, name)
    target <- file.path(folder, name)
    writeLines("truncated", target)
    target
  }
  attempts <- character()
  result <- try(pl_setup_python_runtime(offline), silent = TRUE)
  stopifnot(inherits(result, "try-error"), length(attempts) == 1L,
            grepl("checksum", result, ignore.case = TRUE),
            !length(list.files(cache, all.files = TRUE, no.. = TRUE)))
  cat("PASS unavailable runtime triggers the release fallback and rejects corrupted bytes\n")
})
local({
  source("R/setup_python.R", local = TRUE)
  cache <- tempfile("Python wheels ")
  on.exit(unlink(cache, recursive = TRUE))
  pl_cache_dir <- function() cache
  Sys.getenv <- function(x, ...) if (x == "PENCIL_CELLTYPIST_PYTHON") "" else base::Sys.getenv(x, ...)
  py <- file.path(cache, "celltypist-venv", if (.Platform$OS.type == "windows") "Scripts/python.exe" else "bin/python")
  stopifnot(dir.create(dirname(py), recursive = TRUE), file.create(py))
  # Make a tiny flat archive in place of the production bundle. No wheel is executed.
  fixture <- "example-1.0-py3-none-any.whl"
  pl_release_asset <- function(name, folder, ...) {
    stopifnot(name == "Python-macos-arm64-py312.tar")
    attempts <<- c(attempts, name)
    saved <- setwd(folder)
    on.exit(setwd(saved))
    writeLines("synthetic", fixture)
    utils::tar(name, fixture, tar = "internal")
    unlink(fixture)
    file.path(folder, name)
  }
  attempts <- character()
  loaded <- FALSE
  pl_setup_command <- function(exe, args, label, ...) {
    if (label == "Python platform") return("pinned312")
    if (label == "Checking private pip") return("pip")
    if ("pip" %in% args) {
      stopifnot(all(c("--only-binary=:all:", "--require-hashes", "--requirement", "--require-virtualenv") %in% args))
      if (!"--no-index" %in% args) stop("PyPI unreachable")
      # Offline pip must see the extracted wheel, including paths containing spaces.
      directory <- args[match("--find-links", args) + 1L]
      path <- sub("['\"]$", "", sub("^['\"]", "", directory))
      stopifnot(file.exists(file.path(path, fixture)))
      loaded <<- TRUE
      return("ok")
    }
    if (!loaded) stop("Packages missing")
    "CellTypist 1.7.1"
  }
  # A verify-only request must not attempt recovery, even when packages are absent.
  stopifnot(inherits(try(pl_setup_python(TRUE), silent = TRUE), "try-error"), !length(attempts))
  stopifnot(grepl("1.7.1", pl_setup_python(FALSE), fixed = TRUE), loaded, length(attempts) == 1L)
  stopifnot(grepl("1.7.1", pl_setup_python(TRUE), fixed = TRUE), length(attempts) == 1L)
  cat("PASS failed PyPI installs retry only pinned wheels from the release and recheck imports\n")
})
