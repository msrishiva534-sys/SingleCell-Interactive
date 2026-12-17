# Network-free simulation of first use on a Mac with only the Xcode launcher stub.
# Run from the extracted project root with Rscript --vanilla tests/setup-python.R.
local({
  source("R/setup_backends.R", local = TRUE)
  source("R/setup_python.R", local = TRUE)
  cache <- tempfile("private CellTypist cache ")
  on.exit(unlink(cache, recursive = TRUE))
  pl_cache_dir <- function() cache
  # Use only a scratch path. Never execute this machine's Python or write to the user's library.
  Sys.getenv <- function(x, ...) if (x == "PENCIL_CELLTYPIST_PYTHON") "" else base::Sys.getenv(x, ...)
  Sys.which <- function(x) setNames(ifelse(x == "python3", "/usr/bin/python3", ""), x)
  pl_setup_python_arm64 <- function() TRUE
  base <- file.path(cache, "standalone", "bin", "python3")
  repaired <- fetched <- installed <- FALSE
  pl_setup_python_runtime <- function(...) { fetched <<- TRUE; base }
  pl_setup_command <- function(exe, args, label, ...) {
    if (exe == "/usr/bin/python3") stop("Invoked the Xcode stub")
    if ("venv" %in% args) {
      stopifnot(identical(exe, base))
      return(character())
    }
    if (label == "Python platform") return("pinned312")
    if ("ensurepip" %in% args) { repaired <<- TRUE; return(character()) }
    if (label == "Checking private pip") stop("Simulated interrupted environment setup")
    if ("pip" %in% args) {
      stopifnot(all(c("--require-virtualenv", "--only-binary=:all:", "--require-hashes", "--requirement") %in% args),
                any(grepl("requirements-macos-arm64-py312.txt", args, fixed = TRUE)))
      installed <<- TRUE
      return(character())
    }
    if (!installed) stop("Missing module")
    "CellTypist 1.7.1"
  }
  # An inventory must not start the Python bootstrap or create its cache.
  stopifnot(inherits(try(pl_setup_python(TRUE), silent = TRUE), "try-error"),
            !fetched, !installed, !dir.exists(cache))
  cat("PASS verification leaves an empty Python cache untouched\n")
  # Install may fetch the pinned build explicitly. PATH must not trigger the developer tools dialog.
  result <- pl_setup_python(FALSE)
  stopifnot(fetched, installed, repaired, grepl("CellTypist 1.7.1", result, fixed = TRUE))
  cat("PASS fresh Apple silicon installation avoids the Xcode stub and selects the locked wheels\n")
})
local({
  source("R/setup_backends.R", local = TRUE)
  source("R/setup_python.R", local = TRUE)
  cache <- tempfile("damaged Python ")
  on.exit(unlink(cache, recursive = TRUE))
  pl_cache_dir <- function() cache
  # Invalid and interrupted transfers must disappear before a retry, with no code execution.
  for (failure in c("damaged", "interrupted")) {
    download <- function(url, destfile, ...) {
      writeLines("partial", destfile)
      if (failure == "interrupted") stop("interrupted")
      0L
    }
    out <- try(pl_setup_python_runtime(download), silent = TRUE)
    stopifnot(inherits(out, "try-error"), grepl("checksum|interrupted", out, ignore.case = TRUE),
              !length(list.files(cache, all.files = TRUE, no.. = TRUE)))
  }
  cat("PASS rejected damaged and interrupted standalone Python downloads\n")
})
# Package name, exact version and one trusted PyPI wheel digest per line.
pins <- readLines("tools/requirements-macos-arm64-py312.txt", warn = FALSE)
stopifnot(length(pins) == 47L, !anyDuplicated(gsub("[-_.]+", "-", tolower(sub("==.*", "", pins)))),
          all(grepl("^[A-Za-z0-9._-]+==[0-9]+([.][0-9]+)* --hash=sha256:[a-f0-9]{64}$", pins)),
          any(startsWith(pins, "celltypist==1.7.1 ")))
cat("PASS exact versions and hash pins for the complete CPython 3.12 wheel set\n")
