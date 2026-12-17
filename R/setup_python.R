# NumPy's tested arm64 wheel requires macOS 14 (Darwin 23) or later.
pl_setup_python_arm64 <- function() {
  identical(Sys.info()[["sysname"]], "Darwin") && R.version$arch %in% c("aarch64", "arm64") &&
    isTRUE(as.integer(sub("[.].*", "", Sys.info()[["release"]])) >= 23L)
}

# On a new Mac /usr/bin/python3 may launch an Xcode installer. Use a private
# interpreter for the managed venv, without touching PATH or other projects.
pl_setup_python_folder <- function() file.path(pl_cache_dir(), "cpython-3.12.16-arm64")

pl_setup_python_runtime <- function(download = utils::download.file) {
  folder <- pl_setup_python_folder()
  root <- dirname(folder)
  exe <- file.path(folder, "bin", "python3")
  if (file.access(exe, 1L) == 0L) return(exe)
  if (file.exists(folder)) stop("Incomplete Python installation at ", folder)
  dir.create(root, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  # Stage beside the final directory so the last rename stays on the same volume.
  stage <- tempfile(".python-", tmpdir = root)
  if (!dir.create(stage, mode = "0700")) stop("Cannot create the Python download folder.")
  on.exit(unlink(stage, recursive = TRUE, expand = FALSE))
  archive <- file.path(stage, "cpython.tar.gz")
  # Astral's python-build-standalone release asset. Check before extraction or execution.
  url <- "https://github.com/astral-sh/python-build-standalone/releases/download/20261215/cpython-3.12.16%2B20261215-aarch64-apple-darwin-install_only.tar.gz"
  sha <- "8f49cf65aeaf5f9e412ba809c8fd298bdd062e51995dcbe68fc566d70495ead4"
  # Recheck the original runtime pin even for the mirror. Never extract partial bytes.
  valid <- function(path) isTRUE(file.size(path) == 22885300) &&
    identical(digest::digest(file = path, algo = "sha256"), sha)
  ready <- tryCatch(isTRUE(suppressWarnings(download(url, archive, mode = "wb", quiet = TRUE)) == 0L) &&
                      valid(archive), error = function(e) FALSE)
  if (!ready) {
    message("Standalone Python download failed or differed. Trying the verified release copy.")
    # Setup sources the release helper with the Mac installer. Standalone probes may omit it.
    if (!exists("pl_release_asset", mode = "function")) stop("Python download or checksum failed.")
    archive <- pl_release_asset("cpython-macos-arm64-py312.tar.gz", stage, download)
    if (!valid(archive)) stop("Python release checksum failed. Retry CellTypist setup.")
  }
  utils::untar(archive, exdir = stage, tar = "/usr/bin/tar")
  extracted <- file.path(stage, "python")
  if (file.access(file.path(extracted, "bin", "python3"), 1L) != 0L || file.exists(folder) ||
      !file.rename(extracted, folder)) stop("Could not install private Python at ", folder)
  exe
}

# Select only a lock tested for this interpreter, architecture and macOS release.
pl_setup_constraints <- function(py) {
  code <- paste("import sys, platform",
                "mac = (sys.implementation.name == 'cpython' and sys.platform == 'darwin'",
                "       and platform.machine() == 'arm64' and int(platform.mac_ver()[0].split('.')[0]) >= 14)",
                "locks = {(3, 9): 'pinned', (3, 12): 'pinned312'}",
                "print(locks.get(sys.version_info[:2], 'portable') if mac else 'portable')", sep = "\n")
  platform <- tail(pl_setup_command(py, c("-I", "-B", "-c", shQuote(code)), "Python platform"), 1L)
  path <- function(name) shQuote(normalizePath(file.path("tools", name), mustWork = TRUE))
  # Only accept verified wheels. Never attempt to build packages on the researcher's Mac.
  if (identical(platform, "pinned312"))
    return(c("--only-binary=:all:", "--require-hashes", "--requirement", path("requirements-macos-arm64-py312.txt")))
  if (identical(platform, "pinned")) return(c("--constraint", path("requirements-macos-arm64-py39.txt")))
  character()
}

pl_setup_python <- function(check_only) {
  supplied <- Sys.getenv("PENCIL_CELLTYPIST_PYTHON")
  venv <- file.path(pl_cache_dir(), "celltypist-venv")
  private <- if (.Platform$OS.type == "windows") file.path(venv, "Scripts", "python.exe") else file.path(venv, "bin", "python")
  py <- if (nzchar(supplied)) supplied else private
  # Capture only new private directories. Creating a venv may update Python's own
  # bytecode, so fingerprint both trees after installation and a successful import.
  created <- list()
  before <- function(id, path) {
    if (exists("pl_storage_before", mode = "function")) pl_storage_before(pl_setup_root(), id, path)
  }
  finish <- function(version) {
    force(version)
    for (item in created) pl_storage_record(item$root, item$id, item)
    version
  }
  # Only an explicit installation may download Python. Never write to a supplied environment.
  if (!file.exists(py)) {
    if (check_only || nzchar(supplied)) stop("Python not found at ", py)
    if (file.exists(venv)) stop("Incomplete Python environment. Move it aside before retrying: ", venv)
    if (pl_setup_python_arm64()) {
      created$runtime <- before("python:runtime", pl_setup_python_folder())
      base <- pl_setup_python_runtime()
    } else {
      base <- Sys.which(c("python3", "python"))
      base <- unname(base[nzchar(base)][1L])
      if (is.na(base)) stop("Install Python 3.9+ with venv and rerun CellTypist setup.")
    }
    created$venv <- before("python:venv", venv)
    if (!is.null(created$venv) && !dir.create(venv, mode = "0700", showWarnings = FALSE))
      stop("Cannot create a new private Python environment at ", venv)
    pl_setup_command(base, c("-I", "-B", "-m", "venv", shQuote(venv)), "Creating a private environment")
  }
  # Check every managed 3.12 package, even when CellTypist itself still imports.
  pins <- if (nzchar(supplied)) character() else pl_setup_constraints(py)
  locked <- "--requirement" %in% pins
  probe <- function() {
    code <- c(if (locked) c(
      "import sys, importlib.metadata as md",
      "with open(sys.argv[1], encoding='utf-8') as f:",
      "    for line in f:",
      "        name, expected = line.split()[0].split('==')",
      "        if md.version(name) != expected: raise RuntimeError('Version mismatch for ' + name)"),
      "import numpy, scipy.io, scipy.sparse, anndata, scanpy, celltypist",
      "from celltypist import models", "print('CellTypist', celltypist.__version__)")
    args <- c("-I", "-B", "-c", shQuote(paste(code, collapse = "\n")), if (locked) tail(pins, 1L))
    lines <- pl_setup_command(py, args, "CellTypist import")
    version <- grep("^CellTypist [0-9]", lines, value = TRUE)
    if (!length(version)) stop("CellTypist import returned no version")
    paste(py, tail(version, 1L))
  }
  initial <- tryCatch(probe(), error = identity)
  if (!inherits(initial, "error")) return(finish(initial))
  if (check_only || nzchar(supplied)) stop("Cannot import CellTypist from ", py, ". ", conditionMessage(initial))
  # An interrupted venv creation can leave python in place without pip. Repair
  # only this app's managed environment using Python's bundled installer.
  if (locked && !isTRUE(tryCatch({
    pl_setup_command(py, c("-I", "-B", "-m", "pip", "--version"), "Checking private pip")
    TRUE
  }, error = function(e) FALSE)))
    pl_setup_command(py, c("-I", "-B", "-m", "ensurepip", "--upgrade"), "Restoring private pip")
  # The 3.12 requirements already include CellTypist. Other platforms use a single root request.
  install <- function(extra = character()) {
    pl_setup_command(py, c("-I", "-B", "-m", "pip", "--disable-pip-version-check", "--no-input", "--no-cache-dir",
                           "--require-virtualenv", "install", "--quiet", extra, pins,
                           if (!locked) "celltypist==1.7.1"), "Installing CellTypist", timeout = 1800L)
  }
  # Only the managed 3.12 profile has an exact wheel lock and matching release.
  tryCatch(install(), error = function(e) {
    if (!locked) stop(e)
    message("Python package installation failed. Trying the verified release wheels.")
    stage <- tempfile("celltypist-wheels-")
    if (!dir.create(stage, mode = "0700")) stop("Cannot create the wheel staging directory.")
    on.exit(unlink(stage, recursive = TRUE))
    archive <- pl_release_asset("Python-macos-arm64-py312.tar", stage)
    # The helper verifies the tar digest first. Accept only the expected flat layout.
    members <- utils::untar(archive, list = TRUE, tar = "/usr/bin/tar")
    if (!length(members) || anyDuplicated(members) ||
        any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.+-]*[.]whl$", members)))
      stop("Invalid Python wheel archive.")
    utils::untar(archive, exdir = stage, tar = "/usr/bin/tar")
    # Reuse --require-hashes and the original lock. No PyPI queries on this pass.
    install(c("--no-index", "--find-links", shQuote(stage)))
  })
  finish(probe())
}
