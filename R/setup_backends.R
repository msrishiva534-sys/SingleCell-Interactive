# Entry points are the local setup wizard and tools/setup_annotation.R.
# Sourcing this file in a Shiny session must never install, download or run a model.

# Keep each group usable on its own, including the R bridges used by the Python worker.
pl_setup_package_set <- function(group) {
  cran <- c("Matrix", "digest", "jsonlite")             # Sparse input, file hashes and worker messages.
  bioc <- character()
  if (group %in% c("analysis", "all")) {
    cran <- c(cran, "callr", "uwot", "igraph", "plotly", "irlba", "sctransform", "SoupX")
    bioc <- c("scran", "scDblFinder", "decontX", "glmGamPoi")
  }
  if (group %in% c("singler", "all")) bioc <- c(bioc, "SingleR", "celldex")
  if (length(bioc)) {                                  # CellTypist alone needs no Bioconductor installation.
    cran <- c(cran, "BiocManager")
    bioc <- c(bioc, "SingleCellExperiment", "SummarizedExperiment", "scuttle")
  }
  list(cran = cran, bioc = bioc)
}

# Restrict the linker change to this compilation, even if BiocManager raises an error.
pl_setup_link <- function(folder, build) {
  original <- Sys.getenv("LIBRARY_PATH", unset = NA_character_)
  on.exit(if (is.na(original)) Sys.unsetenv("LIBRARY_PATH") else Sys.setenv(LIBRARY_PATH = original))
  paths <- c(folder, if (!is.na(original) && nzchar(original)) original)
  Sys.setenv(LIBRARY_PATH = paste(paths, collapse = .Platform$path.sep))
  build()
}

# On the Sonoma arm64 R build, celldex can require compiling alabaster.base from source.
# Rhdf5lib asks the linker for OpenSSL even when the Mac has no system development libraries.
pl_setup_mac_build <- function(build, download = utils::download.file) {
  stage <- tempfile("singlecell-build-")
  if (!dir.create(stage, mode = "0700")) stop("Cannot prepare the private build folder.")
  on.exit(unlink(stage, recursive = TRUE))
  archive <- file.path(stage, "openssl.tar.xz")
  url <- "https://mac.r-project.org/bin/darwin23/arm64/openssl-3.6.1-darwin.23-arm64.tar.xz"
  expected <- "f1bfedaf36b84965be809e02a980ebbcffa7708cfb437827d45fbab63fb9fd3e"
  # Validate the official R for macOS archive before extracting the two static libraries.
  if (download(url, archive, mode = "wb", quiet = TRUE) != 0L ||
      !identical(digest::digest(file = archive, algo = "sha256"), expected))
    stop("OpenSSL build archive checksum failed. Retry SingleR setup.")
  folder <- "opt/R/arm64/lib"
  members <- file.path(folder, c("libssl.a", "libcrypto.a"))
  utils::untar(archive, files = members, exdir = stage)
  if (!all(file.exists(file.path(stage, members)))) stop("OpenSSL build libraries missing.")
  pl_setup_link(file.path(stage, folder), build)
}

pl_setup_r_packages <- function(group, check_only) {
  packages <- pl_setup_package_set(group)
  # Discover broken dependencies as well as absent files. No attachment or version lookup online.
  missing <- function(x) x[!vapply(x, requireNamespace, logical(1), quietly = TRUE)]
  needed <- missing(c(packages$cran, packages$bioc))
  if (!check_only && length(needed)) {
    lib <- file.path(pl_setup_root(), "rlib")            # Keep ordinary installs separate from version overrides.
    if (file.access(lib, 2L)) stop("Cannot write to ", lib)
    old <- options(repos = c(CRAN = "https://cloud.r-project.org"),
                   install.packages.compile.from.source = "never")
    on.exit(options(old))                               # Keep the caller's usual mirror and build settings.
    type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")
    cran <- intersect(needed, packages$cran)
    if (length(cran)) utils::install.packages(cran, lib = lib, type = type)
    bioc <- intersect(needed, packages$bioc)
    if (length(bioc)) {
      # Only install the selected packages and dependencies. Never offer unrelated updates.
      install <- function(x, type) BiocManager::install(x, lib = lib, type = type, ask = FALSE,
                                                         update = FALSE, force = TRUE)
      install(bioc, type)
      left <- missing(bioc)                            # Some data packages have only source archives.
      if (length(left) && type != "source") {
        # Try standard binaries first. No build download for other platforms or working installations.
        build <- function() install(left, "source")
        needs_ssl <- "celldex" %in% left && identical(R.version$platform, "aarch64-apple-darwin23") &&
          !requireNamespace("alabaster.base", quietly = TRUE) &&
          !all(file.exists(file.path("/opt/R/arm64/lib", c("libssl.a", "libcrypto.a"))))
        if (needs_ssl) pl_setup_mac_build(build) else build()
      }
    }
    needed <- missing(needed)                          # install.packages can warn and still return normally.
  }
  if (length(needed)) stop(paste(needed, collapse = ", "), " (missing or unable to load)")
  "none"
}

# Validate a cached file before deciding to fetch anything. Keep failed transfers out
# of the final location, even on interruption or when the official digest changes.
pl_setup_asset <- function(path, check_only, prepare, validate) {
  existing <- tryCatch({
    if (!file.exists(path)) stop("not cached")
    validate(path)
  }, error = identity)
  if (!inherits(existing, "error")) return(existing)   # Never replace a usable model or reference.
  if (check_only) stop(conditionMessage(existing))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE, mode = "0700")
  tmp <- tempfile(".pending-", tmpdir = dirname(path)) # Same filesystem for the final rename.
  on.exit(unlink(tmp))
  prepare(tmp)
  result <- validate(tmp)                              # Verify the actual bytes that will be used.
  if (!file.rename(tmp, path)) stop("Could not place the verified file at ", path)
  result
}

pl_setup_reference <- function(loader, check_only) {
  path <- file.path(pl_cache_dir(), paste0(loader, ".rds"))
  validate <- function(file) {
    se <- readRDS(file)                                # Only the application's local celldex cache.
    if (!inherits(se, "SummarizedExperiment")) stop("Invalid celldex object")
    x <- SummarizedExperiment::assay(se, "logcounts")
    genes <- rownames(x)
    monaco <- loader == "MonacoImmuneData"
    # The registered human releases have 114 sorted immune or 713 primary samples.
    if (ncol(x) != (if (monaco) 114L else 713L) || !length(genes) || anyNA(genes) ||
        any(!nzchar(genes)) || anyDuplicated(genes) || !all(is.finite(x))) stop("Invalid reference expression matrix")
    for (field in c("label.main", if (monaco) "label.fine")) {
      labels <- se[[field]]                            # SingleR needs a label for each sample.
      if (length(labels) != ncol(x) || anyNA(labels) || any(!nzchar(labels)) ||
          length(unique(labels)) < 3L) stop("Missing or invalid ", field)
    }
    genes
  }
  genes <- pl_setup_asset(path, check_only, function(file) {
    loader_fn <- getExportedValue("celldex", loader)    # Use the installed package's release-specific loader.
    saveRDS(loader_fn(), file)
  }, validate)
  # The pre-run overlap card reads this exact ordered list without loading the matrix.
  pl_setup_asset(paste0(path, ".genes.txt"), check_only, function(file) writeLines(genes, file), function(file) {
    if (!identical(readLines(file, warn = FALSE), genes)) stop("Cached gene list differs from the reference")
    TRUE
  })
  sprintf("cached (%s)", substr(pl_sha256(path), 1, 12))
}

pl_setup_model <- function(id, check_only) {
  ref <- pl_references()[[id]]                         # The registry pins both official URLs and SHA-256 values.
  path <- file.path(pl_celltypist_model_dir(), ref$file)
  pl_setup_asset(path, check_only, function(file) {
    status <- utils::download.file(ref$url, file, mode = "wb", quiet = TRUE)
    if (status != 0L) stop("Model download failed")
  }, function(file) {
    if (!identical(pl_sha256(file), ref$sha256)) stop("CHECKSUM MISMATCH for ", ref$file)
    "verified SHA-256"                                 # Never deserialize unverified pickle data.
  })
}

# A working venv executable can still be missing a library or compiled dependency.
pl_setup_command <- function(exe, args, label, timeout = 180L) {
  output <- suppressWarnings(system2(exe, args, stdout = TRUE, stderr = TRUE, timeout = timeout))
  if (!is.null(attr(output, "status"))) stop(label, " failed. ", paste(tail(output, 3), collapse = " "))
  output
}

# These 52 versions were resolved together on CPython 3.9 and Apple silicon.
# Other interpreters need their own compatible wheels, including a compatible NumPy.
pl_setup_constraints <- function(py) {
  code <- paste("import sys, platform",
                "match = (sys.implementation.name == 'cpython' and sys.version_info[:2] == (3, 9)",
                "         and sys.platform == 'darwin' and platform.machine() == 'arm64'",
                "         and int(platform.mac_ver()[0].split('.')[0]) >= 14)",
                "print('pinned' if match else 'portable')", sep = "\n")
  platform <- pl_setup_command(py, c("-I", "-B", "-c", shQuote(code)), "Python platform")
  if (!identical(tail(platform, 1L), "pinned")) return(character())
  path <- normalizePath("tools/requirements-macos-arm64-py39.txt", mustWork = TRUE)
  c("--constraint", shQuote(path))
}

pl_setup_python <- function(check_only) {
  supplied <- Sys.getenv("PENCIL_CELLTYPIST_PYTHON")
  venv <- file.path(pl_cache_dir(), "celltypist-venv")
  private <- if (.Platform$OS.type == "windows") file.path(venv, "Scripts", "python.exe") else file.path(venv, "bin", "python")
  py <- if (nzchar(supplied)) supplied else private
  if (!file.exists(py)) {
    if (check_only || py != private) stop("Python not found at ", py)
    base <- Sys.which(c("python3", "python"))
    base <- unname(base[nzchar(base)][1L])
    if (is.na(base)) stop("Install Python 3.9+ with venv and rerun CellTypist setup.")
    pl_setup_command(base, c("-I", "-m", "venv", shQuote(venv)), "Creating a private environment")
  }
  # Check exactly the dependencies imported by the isolated classifier worker.
  probe <- function() {
    code <- paste("import numpy, scipy.io, scipy.sparse, anndata, scanpy, celltypist",
                  "from celltypist import models", "print('CellTypist', celltypist.__version__)", sep = "; ")
    lines <- pl_setup_command(py, c("-I", "-B", "-c", shQuote(code)), "CellTypist import")
    version <- grep("^CellTypist [0-9]", lines, value = TRUE)
    if (!length(version)) stop("CellTypist import returned no version")
    paste(py, tail(version, 1L))
  }
  initial <- tryCatch(probe(), error = identity)
  if (!inherits(initial, "error")) return(initial)
  # Only repair our managed venv. An explicit external Python is never a pip target.
  if (check_only || py != private) stop("Cannot import CellTypist from ", py, ". ", conditionMessage(initial))
  pl_setup_command(py, c("-I", "-m", "pip", "--disable-pip-version-check", "--no-input",
                         "--require-virtualenv", "install", "--quiet", pl_setup_constraints(py), "celltypist==1.7.1"),
                   "Installing CellTypist", timeout = 1800L)
  probe()                                               # A successful pip exit does not prove the module imports.
}

# Exercise the same R and Python workers as Explore. This 230-gene teaching subset
# has no truth labels or matched empty droplets. Success here only shows operability.
pl_setup_probe <- function(id, counts) {
  if (id == "analysis") {
    trial <- function(change) pl_trial_layer(counts, rownames(counts), change, NULL, 20L, 10000, 100, 42L)
    hvg <- trial("modelgenevar")                       # scran variance modelling on scuttle's logcounts.
    sct <- trial("sct")                                # Fit the v2 model rather than test for a package file.
    if (!length(hvg$genes) || !length(sct$genes) || !all(is.finite(sct$values)) ||
        !identical(colnames(sct$values), colnames(counts))) stop("Invalid normalization output")
    return(sprintf("PBMC, %d cells, scran HVGs and SCTransform (%s). Artifact packages checked for loading only.",
                   ncol(counts), sct$info$solver))
  }
  status <- pl_backend_status(id)
  if (!isTRUE(status$ok)) stop(status$reason)
  cells <- colnames(counts)
  result <- if (is.null(status$python)) {
    pl_run_singler(counts, cells, id, status$path)
  } else {
    pl_run_celltypist(counts, cells, id, status$python, status$path, getwd())
  }
  # Missing pruned SingleR labels are legitimate. Check raw calls and barcode alignment.
  if (!identical(result$raw$barcode, cells) || !identical(rownames(result$scores), cells) ||
      anyNA(result$raw$label) || !all(is.finite(result$scores)) || result$matched < 1L)
    stop("Invalid predictions or misaligned cells")
  sprintf("PBMC, %d cells, %d matching genes, %d labels scored", length(cells), result$matched, ncol(result$scores))
}

# check_only controls writes. probe independently requests a small local functional test.
pl_setup_backends <- function(group = "all", check_only = FALSE, probe = !check_only, fresh = FALSE) {
  if (!is.character(group) || length(group) != 1L || !group %in% c("analysis", "singler", "celltypist", "all"))
    stop("Unknown group. Choose analysis, singler, celltypist or all.")
  stopifnot(is.logical(check_only), length(check_only) == 1L, !is.na(check_only),
            is.logical(probe), length(probe) == 1L, !is.na(probe))
  details <- errors <- character()
  # Preserve individual diagnoses, so a failed model never hides another model's result.
  record <- function(name, expr) {
    tryCatch({
      details[[name]] <<- expr
      TRUE
    }, error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      details[[name]] <<- paste("unavailable ·", conditionMessage(e))
      FALSE
    })
  }
  if (!check_only) {
    old <- options(timeout = max(900, getOption("timeout")))
    on.exit(options(old), add = TRUE)
  }
  if (group != "analysis") details["Cache"] <- pl_cache_dir()
  packages <- record("R packages missing", pl_setup_r_packages(group, check_only || fresh))
  # Compare only the requested group. An inventory or verification never installs anything.
  if (packages) {
    roots <- unlist(pl_setup_package_set(group), use.names = FALSE)
    repaired <- tryCatch(pl_match_versions(roots, check_only = check_only || fresh),
                         error = function(e) {
                           errors[["Versions"]] <<- conditionMessage(e)
                           details[["Versions"]] <<- paste("unavailable ·", conditionMessage(e))
                           FALSE
                         })
    if (isTRUE(repaired)) packages <- FALSE   # Test the repaired library with no stale namespaces.
  }
  # A package may have compiled successfully while this worker still has an older
  # dependency loaded. Recheck once in a clean process with the same library order.
  # Do this only when every requested package has a directory on disk. A real import
  # failure must remain visible, and the second process cannot repeat package installation.
  if (!packages && !check_only && !fresh && requireNamespace("callr", quietly = TRUE)) {
    wanted <- unlist(pl_setup_package_set(group), use.names = FALSE)
    if (all(vapply(wanted, function(p) nzchar(system.file(package = p)), logical(1)))) {
      return(callr::r(function(group, probe, project) {
        setwd(project)
        for (file in list.files("R", full.names = TRUE, pattern = "[.]R$")) source(file)
        pl_setup_environment()
        pl_setup_backends(group, check_only = FALSE, probe = probe, fresh = TRUE)
      }, args = list(group, probe, getwd()), libpath = .libPaths()))
    }
  }
  # An unrelated missing dependency must not disqualify a usable group in the full report.
  usable <- function(name) packages || all(vapply(unlist(pl_setup_package_set(name)), requireNamespace,
                                                   logical(1), quietly = TRUE))
  # Load the bundled input only once and only for explicitly requested functional checks.
  example <- NULL
  counts <- function() {
    if (is.null(example)) example <<- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
    example
  }
  verify <- function(id, available) {
    if (!available) return(record(id, stop("See the dependency or file error above.")))
    record(id, if (probe) paste("ready ·", pl_setup_probe(id, counts())) else "ready · local dependencies checked")
  }
  if (group %in% c("analysis", "all")) verify("analysis", usable("analysis"))
  if (group %in% c("singler", "all")) {
    singler <- usable("singler")
    for (loader in c("MonacoImmuneData", "HumanPrimaryCellAtlasData")) {
      ok <- singler && record(paste("Reference", loader), pl_setup_reference(loader, check_only))
      for (id in names(Filter(function(ref) identical(ref$loader, loader), pl_references()))) verify(id, ok)
    }
    if (singler) details["local_ref"] <- "ready · supply your own trusted reference"
  }
  if (group %in% c("celltypist", "all")) {
    # Imports create model and plotting directories even before prediction. Keep them temporary on checks.
    if (check_only) {
      keys <- c("CELLTYPIST_FOLDER", "MPLCONFIGDIR", "NUMBA_CACHE_DIR")
      previous <- Sys.getenv(keys, unset = NA_character_)
      scratch <- tempfile("celltypist-check-")
      do.call(Sys.setenv, setNames(as.list(file.path(scratch, keys)), keys))
      on.exit({
        if (anyNA(previous)) Sys.unsetenv(keys[is.na(previous)])
        if (any(!is.na(previous))) do.call(Sys.setenv, as.list(previous[!is.na(previous)]))
        unlink(scratch, recursive = TRUE)
      }, add = TRUE)
    }
    bridge <- usable("celltypist")
    python <- record("CellTypist Python", pl_setup_python(check_only))
    for (id in c("immune_high", "immune_low")) {
      name <- paste("Model", pl_references()[[id]]$file)
      ok <- bridge && (python || check_only) && record(name, pl_setup_model(id, check_only))
      verify(id, ok && python)
    }
  }
  list(ok = !length(errors), group = group, details = details, errors = errors)
}
