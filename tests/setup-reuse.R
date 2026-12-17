# Exercise the same staging and publish functions as the DMG, without network access.
local({
  source("R/setup_plan.R", local = TRUE)
  source("R/setup_macos.R", local = TRUE)
  root <- tempfile("Mac library with spaces ")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  pl_setup_root <- function() root
  dir.create(pl_mac_library())
  dir.create(file.path(root, "tools"))
  # Use two real, small R packages from stock R as local files. Never alter their originals.
  source_lib <- file.path(root, "other R")
  dir.create(source_lib)
  # Reproduce a clean machine even on a test host with a populated system library.
  prior <- Sys.getenv("SCI_REUSE_R_PACKAGES", unset = NA_character_)
  Sys.setenv(SCI_REUSE_R_PACKAGES = "0")
  stopifnot(!length(pl_mac_reuse_roots()))
  if (is.na(prior)) Sys.unsetenv("SCI_REUSE_R_PACKAGES") else Sys.setenv(SCI_REUSE_R_PACKAGES = prior)
  pl_mac_reuse_roots <- function() source_lib
  names <- c("splines", "stats4")
  stopifnot(all(file.copy(file.path(.Library, names), source_lib, recursive = TRUE)))
  # Independently construct the same documented SHA-256 manifest as the release tool.
  fixture_hash <- function(pkg) {
    dir <- file.path(source_lib, pkg)
    paths <- sort(list.files(dir, recursive = TRUE, all.files = TRUE), method = "radix")
    contents <- unname(tools::sha256sum(file.path(dir, paths)))
    tools::sha256sum(bytes = charToRaw(paste0(contents, "  ", paths, "\n", collapse = "")))
  }
  hashes <- vapply(names, fixture_hash, character(1))
  versions <- utils::installed.packages(lib.loc = source_lib, noCache = TRUE)[names, "Version"]
  rows <- data.frame(package = names, version = unname(versions), source = "cran",
                     sha256 = c(strrep("1", 64), strrep("2", 64)), snapshot = strrep("a", 64))
  write_pins <- function(archive = rows$sha256) {
    pins <- data.frame(package = names, version = unname(versions), archive, tree = unname(hashes))
    write.table(pins, file.path(root, "tools/macos-arm64-r46-reuse.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)
  }
  write_pins()
  # Supply a tiny dependency graph. Any attempted network request fails the installation.
  pl_mac_plan <- function(packages, project) {
    subset <- rows[match(packages, rows$package), , drop = FALSE]
    list(drift = packages, records = subset)
  }
  requested <- character()
  counts <- NULL
  pl_mac_fetch <- function(records, ...) {
    requested <<- records$package
    stop("Network disabled for the test")
  }
  install <- function(packages) {
    requested <<- character()
    try(pl_mac_install(packages, root, report = function(x) counts <<- x), silent = TRUE)
  }
  # A miss must request just that missing package. Failed mixed batches publish nothing.
  stats <- file.path(source_lib, "stats4")
  stopifnot(file.rename(stats, paste0(stats, ".hold")))
  result <- install(names)
  cat("Network requests for one local and one missing package:", toString(requested), "\n")
  stopifnot(inherits(result, "try-error"), identical(requested, "stats4"),
            !length(list.files(pl_mac_library())), is.null(counts))
  cat("PASS mixed install fetches only the missing package and rolls back failed batches\n")
  stopifnot(file.rename(paste0(stats, ".hold"), stats))
  result <- install(names)
  stopifnot(isTRUE(result), !length(requested), identical(counts, c(reused = 2L, retrieved = 0L)))
  # Simulate an in-place RStudio update. A symlink or hard link would change the app too.
  target <- file.path(pl_mac_library(), "stats4", "DESCRIPTION")
  description <- file.path(stats, "DESCRIPTION")
  before <- readLines(target)
  writeLines(sub("^Version: .*", "Version: 0.1", before), description)
  stopifnot(identical(readLines(target), before), !nzchar(Sys.readlink(dirname(target))))
  cat("PASS offline reuse is independent of changes to the original R package\n")
  expect_miss <- function() {
    result <- install("stats4")
    stopifnot(inherits(result, "try-error"), identical(requested, "stats4"),
              identical(readLines(target), before))
  }
  expect_miss()
  writeLines(before, description)
  stopifnot(identical(fixture_hash("stats4"), hashes[["stats4"]]))
  cat("PASS a different version is fetched without replacing a working installation on failure\n")
  # Keep the version and path unchanged but replace real code.
  code <- file.path(stats, "R", "stats4")
  original <- readBin(code, "raw", file.size(code))
  writeLines("changed", code)
  expect_miss()
  writeBin(original, code)
  cat("PASS modified code with the correct version cannot be reused\n")
  # A link to the real bytes must be rejected even if its checksum would match.
  stopifnot(file.rename(code, paste0(code, ".saved")))
  saved <- file.path(root, "saved")
  stopifnot(file.rename(paste0(code, ".saved"), saved), file.symlink(saved, code))
  expect_miss()
  unlink(code)
  stopifnot(file.rename(saved, code))
  cat("PASS symbolic links cannot escape the private package library\n")
  write_pins(rep(strrep("b", 64), 2))
  expect_miss()
  cat("PASS reuse fingerprints from a different archive lock are ignored\n")
  write_pins()
  # Search past an unusable first location even if its package name is correct.
  stale <- file.path(root, "stale")
  dir.create(stale)
  stopifnot(file.copy(stats, stale, recursive = TRUE))
  writeLines("unexpected", file.path(stale, "stats4", ".extra"))
  pl_mac_reuse_roots <- function() c(stale, source_lib)
  stopifnot(isTRUE(install("stats4")), !length(requested),
            !file.exists(file.path(pl_mac_library(), "stats4", ".extra")))
  cat("PASS rejected files stay outside staging and a later valid library is reused\n")
  # An incompatible shape, unreadable file or failed clone should fall back cleanly.
  pl_mac_clone <- function(...) FALSE
  expect_miss()
  cat("PASS a failed local clone falls back to the usual download path\n")
})
