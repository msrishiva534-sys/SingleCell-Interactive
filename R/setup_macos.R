# Stock R can read this tab-separated lock before jsonlite or renv is installed.
# The binaries target the CRAN Sonoma build, including the R 4.6 ABI and arm64 CPU.
pl_mac_supported <- function() {
  identical(.Platform$pkgType, "mac.binary.sonoma-arm64") &&
    getRversion() >= "4.6.0" && getRversion() < "4.7.0"
}

# Choose a separate, versioned library on first launch. Leave a working earlier
# installation on its existing renv.lock, even when it has no completion marker.
pl_mac_start <- function(project) {
  if (!pl_mac_supported() || pl_mac_active() || !pl_setup_first()) return(invisible())
  core <- pl_setup_core()
  if (all(vapply(core, function(p) nzchar(system.file(package = p)), logical(1))) &&
      !length(pl_version_plan(core, project)$drift)) return(invisible())
  lib <- pl_mac_library()
  if (!dir.create(lib, recursive = TRUE, mode = "0700", showWarnings = FALSE) && !dir.exists(lib))
    stop("Cannot create the private Mac package library at ", lib)
  pl_setup_environment()
}

# Walk only the required dependencies of the selected tools. Keep the supplied
# package inventory optional so this function can also check an empty machine.
pl_mac_plan <- function(packages, project = ".", installed = NULL) {
  db <- utils::read.delim(file.path(project, "tools", "macos-arm64-r46.tsv"),
                          colClasses = "character", na.strings = NULL, quote = "")
  # Reject malformed names, archive sources and checksums before constructing paths.
  valid <- function(hash) grepl("^[a-f0-9]{64}$", hash)
  stopifnot(nrow(db) > 0L, !anyDuplicated(db$package),
            all(grepl("^[A-Za-z][A-Za-z0-9.]*$", db$package)),
            all(grepl("^[0-9][0-9.-]*$", db$version)),
            all(db$source %in% c("cran", "bioc", "data", "univ")),
            all(valid(db$sha256)), all(valid(db$snapshot[db$source == "cran"])),
            identical(db$package[db$source == "data"], "celldex"))
  edges <- setNames(strsplit(db$dependencies, ",", fixed = TRUE), db$package)
  wanted <- unique(unname(packages))
  pending <- wanted
  while (length(pending)) {
    unknown <- setdiff(pending, names(edges))
    if (length(unknown)) stop("No tested Mac package for ", paste(unknown, collapse = ", "))
    pending <- setdiff(unlist(edges[pending], use.names = FALSE), wanted)
    wanted <- c(wanted, pending)
  }
  records <- db[match(wanted, db$package), , drop = FALSE]
  expected <- setNames(records$version, wanted)
  if (is.null(installed)) {
    # Include even recommended packages like Matrix in the private library.
    # A different version in a global library cannot satisfy this profile.
    present <- utils::installed.packages(lib.loc = pl_mac_library(), noCache = TRUE)
    installed <- setNames(present[, "Version"], present[, "Package"])
  }
  have <- installed[wanted]
  list(expected = expected, drift = wanted[is.na(have) | have != expected],
       r = "4.6.1", bioc = "3.24", records = records)
}

# Fetch small batches with a timeout. Each mirror must match its own exact digest.
# The alternate CRAN URL also covers a temporary outage at the dated snapshot.
pl_mac_fetch <- function(records, folder, download = utils::download.file) {
  suffix <- ifelse(records$source == "data", ".tar.gz", ".tgz")
  names <- paste0(records$package, "_", records$version, suffix)
  paths <- file.path(folder, names)
  binary <- "/bin/macosx/sonoma-arm64/contrib/4.6/"
  repos <- c(cran = paste0("https://packagemanager.posit.co/cran/2026-12-16", binary),
             bioc = paste0("https://bioconductor.org/packages/3.24/bioc", binary),
             data = "https://bioconductor.org/packages/3.24/data/experiment/src/contrib/",
             univ = "https://cdn.r-universe.dev/")
  primary <- paste0(repos[records$source], ifelse(records$source == "univ", records$sha256, names))
  expected <- ifelse(records$source == "cran", records$snapshot, records$sha256)
  retry <- paste0(repos[records$source], names)
  is_cran <- records$source == "cran"
  retry[is_cran] <- paste0("https://cloud.r-project.org", binary, names[is_cran])
  # The same two binaries are accessible by both content hash and package name.
  universe <- records$source == "univ"
  retry[universe] <- paste0("https://bioc-release.r-universe.dev", binary, names[universe])
  old <- options(timeout = 120)
  on.exit(options(old))
  fetch <- function(ids, urls, hashes) {
    # libcurl can complete part of a batch even if a different request fails.
    tryCatch(suppressWarnings(download(urls[ids], paths[ids], method = "libcurl",
                                       quiet = TRUE, mode = "wb")), error = function(e) NULL)
    valid <- file.exists(paths[ids])
    found <- ids[valid]
    if (length(found)) valid[valid] <- unname(tools::sha256sum(paths[found])) == hashes[found]
    ids[!valid | is.na(valid)]
  }
  # Retain successful downloads during retries and never install partial files.
  for (batch in split(seq_along(paths), ceiling(seq_along(paths) / 8))) {
    failed <- fetch(batch, primary, expected)
    if (length(failed)) failed <- fetch(failed, retry, records$sha256)
    if (length(failed))
      stop("Download or SHA-256 verification failed for ", paste(names[failed], collapse = ", "),
           ". Check the connection and retry. No unverified package was installed.")
  }
  paths
}

# Publish only a fully validated batch. Keep the previous directories until all
# renames succeed so an interrupted transfer or failed install cannot replace them.
pl_mac_publish <- function(packages, stage, lib, backup) {
  saved <- placed <- character()
  complete <- FALSE
  on.exit(suspendInterrupts({
    if (!complete) {
      restored <- TRUE
      for (p in placed) restored <- file.rename(file.path(lib, p), file.path(stage, p)) && restored
      for (p in saved) restored <- file.rename(file.path(backup, p), file.path(lib, p)) && restored
      if (!restored) stop("Could not restore all packages. Retained previous files at ", backup)
    }
  }))
  # Finish recording each move before handling an interrupt.
  suspendInterrupts(for (p in packages) {
    dest <- file.path(lib, p)
    if (dir.exists(dest)) {
      if (!file.rename(dest, file.path(backup, p))) stop("Cannot back up ", p)
      saved <- c(saved, p)
    }
    if (!file.rename(file.path(stage, p), dest)) stop("Cannot install ", p)
    placed <- c(placed, p)
  })
  complete <- TRUE
}

# Caller holds the setup lock. No global library, shell profile or developer tools
# are modified. Stage on the destination volume for atomic directory renames.
pl_mac_install <- function(packages, project = ".") {
  plan <- pl_mac_plan(packages, project)
  if (!length(plan$drift)) return(invisible(FALSE))
  lib <- pl_mac_library()
  tmp <- tempfile(".install-", tmpdir = dirname(lib))
  if (!dir.create(tmp, mode = "0700")) stop("Cannot stage packages in ", dirname(lib))
  stage <- file.path(tmp, "packages")
  backup <- file.path(tmp, "previous")
  # In a failed rollback the backup may hold the only usable copy.
  on.exit(if (!length(list.files(backup, all.files = TRUE, no.. = TRUE))) unlink(tmp, recursive = TRUE))
  stopifnot(dir.create(stage), dir.create(backup))
  rows <- plan$records[match(plan$drift, plan$records$package), , drop = FALSE]
  message("Installing ", nrow(rows), " verified packages into the private R 4.6 Mac library.")
  files <- pl_mac_fetch(rows, tmp)
  # Local archives prevent install.packages from selecting newer dependencies.
  binary <- rows$source != "data"
  if (any(binary)) utils::install.packages(files[binary], lib = stage, repos = NULL,
                                           type = .Platform$pkgType, quiet = TRUE)
  # celldex has only R code. It must see the staged dependencies during installation.
  if (any(!binary)) {
    previous <- .libPaths()
    on.exit(.libPaths(previous), add = TRUE)
    .libPaths(c(stage, previous))
    utils::install.packages(files[!binary], lib = stage, repos = NULL, type = "source")
  }
  # Installation can return warnings instead of an error. Inspect actual versions.
  db <- utils::installed.packages(lib.loc = stage, noCache = TRUE)
  versions <- setNames(db[, "Version"], db[, "Package"])[rows$package]
  bad <- rows$package[is.na(versions) | versions != rows$version]
  if (length(bad)) stop("Could not install the tested Mac packages ", paste(bad, collapse = ", "))
  pl_mac_publish(rows$package, stage, lib, backup)
  unlink(backup, recursive = TRUE)
  invisible(TRUE)
}
