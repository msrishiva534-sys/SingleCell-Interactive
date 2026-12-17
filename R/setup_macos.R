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

# These digests ship with the installer. Never trust a checksum fetched with a failed download.
pl_release_pins <- function() c(
  "R-basic-macos-arm64-r46.tar" = "51f7d65773e0dbd2832b0f3b20935f337d69022e882904c7d46e2d35f144fd0a",
  "R-extra-macos-arm64-r46.tar" = "8bf29b6ad5515cf4078d8e4fb274fbf1b093c9df9a76bf181146b5306bd7d6c1",
  "Python-macos-arm64-py312.tar" = "b076876057994a8e16dce8cff13f8cd5375eb53526e70bb88d06f1d5ba401e11",
  "cpython-macos-arm64-py312.tar.gz" = "8f49cf65aeaf5f9e412ba809c8fd298bdd062e51995dcbe68fc566d70495ead4"
)

# Pin the release as well as the bytes. Older apps must not follow a newer dependency set.
pl_release_root <- function() "https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/v0.2.1/"

pl_release_asset <- function(name, folder, download = utils::download.file) {
  pins <- pl_release_pins()
  if (!is.character(name) || length(name) != 1L || !name %in% names(pins))
    stop("Unknown dependency archive.")
  target <- file.path(folder, name)
  # Stock R 4.6 can verify Basic before any packages exist. Earlier Python setups have digest.
  valid <- function(path) {
    if (!file.exists(path)) return(FALSE)
    actual <- if ("sha256sum" %in% getNamespaceExports("tools")) unname(tools::sha256sum(path)) else
      digest::digest(file = path, algo = "sha256")
    identical(actual, pins[[name]])
  }
  # Reuse the same verified tar across groups in this worker. It expires with the R session.
  if (valid(target)) return(target)
  part <- tempfile("archive-", tmpdir = folder)
  on.exit(unlink(part))
  local_dir <- Sys.getenv("SCI_RELEASE_DIR")
  message("Recovering dependencies from ", if (nzchar(local_dir)) "local release files" else "GitHub Releases",
          " · ", name)
  # Allow a lab to stage the identical release files locally. Never accept alternate URLs or hashes.
  timeout <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(timeout), add = TRUE)
  ok <- tryCatch({
    if (nzchar(local_dir)) file.copy(file.path(local_dir, name), part) else
      isTRUE(suppressWarnings(download(paste0(pl_release_root(), name), part,
                                        mode = "wb", quiet = TRUE)) == 0L)
  }, error = function(e) FALSE)
  if (!ok || !valid(part)) stop("Release download or SHA-256 verification failed for ", name,
                                ". Check the connection or staged release files and retry.")
  if (!file.rename(part, target)) stop("Could not stage the verified dependency archive.")
  target
}

# Fetch small batches with a timeout. Each mirror must match its own exact digest.
# The alternate CRAN URL also covers a temporary outage at the dated snapshot.
pl_mac_fetch <- function(records, folder, download = utils::download.file,
                         project = ".", archive_dir = folder) {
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
  # A failed batch should not trigger hundreds of further requests to an unavailable repository.
  # Once a release tar is needed, use it for the remaining requested members of that group.
  remaining <- seq_along(paths)
  while (length(remaining)) {
    batch <- head(remaining, 8L)
    failed <- fetch(batch, primary, expected)
    if (length(failed)) failed <- fetch(failed, retry, records$sha256)
    remaining <- setdiff(remaining, setdiff(batch, failed))
    if (!length(failed)) next
    # Calculate Basic from the lock, not from whichever packages happen to be installed.
    basic <- pl_mac_plan(pl_setup_core(), project, installed = setNames(character(), character()))$expected
    groups <- ifelse(records$package %in% names(basic), "R-basic-macos-arm64-r46.tar",
                     "R-extra-macos-arm64-r46.tar")
    for (name in unique(groups[failed])) {
      ids <- remaining[groups[remaining] == name]
      archive <- pl_release_asset(name, archive_dir, download)
      # Extract only the locked leaf filenames. A failed mirror may have left partial files.
      unlink(paths[ids])
      status <- utils::untar(archive, files = names[ids], exdir = folder, tar = "/usr/bin/tar")
      if (!isTRUE(status == 0L) || !all(file.exists(paths[ids])))
        stop("Incomplete release archive ", name, ". No replacement packages were installed.")
      # CRAN's snapshot and public mirror can package the same version with different bytes.
      actual <- unname(tools::sha256sum(paths[ids]))
      valid <- actual == expected[ids] | actual == records$sha256[ids]
      if (!isTRUE(all(valid))) stop("Package SHA-256 verification failed inside ", name, ".")
      remaining <- setdiff(remaining, ids)
    }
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
  files <- pl_mac_fetch(rows, tmp, project = project, archive_dir = tempdir())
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
