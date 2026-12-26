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
  "R-de-macos-arm64-r46.tar" = "5c436993b798ef89809f0627369fb731b013e04ec41ff186b6dc1bfc583c2fba",
  "Python-macos-arm64-py312.tar" = "b076876057994a8e16dce8cff13f8cd5375eb53526e70bb88d06f1d5ba401e11",
  "cpython-macos-arm64-py312.tar.gz" = "8f49cf65aeaf5f9e412ba809c8fd298bdd062e51995dcbe68fc566d70495ead4"
)

# Pin the release as well as the bytes. Older apps must not follow a newer dependency set.
pl_release_root <- function(name = "") {
  tag <- if (identical(name, "R-de-macos-arm64-r46.tar")) "v0.3.0" else "v0.2.1"
  paste0("https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/", tag, "/")
}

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
      isTRUE(suppressWarnings(download(paste0(pl_release_root(name), name), part,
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
    # The supplement contains the seven packages added since the original archives.
    groups[records$package %in% c("DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl")] <- "R-de-macos-arm64-r46.tar"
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
pl_mac_publish <- function(packages, stage, lib, backup, replace = TRUE) {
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
    if (file.exists(dest) && !dir.exists(dest) || utils::file_test("-L", dest))
      stop("Unexpected file or link at ", dest)
    if (dir.exists(dest)) {
      if (!replace) stop("Existing directory left unchanged at ", dest)
      if (!file.rename(dest, file.path(backup, p))) stop("Cannot back up ", p)
      saved <- c(saved, p)
    }
    if (!file.rename(file.path(stage, p), dest)) stop("Cannot install ", p)
    placed <- c(placed, p)
  })
  complete <- TRUE
}

# Inspect only known R 4.6 libraries. Never put another installation on the search path.
pl_mac_reuse_roots <- function() {
  # An isolated clean-install test must not borrow packages from the host framework.
  if (identical(Sys.getenv("SCI_REUSE_R_PACKAGES"), "0")) return(character())
  root <- pl_setup_root()
  candidates <- c(file.path(root, c("resolved", "rlib", "test-rlib", "user-rlib")),
                  path.expand("~/Library/R/arm64/4.6/library"),
                  "/Library/Frameworks/R.framework/Versions/4.6/Resources/library",
                  .Library)
  unique(normalizePath(candidates[dir.exists(candidates)], mustWork = FALSE))
}

# An installed tree differs from its compressed archive. Reproduce the build-time
# digest of every relative filename and every byte, without loading the package.
pl_mac_tree_hash <- function(path) {
  # Never follow links, read devices or hash named pipes in an outside package.
  other <- system2("/usr/bin/find", c(shQuote(path), "!", "-type", "d", "!", "-type", "f",
                                     "-print"), stdout = TRUE, stderr = TRUE)
  if (length(other) || !is.null(attr(other, "status"))) return(NA_character_)
  # Byte order makes the result independent of Finder and the user's locale.
  files <- list.files(path, all.files = TRUE, recursive = TRUE, no.. = TRUE)
  if (!length(files) || any(grepl("[\r\n]", files))) return(NA_character_)
  files <- sort(enc2utf8(files), method = "radix")
  hashes <- unname(tools::sha256sum(file.path(path, files)))
  if (anyNA(hashes)) return(NA_character_)
  # Two spaces separate a fixed-width SHA-256 from each UTF-8 path.
  manifest <- paste0(hashes, "  ", files, "\n", collapse = "")
  tools::sha256sum(bytes = charToRaw(enc2utf8(manifest)))
}

# macOS cp -c requests copy-on-write on APFS. Never hard-link a mutable package.
# On a volume without cloning, cp can make an independent ordinary copy instead.
pl_mac_clone <- function(src, dest) {
  # Preserve links as links so the staged check can reject them.
  isTRUE(system2("/bin/cp", c("-cRP", shQuote(src), shQuote(dest)),
                 stdout = FALSE, stderr = FALSE) == 0L)
}

# Try one candidate in the private staging area. Any miss leaves a clean destination.
pl_mac_try_local <- function(src, dest, row, allowed) {
  if (!dir.exists(src) || nzchar(Sys.readlink(src))) return(FALSE)
  # Check inexpensive metadata first. A matching version alone never authorizes reuse.
  desc <- file.path(src, "DESCRIPTION")
  if (nzchar(Sys.readlink(desc)) || !isTRUE(file.size(desc) > 0L)) return(FALSE)
  info <- read.dcf(desc, fields = c("Package", "Version"))
  if (nrow(info) != 1L || info[1, 1] != row$package || info[1, 2] != row$version) return(FALSE)
  # Check the isolated copy, so a concurrent RStudio update cannot change verified bytes.
  # Keep rejected files outside the staged library, including when cleanup fails.
  candidate <- tempfile("candidate-", tmpdir = dirname(dirname(dest)))
  on.exit(unlink(candidate, recursive = TRUE, expand = FALSE))
  if (!pl_mac_clone(src, candidate)) return(FALSE)
  if (!pl_mac_tree_hash(candidate) %in% allowed) return(FALSE)
  file.rename(candidate, dest)
}

# Only builds tied to this release's pinned archives may replace downloads.
pl_mac_reuse <- function(rows, stage, project) {
  roots <- pl_mac_reuse_roots()
  if (!length(roots)) return(character())
  file <- file.path(project, "tools", "macos-arm64-r46-reuse.tsv")
  # Older source bundles without the optional manifest keep the normal download path.
  if (!file.exists(file)) return(character())
  pins <- tryCatch(read.delim(file, colClasses = "character", quote = "", na.strings = NULL),
                   error = function(e) NULL)
  if (!identical(names(pins), c("package", "version", "archive", "tree"))) return(character())
  valid <- grepl("^[a-f0-9]{64}$", pins$archive) & grepl("^[a-f0-9]{64}$", pins$tree)
  pins <- pins[valid, , drop = FALSE]
  hits <- character()
  for (i in seq_len(nrow(rows))) {
    row <- rows[i, ]
    # celldex is built locally from source, so it has no pinned binary tree.
    if (row$source == "data") next
    ids <- pins$package == row$package & pins$version == row$version &
      pins$archive %in% c(row$sha256, row$snapshot)
    allowed <- pins$tree[ids]
    if (!length(allowed)) next
    dest <- file.path(stage, row$package)
    for (root in roots) {
      # A broken candidate in one library must not hide a good copy in the next.
      src <- file.path(root, row$package)
      ok <- tryCatch(suppressWarnings(pl_mac_try_local(src, dest, row, allowed)),
                     error = function(e) FALSE)
      if (isTRUE(ok)) {
        hits <- c(hits, row$package)
        break
      }
    }
  }
  hits
}

# Caller holds the setup lock. No global library, shell profile or developer tools
# are modified. Stage on the destination volume for atomic directory renames.
pl_mac_install <- function(packages, project = ".", report = NULL) {
  plan <- pl_mac_plan(packages, project)
  if (!length(plan$drift)) return(invisible(FALSE))
  lib <- pl_mac_library()
  tmp <- tempfile(".install-", tmpdir = dirname(lib))
  if (!dir.create(tmp, mode = "0700")) stop("Cannot stage packages in ", dirname(lib))
  stage <- file.path(tmp, "packages")
  backup <- file.path(tmp, "previous")
  # In a failed rollback the backup may hold the only usable copy.
  on.exit(if (!length(list.files(backup, all.files = TRUE, no.. = TRUE))) unlink(tmp, recursive = TRUE, expand = FALSE))
  stopifnot(dir.create(stage), dir.create(backup))
  rows <- plan$records[match(plan$drift, plan$records$package), , drop = FALSE]
  # Keep local and remote packages in a single transaction with the original rollback list.
  reused <- pl_mac_reuse(rows, stage, project)
  remote <- rows[!rows$package %in% reused, , drop = FALSE]
  message("Verified ", length(reused), " local R packages for reuse. Downloading ", nrow(remote), ".")
  # Even archive fallback must receive only the missing or incompatible names.
  files <- if (nrow(remote)) pl_mac_fetch(remote, tmp, project = project, archive_dir = tempdir())
  binary <- remote$source != "data"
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
  # Both network installs and verified local copies belong to this private
  # library. The original R packages used as copy sources are never targets.
  root <- dirname(lib)
  track <- exists("pl_storage_before", mode = "function") && pl_storage_root_allowed(root)
  if (track) {
    pl_storage_catalog(project)  # run.R may have been sourced outside the project.
    ids <- paste0("pkg:", rows$package)
    # Seal the exact verified installation while still in private staging.
    # An unrelated file added after publication will invalidate this receipt.
    sealed <- Map(pl_storage_seal, file.path(stage, rows$package), ids)
    prior <- lapply(ids, function(id) pl_storage_before(root, id))
    if (any(vapply(prior, is.null, logical(1))))
      stop("An existing package needs repair. Move it aside in the private library first. ", lib)
  }
  pl_mac_publish(rows$package, stage, lib, backup, replace = !track)
  if (track) for (i in seq_along(ids)) pl_storage_record(root, ids[i], prior[[i]], sealed[[i]])
  # Custom installations have no receipts. Retain any replaced private copies
  # for inspection instead of discarding unknown files after a successful repair.
  if (length(list.files(backup, all.files = TRUE, no.. = TRUE)))
    message("Previous private packages preserved at ", backup)
  # The launcher can explain which work already finished before the wizard appeared.
  if (is.function(report)) report(c(reused = length(reused), retrieved = nrow(remote)))
  invisible(TRUE)
}
