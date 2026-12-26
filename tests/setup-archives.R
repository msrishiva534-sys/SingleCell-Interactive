# Exercise the real download and extraction functions without opening a network connection.
local({
  source("R/setup_plan.R", local = TRUE)
  source("R/setup_macos.R", local = TRUE)
  temp <- tempfile("release fallback ")
  dir.create(temp)
  on.exit(unlink(temp, recursive = TRUE))
  # Keep the test independent of any local release directory on a maintainer's Mac.
  old <- Sys.getenv("SCI_RELEASE_DIR", unset = NA_character_)
  Sys.unsetenv("SCI_RELEASE_DIR")
  on.exit(if (!is.na(old)) Sys.setenv(SCI_RELEASE_DIR = old), add = TRUE)
  db <- read.delim("tools/macos-arm64-r46.tsv", colClasses = "character")
  # Use actual CRAN and Bioconductor names, with tiny stand-in files and matching test pins.
  rows <- db[match(c("Matrix", "shiny", "SingleR", "celldex", "UCSC.utils", "DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl"), db$package), ]
  files <- paste0(rows$package, "_", rows$version, ifelse(rows$source == "data", ".tar.gz", ".tgz"))
  src <- file.path(temp, "source")
  dir.create(src)
  for (file in files) writeLines(file, file.path(src, file))
  rows$sha256 <- unname(tools::sha256sum(file.path(src, files)))
  cran <- rows$source == "cran"
  rows$snapshot[cran] <- rows$sha256[cran]
  # The dated snapshot can have a different digest from CRAN's build of the same version.
  trusted <- rows$sha256
  rows$sha256[1] <- strrep("a", 64)
  packs <- c("R-basic-macos-arm64-r46.tar", "R-extra-macos-arm64-r46.tar", "R-de-macos-arm64-r46.tar")
  # Create releases outside the destination, just as a remote mirror would.
  pack <- function(id, members) {
    prior <- setwd(src)
    on.exit(setwd(prior))
    utils::tar(file.path(temp, packs[id]), files = members, tar = "internal")
  }
  pack(1, files[1:2])
  pack(2, files[3:5])
  pack(3, files[6:12])
  pins <- setNames(unname(tools::sha256sum(file.path(temp, packs))), packs)
  pl_release_pins <- function() pins
  seen <- character()
  download <- function(url, destfile, ...) {
    seen <<- c(seen, url)
    base <- "https://github.com/msrishiva534-sys/SingleCell-Interactive/releases/download/"
    if (!all(url %in% paste0(base, c("v0.2.1/", "v0.2.1/", "v0.3.0/"), packs)))
      stop("Simulated repository outage")
    stopifnot(length(url) == 1L, file.copy(file.path(temp, basename(url)), destfile, overwrite = TRUE))
    0L
  }
  fetch <- function(id, data = rows, fn = download) {
    dest <- file.path(temp, id)
    dir.create(dest)
    pl_mac_fetch(data, dest, download = fn)
  }
  paths <- fetch("clean")
  stopifnot(identical(basename(paths), files), identical(unname(tools::sha256sum(paths)), trusted),
            identical(sort(basename(seen[startsWith(seen, "https://github.com/")])), sort(packs)))
  cat("PASS missing CRAN, Bioconductor and R-universe packages recovered from three pinned release assets\n")
  # Upgrading a complete installation only needs the supplement.
  seen <- character()
  paths <- fetch("upgrade", rows[6:12, ])
  stopifnot(identical(basename(paths), files[6:12]),
            identical(basename(seen[startsWith(seen, "https://github.com/")]), packs[3]))
  cat("PASS The seven-package supplement leaves both older archives untouched\n")
  # No release download on a healthy primary route.
  healthy <- function(url, destfile, ...) {
    stopifnot(!any(startsWith(url, "https://github.com/")))
    for (i in seq_along(url)) stopifnot(file.copy(file.path(src, basename(url[i])), destfile[i]))
    integer(length(url))
  }
  seen <- character()
  ok <- fetch("normal", rows[1:2, ], healthy)
  stopifnot(length(ok) == 2L, !length(seen))
  cat("PASS healthy primary downloads require no release assets\n")
  # Neither a damaged outer archive nor a wrong member in an otherwise trusted tar is usable.
  bad <- function(expr) {
    result <- try(force(expr), silent = TRUE)
    stopifnot(inherits(result, "try-error"), grepl("SHA-256", result, fixed = TRUE))
  }
  pins[1] <- strrep("0", 64)
  bad(fetch("corrupt", rows[1, ]))
  writeLines("mismatched package", file.path(src, files[1]))
  pack(1, files[1:2])
  pins[1] <- unname(tools::sha256sum(file.path(temp, packs[1])))
  bad(fetch("invalid-member", rows[1, ]))
  cat("PASS archive corruption and a mismatched package inside a verified archive are rejected\n")
  # A missing release must never cause an unpinned install or an apparent success.
  bad(fetch("missing", rows[3, ], function(...) stop("unavailable")))
  stopifnot(inherits(try(pl_release_asset("../bad.tar", temp, download), silent = TRUE), "try-error"))
  cat("PASS simultaneous outages and invalid release asset names fail closed\n")
})
