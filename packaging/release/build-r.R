# Release machine only. From the project root, run with stock R 4.6 and Python 3.9+.
# Rscript --vanilla packaging/release/build-r.R dist
# This downloads verified files. It never installs packages or changes the library path.
source("R/setup_plan.R")
source("R/setup_macos.R")

build <- function(out, de_only) {
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output directory")
  out <- normalizePath(out, mustWork = TRUE)
  # Build beside the destination. A failed transfer must not leave partial release assets.
  stage <- tempfile(".r-release-", tmpdir = out)
  if (!dir.create(stage)) stop("Cannot create temporary build directory")
  on.exit(unlink(stage, recursive = TRUE))
  input <- file.path(stage, "binary")
  stopifnot(dir.create(input))
  # An empty inventory makes the plan independent of the maintainer's installed packages.
  empty <- setNames(character(), character())
  core <- pl_mac_plan(pl_setup_core(), installed = empty)$records$package
  writeLines(core, file.path(stage, "basic.txt"))
  lock <- read.delim("tools/macos-arm64-r46.tsv", colClasses = "character")
  full <- pl_mac_plan(lock$package, installed = empty)$records
  names <- c("R-basic-macos-arm64-r46.tar", "R-extra-macos-arm64-r46.tar", "R-sources-macos-arm64-r46.tar")
  if (de_only) {
    names <- character()
    full <- full[full$package %in% c("DESeq2", "locfit", "MAST", "progress", "hms", "harmony", "RhpcBLASctl"), ]
  }
  names <- c(names, "R-de-macos-arm64-r46.tar")
  if (any(file.exists(file.path(out, names)))) stop("Move the existing R archives before rebuilding.")
  # Use the installer's URL, filename and verification logic for the requested packages.
  pl_mac_fetch(full, input)
  # The packer validates the exact snapshot inputs, includes sources and normalizes tar headers.
  args <- c("packaging/release/pack-r.py", stage, file.path(R.home("share"), "licenses"), if (de_only) "--de-only")
  status <- system2("python3", shQuote(args))
  if (status != 0L) stop("Could not build the complete set of R release files")
  # Never publish a different tar under an existing installer digest.
  pinned <- setdiff(names, "R-sources-macos-arm64-r46.tar")
  checks <- unname(tools::sha256sum(file.path(stage, pinned)))
  if (!identical(checks, unname(pl_release_pins()[pinned]))) stop("Archive pins differ from the app")
  for (asset in names) {
    if (!file.rename(file.path(stage, asset), file.path(out, asset))) stop("Cannot place ", asset)
  }
}
args <- commandArgs(TRUE)
if (length(args) != 1L && !identical(args[-1L], "--de-only")) stop("Supply the output directory and optional --de-only")
build(args[[1]], length(args) == 2L)
