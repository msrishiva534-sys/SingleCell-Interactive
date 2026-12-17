# Run with Rscript --vanilla tests/setup-storage.R. Only synthetic files in tempdir() are touched.
local({
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME", "PENCIL_CACHE", "PENCIL_DEMO_DIR",
                 "PENCIL_CELLTYPIST_MODELS", "PENCIL_CELLTYPIST_PYTHON", "GYPSUM_CACHE_DIR", "CELLTYPIST_FOLDER"))
  root <- tempfile("Storage with spaces ")
  stopifnot(dir.create(root))
  pl_setup_root <- function() root
  pl_storage_root_allowed <- function(root) TRUE  # Only this temporary fixture acts as the default runtime.
  reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  put <- function(path, value = "research") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(value, path)
  }
  install <- function(id, path, value) {
    before <- pl_storage_before(root, id)
    put(path, value)
    pl_storage_record(root, id, before)
  }

  demo <- "demo:baron"
  archive <- file.path(root, "data", "GSE84133_RAW.tar")
  model <- "model:Immune_All_High"
  weights <- file.path(root, "models", "Immune_All_High.pkl")
  pkg <- "pkg:shiny"
  description <- file.path(pl_mac_library(root), "shiny", "DESCRIPTION")
  protected <- file.path(root, c("data/.notes", "data/analysis.rds", "user-rlib/shiny/DESCRIPTION",
                                  "rlib/shiny/DESCRIPTION", "resolved/shiny/DESCRIPTION", "study.tsv"))
  for (path in protected) put(path)
  intact <- function() stopifnot(all(vapply(protected, function(p) identical(readLines(p), "research"), logical(1))))

  put(description)
  put(weights)
  for (id in c(pkg, model)) {
    # A setup pass that finds an existing resource cannot appropriate it.
    prior <- pl_storage_before(root, id)
    try(pl_storage_record(root, id, prior), silent = TRUE)
    reject(pl_storage_preview(root, id))
  }
  stopifnot(identical(readLines(description), "research"), identical(readLines(weights), "research"))
  cat("PASS existing package and model stay unowned even when names match\n")

  install(demo, archive, "sample")
  token <- pl_storage_preview(root, demo)
  for (id in c("../study.tsv", "demo:../study.tsv", "pkg:../rlib/shiny", "demo:unknown", NA_character_))
    reject(pl_storage_preview(root, c(demo, id)))
  reject(pl_storage_remove(root, demo, "wrong token"))
  release <- pl_setup_acquire(root)
  reject(pl_storage_remove(root, demo, token))
  release()
  stopifnot(identical(readLines(archive), "sample"))
  intact()
  cat("PASS preview is read-only and rejects unknown selections, missing proof and a busy installer\n")

  # The previous, unowned model is moved away before the synthetic install.
  original <- file.path(root, "original.pkl")
  stopifnot(file.rename(weights, original))
  install(model, weights, "trained")
  both <- c(demo, model)
  token <- pl_storage_preview(root, both)
  reject(pl_storage_remove(root, demo, token))
  put(weights, "changed")                            # Equal size, different bytes.
  reject(pl_storage_remove(root, both, token))
  reject(pl_storage_preview(root, model))
  stopifnot(identical(readLines(archive), "sample"), identical(readLines(weights), "changed"))
  cat("PASS a changed selection or one edited item blocks the entire removal\n")

  if (.Platform$OS.type == "unix") {
    token <- pl_storage_preview(root, demo)
    outside <- tempfile("Other study ")
    stopifnot(file.rename(dirname(archive), outside), file.symlink(outside, dirname(archive)))
    reject(pl_storage_preview(root, demo))
    reject(pl_storage_remove(root, demo, token))
    stopifnot(identical(readLines(file.path(outside, basename(archive))), "sample"))
    # Move the link itself out of the way before restoring the original directory.
    stopifnot(file.rename(dirname(archive), tempfile()), file.rename(outside, dirname(archive)))
    saved <- tempfile()
    stopifnot(file.rename(archive, saved), file.symlink(saved, archive))
    reject(pl_storage_preview(root, demo))
    reject(pl_storage_remove(root, demo, token))
    stopifnot(identical(readLines(saved), "sample"), nzchar(Sys.readlink(archive)))
    stopifnot(file.rename(archive, tempfile()), file.rename(saved, archive))
    cat("PASS neither a symlinked parent nor a symlinked file grants removal authority\n")
  }
  token <- pl_storage_preview(root, demo)
  pl_storage_remove(root, demo, token)
  stopifnot(!file.exists(archive), identical(readLines(weights), "changed"),
            identical(readLines(original), "research"), identical(readLines(description), "research"))
  intact()
  reject(pl_storage_remove(root, demo, token))
  cat("PASS removing a recorded demo leaves adjacent research files and existing libraries intact\n")

  stopifnot(file.rename(dirname(description), file.path(root, "original-shiny")))
  install(pkg, description, c("Package: shiny", "Version: 1.0"))
  note <- file.path(dirname(description), ".research")
  put(note)
  reject(pl_storage_preview(root, pkg))
  stopifnot(identical(readLines(note), "research"))
  intact()
  cat("PASS hidden additions protect a previously managed package tree\n")
})
