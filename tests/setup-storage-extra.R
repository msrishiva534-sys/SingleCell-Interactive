# Additional macOS regression checks. All filesystem work uses a simulated home in tempdir().
local({
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME", "PENCIL_CACHE", "PENCIL_DEMO_DIR",
                 "PENCIL_CELLTYPIST_MODELS", "PENCIL_CELLTYPIST_PYTHON", "GYPSUM_CACHE_DIR", "CELLTYPIST_FOLDER"))
  home <- tempfile("Test [home] ")
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  root <- pl_setup_root()
  stopifnot(startsWith(root, paste0(home, "/")), dir.create(root, recursive = TRUE), pl_storage_root_allowed(root))
  Sys.setenv(PENCIL_SETUP_HOME = root)
  stopifnot(!pl_storage_root_allowed(root))
  Sys.unsetenv("PENCIL_SETUP_HOME")
  container <- dirname(root)
  alt <- tempfile()
  stopifnot(file.rename(container, alt), file.symlink(alt, container), !pl_storage_root_allowed(root))
  stopifnot(file.rename(container, tempfile()), file.rename(alt, container), pl_storage_root_allowed(root))
  cat("PASS default path guard excludes overrides and linked ancestors\n")
  reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  put <- function(path, value = "research") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(value, path)
  }
  install <- function(id, path, value) {
    before <- pl_storage_before(root, id)
    stopifnot(!is.null(before))
    put(path, value)
    stopifnot(pl_storage_record(root, id, before))
  }
  py <- "python:venv"
  pp <- pl_storage_path(root, py)
  outside <- tempfile("Other study ")
  put(file.path(outside, "script"))
  before <- pl_storage_before(root, py)
  put(file.path(pp, "bin", "foo [1]"), "synthetic")
  stopifnot(file.symlink(outside, file.path(pp, "bin", "outside")),
            file.symlink(file.path(outside, "script"), file.path(pp, "bin", "python")),
            pl_storage_record(root, py, before))
  token <- pl_storage_preview(root, py)
  pl_storage_remove(root, py, token)
  stopifnot(!dir.exists(pp), identical(readLines(file.path(outside, "script")), "research"))
  cat("PASS Python links are removed without touching their targets\n")
  pkg <- "pkg:shiny"
  desc <- file.path(pl_storage_path(root, pkg), "DESCRIPTION")
  install(pkg, desc, "synthetic")
  token <- pl_storage_preview(root, pkg)
  pl_storage_remove(root, pkg, token)
  stopifnot(!file.exists(desc), !dir.exists(dirname(desc)))
  cat("PASS unmodified package tree can be removed\n")
  id <- "demo:baron"
  path <- pl_storage_path(root,id)
  install(id, path, "synthetic")
  token <- pl_storage_preview(root, id)
  replacement <- tempfile()
  put(replacement, "synthetic")
  save <- tempfile()
  stopifnot(file.rename(path, save), file.rename(replacement, path))
  reject(pl_storage_remove(root, id, token))
  stopifnot(identical(readLines(path), "synthetic"),file.rename(path, replacement), file.rename(save, path))
  link <- tempfile()
  stopifnot(file.link(path, link))
  reject(pl_storage_remove(root, id, token))
  stopifnot(identical(readLines(path), "synthetic"), identical(readLines(link), "synthetic"))
  cat("PASS byte-identical replacements and new hard links stay untouched\n")
  # Reproduce a file change between the preflight check and staged verification.
  ids <- c("model:Immune_All_High", "model:Immune_All_Low")
  paths <- vapply(ids, function(x) pl_storage_path(root, x), character(1), USE.NAMES = FALSE)
  for (i in seq_along(ids)) install(ids[i], paths[i], "trained")
  token <- pl_storage_preview(root, ids)
  snapshot <- pl_storage_snapshot
  pl_storage_snapshot <- function(path, id, ...) {
    if (basename(path) == "2" && startsWith(basename(dirname(path)), ".removal-")) put(path, "changed")
    snapshot(path, id, ...)
  }
  reject(pl_storage_remove(root, ids, token))
  stopifnot(identical(readLines(paths[1]), "trained"), identical(readLines(paths[2]), "changed"),
            !dir.exists(file.path(root, "setup.lock")), !length(list.files(root, pattern = "^[.]removal-", all.files = TRUE)))
  cat("PASS a change during staging rolls back all moves\n")
})
