# Exercise the source-launch maintenance handoff with synthetic packages only.
local({
  for (piece in c("plan", "macos", "demos", "storage"))
    source(paste0("R/setup_", piece, ".R"), local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME"))
  home <- normalizePath(tempdir())
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  root <- pl_setup_root()
  stopifnot(dir.create(root, recursive = TRUE), pl_storage_root_allowed(root))
  put <- function(path, content) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(content, path)
    path
  }
  add <- function(id, receipt = TRUE, directory = FALSE) {
    path <- pl_storage_path(root, id)
    before <- pl_storage_before(root, id, path)
    put(if (directory) file.path(path, "DESCRIPTION") else path, id)
    if (receipt) stopifnot(pl_storage_record(root, id, before))
    path
  }
  payload <- function(preview) list(singlecell_storage = TRUE, preview = preview)
  confirm <- function(...) TRUE
  reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  owned <- add("pkg:shiny", directory = TRUE)
  unrecorded <- add("pkg:Matrix", receipt = FALSE, directory = TRUE)
  changed <- add("pkg:digest", directory = TRUE)
  put(file.path(changed, ".notes"), "new file")
  demo <- add("demo:baron")
  marker <- add("setup:marker")
  original <- put(file.path(home, "Original R Library/shiny/DESCRIPTION"), "Original")
  export <- put(file.path(root, "export/my-results.csv"), "Keep this")
  checkout <- put(file.path(home, "My Source/run.R"), "Keep this too")
  paths <- c(owned, unrecorded, changed, demo, marker, original, export, checkout)
  untouched <- tools::sha256sum(c(file.path(owned, "DESCRIPTION"), original, export, checkout))
  reject(pl_storage_source_preview(root, "../rlib"))
  reject(pl_storage_source_preview(root, c("basic", "basic")))
  planned <- pl_storage_source_preview(root, uninstall = TRUE)
  stopifnot(identical(planned$ids, "pkg:shiny"), all(file.exists(paths)))
  stopifnot(identical(pl_storage_source_finish(root, payload(planned), dialog = function(...) FALSE), FALSE),
            all(file.exists(paths)), identical(untouched, tools::sha256sum(names(untouched))))
  cat("PASS native cancel and review do not alter any files\n")
  malformed <- planned
  malformed$ids <- "demo:baron"
  reject(pl_storage_source_finish(root, payload(malformed), dialog = confirm))
  put(file.path(owned, ".changed-after-preview"), "new")
  reject(pl_storage_source_finish(root, payload(planned), dialog = confirm))
  stopifnot(all(file.exists(paths)))
  stopifnot(file.remove(file.path(owned, ".changed-after-preview")))
  planned <- pl_storage_source_preview(root, uninstall = TRUE)
  Sys.setenv(PENCIL_SETUP_HOME = root)
  reject(pl_storage_source_finish(root, payload(planned), dialog = confirm))
  Sys.unsetenv("PENCIL_SETUP_HOME")
  stopifnot(all(file.exists(paths)))
  cat("PASS stale previews, custom runtimes and non-package uninstall targets are rejected\n")
  result <- pl_storage_source_finish(root, payload(planned), dialog = confirm)
  stopifnot(grepl("Removed 1 verified", result), !file.exists(owned),
            all(file.exists(paths[-1L])), identical(untouched[-1L], tools::sha256sum(names(untouched)[-1L])))
  reject(pl_storage_source_finish(root, payload(planned), dialog = confirm))
  cat("PASS uninstall deletes only the verified private package, not originals, checkout, downloads or exports\n")
  # Browser requests cannot turn a package uninstall into a data deletion.
  reject(pl_storage_source_preview(root, "demos"))
  forged <- list(mode="manage",groups="demos",token=pl_storage_preview(root,"demo:baron"))
  reject(pl_storage_source_finish(root, payload(forged), dialog=confirm))
  stopifnot(all(file.exists(c(demo, unrecorded, changed, marker, original, export, checkout))))
  cat("PASS source uninstall refuses non-package categories and forged maintenance requests\n")
})
