# An unrelated write after publication must never become part of the app's installation receipt.
local({
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
  if (!pl_mac_supported()) {
    cat("SKIP storage management requires Apple silicon and R 4.6\n")
    return(invisible(NULL))
  }
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME"))
  home <- tempfile("Publication test ")
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  root <- pl_setup_root()
  stopifnot(startsWith(root, paste0(home, "/")), dir.create(pl_mac_library(root), recursive = TRUE),
            pl_storage_root_allowed(root))
  pl_storage_catalog(".")  # Resolve the shipped catalog before replacing dependency discovery.
  pl_mac_plan <- function(packages, project) list(drift = packages,
    records = data.frame(package = packages, version = "1.0", source = "cran"))
  pl_mac_fetch <- function(...) stop("No network expected")
  pl_mac_reuse <- function(rows, stage, project) {
    # The real installed.packages check reads only this metadata. No package code is loaded.
    for (pkg in rows$package) {
      meta <- file.path(stage, pkg, "Meta")
      stopifnot(dir.create(meta, recursive = TRUE))
      saveRDS(list(DESCRIPTION = c(Package = pkg, Version = "1.0")), file.path(meta, "package.rds"))
    }
    rows$package
  }
  publish <- pl_mac_publish
  note <- file.path(pl_mac_library(root), "shiny", "research.txt")
  pl_mac_publish <- function(...) {
    result <- publish(...)
    writeLines("research", note)  # Simulate a concurrent file copy into the published package.
    invisible(result)
  }
  stopifnot(pl_mac_install(c("shiny", "digest")), identical(readLines(note), "research"))
  # A clean package in the same batch proves that receipt collection was active.
  stopifnot(nzchar(pl_storage_preview(root, "pkg:digest")))
  token <- try(pl_storage_preview(root, "pkg:shiny"), silent = TRUE)
  if (!inherits(token, "try-error")) pl_storage_remove(root, "pkg:shiny", token)
  if (!file.exists(note)) stop("Uninstall deleted research.txt added after package publication.")
  stopifnot(identical(readLines(note), "research"), inherits(token, "try-error"))
  cat("PASS a file added after publication keeps the changed package out of uninstall\n")
})
