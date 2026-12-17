# Exercise real package reuse, in-use refusal and cleanup without touching external libraries.
local({
  for (piece in c("plan", "macos", "demos", "storage", "storage_rstudio"))
    source(paste0("R/setup_", piece, ".R"), local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME"))
  home <- tempfile("Cloning check ")
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  root <- pl_setup_root()
  stopifnot(startsWith(root, paste0(home, "/")), dir.create(pl_mac_library(), recursive = TRUE),
            pl_storage_root_allowed(root))
  names <- c("digest","jsonlite")
  originals <- file.path(home, "My R library")
  stopifnot(dir.create(originals), all(file.copy(file.path(.Library, names), originals, recursive = TRUE)))
  pl_mac_reuse_roots <- function() originals
  pl_mac_fetch <- function(...) stop("Unexpected package download")
  before <- vapply(file.path(originals, names), pl_mac_tree_hash, character(1))
  stopifnot(!anyNA(before), isTRUE(pl_mac_install(names)))
  list_before <- capture.output(pl_storage_command("--list"))
  print(list_before)
  stopifnot(any(grepl("basic\t.*\t2\t0$", list_before)))
  # The private digest copy being loaded must block removal of the entire selection.
  stopifnot(!"digest" %in% loadedNamespaces())
  loadNamespace("digest", lib.loc=pl_mac_library())
  click <- function(action,message,choices=NULL) {
    switch(action, launch="Manage Storage", select={
      stopifnot(identical(names(choices),"basic"))
      "basic"
    }, confirm="Remove Permanently", info={
      log <<- message
      "OK"
    })
  }
  log <- ""
  stopifnot(!pl_source_launch(".",click), grepl("Restart R",log),
            all(dir.exists(file.path(pl_mac_library(),names))))
  unloadNamespace("digest")
  cat("PASS a loaded private package prevents removal of the entire selection\n")
  # An identically named package loaded from the simulated original library stays intact.
  loadNamespace("digest", lib.loc=originals)
  stopifnot(!pl_source_launch(".",click),grepl("Removed 2 verified",log))
  unloadNamespace("digest")
  stopifnot(!any(file.exists(file.path(pl_mac_library(), names))),
            identical(before, vapply(file.path(originals, names), pl_mac_tree_hash, character(1))))
  cat("PASS real digest and jsonlite files in the simulated user library match their complete pre-install SHA-256 manifests after uninstall\n")
})
