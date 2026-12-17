# Exercise the installer and discovery using tiny, pinned local demo bytes only.
local({
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME", "PENCIL_CACHE", "PENCIL_DEMO_DIR",
                 "PENCIL_CELLTYPIST_MODELS", "PENCIL_CELLTYPIST_PYTHON", "GYPSUM_CACHE_DIR", "CELLTYPIST_FOLDER"))
  root <- tempfile("Storage install ")
  stopifnot(dir.create(root))
  pl_setup_root <- function() root
  pl_storage_root_allowed <- function(root) TRUE
  reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  catalog <- pl_demo_catalog()
  dummy <- charToRaw("Synthetic bytes for a local-only installer test.")
  catalog$baron$bytes <- length(dummy)
  catalog$baron$sha256 <- digest::digest(dummy, algo = "sha256", serialize = FALSE)
  pl_demo_catalog <- function() catalog
  transfer <- function(url, destfile) { writeBin(dummy, destfile); 0L }
  never <- function(...) stop("No download expected")
  id <- "demo:baron"
  dir.create(pl_demo_dir(root))
  path <- pl_demo_status("baron", root)$path
  writeBin(dummy, path)
  stopifnot(pl_demo_install("baron", root, never)$ok)
  reject(pl_storage_preview(root, id))
  previous <- tempfile()
  stopifnot(file.rename(path, previous))
  reject(pl_demo_install("baron", root, function(url, destfile) writeBin(raw(length(dummy)), destfile)))
  reject(pl_storage_preview(root, id))
  stopifnot(!file.exists(path), pl_demo_install("baron", root, transfer)$ok,
            pl_demo_install("baron", root, never)$ok)
  token <- pl_storage_preview(root, id)
  pl_storage_remove(root, id, token)
  stopifnot(!file.exists(path), identical(readBin(previous, "raw", length(dummy)), dummy))
  cat("PASS installer distinguishes a new verified archive from an identical preexisting file\n")
  # An external override must never give the app removal rights there.
  external <- tempfile("Other data ")
  Sys.setenv(PENCIL_DEMO_DIR = external)
  installed <- pl_demo_install("baron", root, transfer)
  stopifnot(installed$ok, identical(dirname(installed$path), external))
  reject(pl_storage_preview(root, id))
  reject(pl_storage_remove(root, id, token))
  stopifnot(file.exists(installed$path))
  cat("PASS user-defined storage stays outside uninstall\n")
})
