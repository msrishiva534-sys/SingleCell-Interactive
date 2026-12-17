# Run with Rscript --vanilla tests/setup-storage-optional.R from the project root.
# Simulate a new Mac home and use only local fixtures. No Python or network is required.
test_home <- function() {
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, local = TRUE)
  Sys.unsetenv(c("PENCIL_SETUP_HOME", "PENCIL_RUNTIME", "PENCIL_CACHE", "PENCIL_DEMO_DIR",
                 "PENCIL_CELLTYPIST_MODELS", "PENCIL_CELLTYPIST_PYTHON", "GYPSUM_CACHE_DIR", "CELLTYPIST_FOLDER"))
  home <- tempfile("Synthetic home ")
  path.expand <- function(path) base::path.expand(sub("^~", home, path))
  stopifnot(startsWith(pl_setup_root(), paste0(home, "/")))
  root <- pl_setup_environment(create = TRUE)
  stopifnot(pl_storage_root_allowed(root))
  deny <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))
  receipt <- function(id) file.exists(pl_storage_receipt(root, id))
  environment()
}

local({
  recorded <- function(id) !is.null(pl_storage_read(root,id,pl_storage_path(root,id),pl_storage_receipt(root,id)))
  source <- tempfile()
  writeLines("simulated", source)
  refs <- pl_references()
  for (id in c("immune_high","immune_low")) {
    refs[[id]]$url <- paste0("file://", source)
    refs[[id]]$sha256 <- pl_sha256(source)
  }
  pl_references <- function() refs
  high <- "model:Immune_All_High"
  low <- "model:Immune_All_Low"
  deny(pl_setup_model("immune_high", TRUE))
  stopifnot(!receipt(high), !file.exists(pl_storage_path(root,high)))
  pl_setup_model("immune_high", FALSE)
  stopifnot(recorded(high), !receipt(low))
  writeLines("study", pl_storage_path(root,low))
  deny(pl_setup_model("immune_low", FALSE))
  stopifnot(!receipt(low), identical(readLines(pl_storage_path(root,low)), "study"))
  writeLines("simulated", pl_storage_path(root,low))
  pl_setup_model("immune_low", FALSE)
  stopifnot(!receipt(low))
  Sys.setenv(PENCIL_CELLTYPIST_MODELS=tempfile())
  pl_setup_model("immune_low", FALSE)
  stopifnot(!receipt(low))
  cat("PASS model receipt only for new verified private bytes, collision and custom models protected\n")
  getExportedValue <- function(ns, name) {
    stopifnot(ns=="celldex")
    function() {
      n <- if (name=="MonacoImmuneData") 114 else 713
      x <- matrix(1, nrow=3, ncol=n, dimnames=list(c("a","b","c"),NULL))
      labels <- rep(letters[1:3],length.out=n)
      SummarizedExperiment::SummarizedExperiment(list(logcounts=x), colData=data.frame(label.main=labels,label.fine=labels))
    }
  }
  pl_setup_reference("MonacoImmuneData",FALSE)
  stopifnot(recorded("ref:MonacoImmuneData"), recorded("genes:MonacoImmuneData"))
  pl_setup_reference("MonacoImmuneData",TRUE)
  cache <- Sys.getenv("PENCIL_CACHE")
  Sys.setenv(PENCIL_CACHE=tempfile())
  pl_setup_reference("HumanPrimaryCellAtlasData",FALSE)
  stopifnot(!receipt("ref:HumanPrimaryCellAtlasData"),!receipt("genes:HumanPrimaryCellAtlasData"))
  Sys.setenv(PENCIL_CACHE=cache)
  cat("PASS synthetic reference and gene list receipts, verification and custom cache\n")
  pl_setup_python_arm64 <- function() TRUE
  pl_setup_python_runtime <- function() {
    d <- pl_setup_python_folder()
    exe <- file.path(d, "bin","python3")
    dir.create(dirname(exe),recursive=TRUE,showWarnings=FALSE)
    writeLines("new",exe)
    exe
  }
  ready <- FALSE
  pl_setup_command <- function(exe,args,label,...) {
    stopifnot("-B" %in% args)
    if (label=="Python platform") return("portable")
    if ("venv" %in% args) {
      out <- file.path(pl_cache_dir(),"celltypist-venv","bin","python")
      dir.create(dirname(out),recursive=TRUE)
      stopifnot(file.symlink(exe, out))
      return("ok")
    }
    if ("pip" %in% args) {
      ready <<- TRUE
      writeLines("finish",file.path(pl_setup_python_folder(),"after.pyc"))
      return("ok")
    }
    if (!ready) stop("no package yet")
    "CellTypist 1.7.1"
  }
  py <- c("python:runtime","python:venv")
  deny(pl_setup_python(TRUE))
  stopifnot(!any(vapply(py,receipt,logical(1))))
  pl_setup_python(FALSE)
  stopifnot(all(vapply(py,recorded,logical(1))))
  pl_setup_python(TRUE)
  stopifnot(all(vapply(py,recorded,logical(1))))
  cat("PASS simulated new interpreter and venv receipts include bootstrap and record after successful import\n")
}, envir = test_home())

local({
  py <- c("python:runtime","python:venv")
  none <- function() stopifnot(!any(vapply(py,receipt,logical(1))))
  fail <- TRUE
  pl_setup_python_arm64 <- function() TRUE
  pl_setup_python_runtime <- function() {
    exe <- file.path(pl_setup_python_folder(),"bin","python3")
    if (!file.exists(exe)) {
      dir.create(dirname(exe),recursive=TRUE)
      writeLines("test",exe)
    }
    exe
  }
  pl_setup_command <- function(exe,args,label,...) {
    stopifnot("-B" %in% args)
    if (label=="Python platform") return("portable")
    if ("venv" %in% args) {
      out <- file.path(pl_cache_dir(),"celltypist-venv","bin","python")
      dir.create(dirname(out),recursive=TRUE)
      stopifnot(file.symlink(exe, out))
      return("ok")
    }
    if ("pip" %in% args) return("ok")
    if (fail) stop("module not installed")
    "CellTypist 1.7.1"
  }
  deny(pl_setup_python(FALSE))
  none()
  fail <- FALSE
  pl_setup_python(FALSE)
  none()
  cat("PASS failed imports retain no receipt and later reuse cannot adopt preexisting trees\n")
  Sys.setenv(PENCIL_CACHE=tempfile())
  pl_setup_python(FALSE)
  none()
  Sys.setenv(PENCIL_CELLTYPIST_PYTHON=pl_setup_python_runtime())
  pl_setup_python(FALSE)
  none()
  cat("PASS custom runtime and supplied Python stay protected\n")
  id <- "model:Immune_All_High"
  p <- pl_storage_path(root,id)
  prepare <- function(tmp) {
    writeLines("installed",tmp)
    writeLines("user",p)
  }
  deny(suppressWarnings(pl_setup_asset(p,FALSE,prepare,function(x) TRUE,storage_id=id)))
  stopifnot(!receipt(id),identical(readLines(p),"user"))
  cat("PASS a file created during preparation is preserved\n")
}, envir = test_home())
