# Run with Rscript --vanilla tests/setup-backends.R at the project root.
# Always isolate these negative controls from the researcher's library and cache.
root <- tempfile("setup with spaces ")
dir.create(root)
# Keep the tested lock active so version errors cannot masquerade as a bad reference or model.
source("tests/helpers/setup-home.R", local = TRUE)
fixture <- setup_test_library(root, optional = TRUE)
cache <- file.path(root, "references")
lib <- file.path(root, "library")
# A real executable that can't import the classifier. File existence alone proves nothing.
runner <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
Sys.setenv(PENCIL_SETUP_HOME = root, PENCIL_CACHE = cache, PENCIL_CELLTYPIST_PYTHON = runner,
           PENCIL_CELLTYPIST_MODELS = file.path(root, 'models'), R_LIBS_USER = lib)
check_cli <- function(...) {
  # Even on an unpatched checkout, --check prevents installation and downloads.
  lines <- suppressWarnings(system2(runner, c("--vanilla", "tools/setup_annotation.R", "--check", ...),
                                     stdout = TRUE, stderr = TRUE))
  list(ok = is.null(attr(lines, "status")), has = function(rx) any(grepl(rx, lines)))
}
failures <- character()
check <- function(name, ok) {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", name, "\n")
  if (!isTRUE(ok)) failures <<- c(failures, name)
}
overview <- check_cli()
check("plain --check reports absent backends without failing", overview$ok && overview$has("unavailable"))
check("plain --check leaves new paths absent", !dir.exists(cache) && !dir.exists(lib) && !dir.exists(file.path(root, "rlib")))
scope <- check_cli("--group=analysis")
check("analysis excludes annotation", !scope$has("Monaco|CellTypist|Immune_All_"))
unknown <- check_cli("--group=typo")
check("unknown group fails before side effects", !unknown$ok && unknown$has("group"))
ct <- check_cli("--group=celltypist")
check("an existing executable without CellTypist fails verification",
      !ct$ok && ct$has("import") && !ct$has("immune_(low|high) +ready"))
dir.create(cache, showWarnings = FALSE)
broken <- file.path(cache, "MonacoImmuneData.rds")
saveRDS(matrix(1), broken)
sr <- check_cli("--group=singler")
check("unusable reference is unavailable", !sr$ok && !sr$has("monaco_main +ready"))
check("a check never writes a gene list", !file.exists(paste0(broken, ".genes.txt")))
fixture$verify()  # All command-line checks must leave the starting library unchanged.
if (length(failures)) stop(length(failures), " setup checks failed", call. = FALSE)

# Verify staging without contacting a download server or deserializing a model.
source("R/setup_backends.R")
source("R/setup_python.R")
source("R/annotate_math.R")
target <- file.path(root, "models", "test.bytes")
verify <- function(file) {
  if (!identical(readLines(file), "expected")) stop("bad content")
  "verified"
}
# Failed transfers and failed validation must leave no file that a future check could trust.
abort <- function(file) { writeLines("partial", file); stop("interrupted") }
for (prepare in list(abort, function(file) writeLines("bad", file))) {
  attempt <- try(pl_setup_asset(target, FALSE, prepare, verify), silent = TRUE)
  stopifnot(inherits(attempt, "try-error"), !file.exists(target),
            !length(list.files(dirname(target), all.files = TRUE, no.. = TRUE)))
}
writeLines("prior", target)
attempt <- try(pl_setup_asset(target, FALSE, abort, verify), silent = TRUE)
stopifnot(inherits(attempt, "try-error"), identical(readLines(target), "prior"))
# A successfully verified replacement can be reused indefinitely without calling prepare.
install <- function(file) writeLines("expected", file)
stopifnot(pl_setup_asset(target, FALSE, install, verify) == "verified",
          pl_setup_asset(target, FALSE, abort, verify) == "verified",
          pl_setup_asset(target, TRUE, abort, verify) == "verified")
cat("PASS interrupted transfer, corrupt content, validated repair and cached reuse\n")

# A bad local pickle must fail checksum verification before calling the Python classifier.
writeLines("corrupt", file.path(dirname(target), pl_references()$immune_high$file))
bad <- try(pl_setup_model("immune_high", check_only = TRUE), silent = TRUE)
stopifnot(inherits(bad, "try-error"), grepl("CHECKSUM MISMATCH", bad))
cat("PASS checksum mismatch rejected without executing the model\n")

# These sets are the explicit roots. Bioconductor will resolve their own dependencies.
analysis <- unlist(pl_setup_package_set("analysis"))
singler <- unlist(pl_setup_package_set("singler"))
celltypist <- unlist(pl_setup_package_set("celltypist"))
stopifnot(all(c("scuttle", "scran", "sctransform", "glmGamPoi", "scDblFinder", "decontX", "SoupX", "harmony", "MAST", "edgeR", "DESeq2", "limma", "statmod") %in% analysis),
          !any(c("SingleR", "celldex") %in% analysis), all(c("SingleR", "celldex", "scuttle") %in% singler),
          !any(c("decontX", "sctransform", "DESeq2") %in% singler), !"BiocManager" %in% celltypist,
          setequal(unlist(pl_setup_package_set("all")), c(analysis, singler, celltypist)))
cat("PASS independent package groups and full installation union\n")

# Simulate a partial private venv with no importable package. The command stub
# returns an import only after a successful pip call. No Python package is installed.
local({
  source("R/setup_backends.R", local = TRUE)
  source("R/setup_python.R", local = TRUE)
  private <- if (.Platform$OS.type == "windows") "Scripts/python.exe" else "bin/python"
  exe <- file.path(cache, "celltypist-venv", private)
  dir.create(dirname(exe), recursive = TRUE)
  stopifnot(file.create(exe))
  Sys.unsetenv("PENCIL_CELLTYPIST_PYTHON")
  actions <- character()
  pl_setup_command <- function(exe, args, label, timeout = 180L) {
    if (label == "Python platform") return("pinned")
    actions <<- c(actions, if ("pip" %in% args) "pip" else "import")
    if ("pip" %in% args) {
      stopifnot(all(c("--require-virtualenv", "--no-input", "celltypist==1.7.1", "--constraint") %in% args),
                any(grepl("requirements-macos-arm64-py39.txt", args, fixed = TRUE)))
      return(character())
    }
    if (!"pip" %in% actions) stop("missing module")
    "CellTypist 1.7.1"
  }
  absent <- try(pl_setup_python(TRUE), silent = TRUE)
  stopifnot(inherits(absent, "try-error"), identical(actions, "import"))
  actions <- character()
  stopifnot(grepl("1.7.1", pl_setup_python(FALSE), fixed = TRUE), identical(actions, c("import", "pip", "import")))
  # Never apply a Python 3.9 arm64 lock to a different interpreter.
  local({
    source("R/setup_backends.R", local = TRUE)
    source("R/setup_python.R", local = TRUE)
    pl_setup_command <- function(...) "portable"
    stopifnot(!length(pl_setup_constraints("other-python")))
  })
  # An explicitly supplied interpreter outside the managed cache is read only.
  Sys.setenv(PENCIL_CELLTYPIST_PYTHON = runner)
  actions <- character()
  external <- try(pl_setup_python(FALSE), silent = TRUE)
  stopifnot(inherits(external, "try-error"), identical(actions, "import"))
})
cat("PASS simulated private pip repair, required re-import and external Python protection\n")

# Model the Apple silicon source-only dependency without using the network in a regression test.
local({
  before <- Sys.getenv("LIBRARY_PATH", unset = NA_character_)
  ran <- FALSE
  fail_build <- function() {
    ran <<- TRUE
    stop("Do not build against a damaged archive")
  }
  invalid <- function(url, destfile, ...) {
    writeLines("incomplete", destfile)
    0L
  }
  bad <- try(pl_setup_mac_build(fail_build, download = invalid), silent = TRUE)
  stopifnot(!ran, inherits(bad, "try-error"), grepl("checksum", bad, ignore.case = TRUE),
            identical(before, Sys.getenv("LIBRARY_PATH", unset = NA_character_)))
  cat("PASS reject an unverified build archive before extraction or compilation\n")
  # A failing compiler must not leak its temporary linker path into a later install.
  fail_link <- function() {
    stopifnot(startsWith(Sys.getenv("LIBRARY_PATH"), root))
    stop("simulated linker failure")
  }
  bad <- try(pl_setup_link(root, fail_link), silent = TRUE)
  stopifnot(inherits(bad, "try-error"), grepl("simulated linker failure", bad),
            identical(before, Sys.getenv("LIBRARY_PATH", unset = NA_character_)))
  cat("PASS restore linker environment on compiler failure\n")
})
