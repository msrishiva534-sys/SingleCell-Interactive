# One-time local setup for the optional backends. Needs internet access once.
#   Rscript tools/setup_annotation.R            # everything
#   Rscript tools/setup_annotation.R --check    # report only, no installs or downloads
# Installs into your user library and a private cache, never into this project:
#   R packages   SingleR, celldex, scran, scuttle, SoupX, decontX, scDblFinder, sctransform, glmGamPoi, callr
#   References   MonacoImmuneData and HumanPrimaryCellAtlasData (celldex) → <cache>/<name>.rds
#   CellTypist   a Python venv at <cache>/celltypist-venv and the verified Immune_All_High/Low v2 models
# <cache> is tools::R_user_dir("PencilLab", "cache") unless PENCIL_CACHE is set.
check_only <- "--check" %in% commandArgs(TRUE)
if (!file.exists("R/annotate_math.R")) stop("Run from the Pencil Lab project folder.")
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib)) { dir.create(user_lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(user_lib, .libPaths())) }
source("R/phase_math.R"); source("R/phase_run.R"); source("R/graph_math.R"); source("R/annotate_math.R")
cache <- pl_cache_dir()
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n")

cran <- c("callr", "uwot", "igraph", "plotly", "irlba", "sctransform", "SoupX", "BiocManager")
bioc <- c("SingleCellExperiment", "SummarizedExperiment", "scuttle", "scran", "SingleR", "celldex", "scDblFinder", "decontX", "glmGamPoi")
have <- function(p) nzchar(system.file(package = p))
need <- c(cran, bioc)[!vapply(c(cran, bioc), have, logical(1))]
say("Cache: %s", cache)
say("R packages missing: %s", if (length(need)) paste(need, collapse = ", ") else "none")
if (!check_only && length(need)) {
  options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 900)
  type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")
  nc <- intersect(need, cran); if (length(nc)) utils::install.packages(nc, lib = .libPaths()[1], type = type)
  nb <- intersect(need, bioc)
  if (length(nb)) BiocManager::install(nb, update = FALSE, ask = FALSE, lib = .libPaths()[1], type = type)
  # Some Bioconductor data packages have no Windows binary; they are pure R and build without Rtools.
  left <- nb[!vapply(nb, have, logical(1))]
  if (length(left)) BiocManager::install(left, update = FALSE, ask = FALSE, lib = .libPaths()[1], type = "source")
}

for (ref in c("MonacoImmuneData", "HumanPrimaryCellAtlasData")) {
  path <- file.path(cache, paste0(ref, ".rds"))
  if (file.exists(path)) { say("Reference %s: cached (%s)", ref, substr(pl_sha256(path), 1, 12)); next }
  if (check_only || !have("celldex")) { say("Reference %s: not cached", ref); next }
  se <- get(ref, envir = asNamespace("celldex"))()
  saveRDS(se, path)
  writeLines(as.character(rownames(se)), paste0(path, ".genes.txt"))
  say("Reference %s: saved %d genes × %d samples", ref, nrow(se), ncol(se))
}
for (ref in c("MonacoImmuneData", "HumanPrimaryCellAtlasData")) {
  path <- file.path(cache, paste0(ref, ".rds"))
  if (file.exists(path) && !file.exists(paste0(path, ".genes.txt"))) { suppressPackageStartupMessages(requireNamespace("SummarizedExperiment")); writeLines(as.character(rownames(readRDS(path))), paste0(path, ".genes.txt")) }
}

py <- pl_celltypist_python()
if (!nzchar(py) && !check_only) {
  base <- Sys.which(c("python", "python3"))
  base <- base[nzchar(base)][1]
  if (is.na(base)) say("CellTypist: no Python found on PATH. Install Python 3.9+ and rerun.") else {
    venv <- file.path(cache, "celltypist-venv")
    system2(base, c("-m", "venv", shQuote(venv)))
    py <- pl_celltypist_python()
    system2(py, c("-m", "pip", "install", "--quiet", "celltypist==1.7.1"))
  }
}
say("CellTypist Python: %s", if (nzchar(py)) py else "not found")
md <- pl_celltypist_model_dir()
for (id in c("immune_high", "immune_low")) {
  r <- pl_references()[[id]]
  path <- file.path(md, r$file)
  if (!file.exists(path) && !check_only) {
    dir.create(md, recursive = TRUE, showWarnings = FALSE)
    utils::download.file(r$url, path, mode = "wb", quiet = TRUE)
  }
  h <- pl_sha256(path)
  say("Model %s: %s", r$file, if (is.na(h)) "not downloaded" else if (identical(h, r$sha256)) "verified SHA-256" else paste("CHECKSUM MISMATCH", h))
}
for (id in names(pl_references())) {
  s <- pl_backend_status(id)
  say("%-14s %s · %s", id, if (isTRUE(s$ok)) "ready" else "unavailable", s$reason)
}
