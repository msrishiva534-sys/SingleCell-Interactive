# Internal helper for the launcher and Setup. Only names in the project lockfile are accepted.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
setwd(args[1L])
source("R/setup_plan.R")
source("R/setup_versions.R")
root <- pl_setup_environment(create = TRUE)
wanted <- args[-1L]
plan <- pl_version_plan(wanted)
stopifnot(all(wanted %in% names(plan$expected)))
# Running renv in a scratch project avoids adding .Rprofile or modifying the checkout.
project <- tempfile("version-check-")
dir.create(project, mode = "0700")
out <- file.path(root, "resolved")
dir.create(out, showWarnings = FALSE, mode = "0700")
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = max(120, getOption("timeout")),
        renv.config.bioconductor.init = FALSE)
if (!requireNamespace("renv", quietly = TRUE))
  utils::install.packages("renv", lib = file.path(root, "rlib"))
if (!requireNamespace("renv", quietly = TRUE)) stop("Could not start renv for package repair.")
# Retain the original repository URLs and Bioconductor release. Limit changes to the detected conflicts.
lock <- renv::lockfile_read("renv.lock")
lock$Packages <- lock$Packages[wanted]
# A CRAN-only repair should not consult the Bioconductor mirrors.
if (all(vapply(lock$Packages, function(p) identical(p$Repository, "CRAN"), logical(1)))) {
  lock$Bioconductor <- NULL
  lock$R$Repositories <- lock$R$Repositories["CRAN"]
}
renv::restore(project = project, library = unique(c(out, .libPaths())), lockfile = lock,
              clean = FALSE, transactional = TRUE, strict = TRUE, prompt = FALSE)
