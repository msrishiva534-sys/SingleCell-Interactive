# Run the SingleCell Interactive test suite.
#
#   Rscript tests/testthat.R          (from the project root)
#   Rscript testthat.R                (from tests/)
#
# SingleCell Interactive is a set of plain R scripts, not a package, so this uses
# testthat::test_dir() rather than test_check(). helper-source.R finds the
# project root and sources R/*.R before any test runs.

library(testthat)

# Locate tests/testthat relative to this script, falling back to the
# working directory, so the suite runs from the root or from tests/.
script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(file_arg) == 1L && nzchar(file_arg)) {
    dirname(normalizePath(file_arg, winslash = "/", mustWork = FALSE))
  } else {
    getwd()
  }
})

candidates <- c(file.path(script_dir, "testthat"),
                file.path(getwd(), "tests", "testthat"),
                file.path(getwd(), "testthat"))
test_path_dir <- candidates[dir.exists(candidates)][1]
if (is.na(test_path_dir)) {
  stop("Could not find tests/testthat. Run from the project root: ",
       "Rscript tests/testthat.R", call. = FALSE)
}

# Let helper-source.R anchor on the project root (the parent of tests/).
if (!nzchar(Sys.getenv("PENCIL_LAB_ROOT"))) {
  Sys.setenv(PENCIL_LAB_ROOT = normalizePath(file.path(test_path_dir, "..", ".."),
                                             winslash = "/", mustWork = TRUE))
}

results <- test_dir(test_path_dir, reporter = "summary", stop_on_failure = TRUE)
invisible(results)
