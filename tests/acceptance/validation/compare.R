# Run after pdc101.R with independent.R in this script's directory.
# Rscript --vanilla compare.R results_directory
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[1]))
folder <- normalizePath(args[1])
self <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
checker <- file.path(dirname(normalizePath(self)), "independent.R")
file <- function(stem) file.path(folder, paste0(stem, ".tsv"))
stopifnot(file.exists(checker), file.exists(file("assignments")), file.exists(file("scores")))
# Call the standalone checker in a separate R process that never loads the application.
cmd <- c("--vanilla", shQuote(checker), shQuote(file("assignments")), shQuote(file.path(folder, "independent")))
stopifnot(system2(file.path(R.home("bin"), "Rscript"), cmd) == 0L)
read <- function(stem) read.delim(file(stem), check.names = FALSE, stringsAsFactors = FALSE)
actual <- read("scores")
expected <- read("independent-summary")
classes <- read("independent-classes")
cells <- read("assignments")
ids <- expand.grid(lane = c("0", "1"), fit = c("base42", "base43", "omit42", "omit43"),
                   labels = c("fine", "broad"), stringsAsFactors = FALSE)
keys <- with(ids, paste(lane, fit, labels, sep = "-"))
# Require exactly the tested scenarios. Matching by row order could hide a mislabeled fit.
for (x in list(actual, expected)) stopifnot(!anyDuplicated(x$scenario), setequal(x$scenario, keys))
expected <- expected[match(actual$scenario, expected$scenario), ]
stopifnot(all(actual$scenario == expected$scenario), all(actual$n_scored == expected$n_scored),
          all(actual$groups == expected$clusters), all(expected$coverage == 1),
          all(is.finite(expected$ari)), all(is.finite(actual$ari)), all(is.finite(actual$macro_jaccard)))
# Check that seed and omission comparisons use the same labeled cells, and that both label granularities
# score the same assignments. The RNA fit should never change when the evaluation labels are collapsed.
for (lane in unique(ids$lane)) {
  coverage <- read(paste0("coverage-", lane))
  reference <- subset(cells, scenario == paste0(lane, "-base42-fine"))
  stopifnot(nrow(reference) == sum(coverage$default), length(unique(reference$truth)) == 8L,
            all(endsWith(reference$barcode, paste0("-", lane))),
            all(as.integer(table(reference$truth)[coverage$truth]) == coverage$default))
  for (fit in unique(ids$fit)) {
    subset_fit <- function(level) {
      x <- cells[cells$scenario == paste(lane, fit, level, sep = "-"), ]
      stopifnot(setequal(x$barcode, reference$barcode), !anyDuplicated(x$barcode))
      x[match(reference$barcode, x$barcode), ]
    }
    fine <- subset_fit("fine")
    broad <- subset_fit("broad")
    stopifnot(identical(fine$truth, reference$truth), identical(fine$cluster, broad$cluster),
              identical(broad$truth, sub("_.*$", "", fine$truth)), length(unique(broad$truth)) == 3L)
  }
}
cat("PASS 16 scenarios, matched lane-specific cohorts, fixed labels, and identical clusters across both label levels.\n")
# Both ARI and Jaccard are bounded. Absolute error avoids relative-error inflation near zero.
for (field in c("ari", "macro_jaccard")) {
  largest <- max(abs(actual[[field]] - expected[[field]]))
  cat("Maximum absolute", field, "difference", format(largest, digits = 8), "\n")
  stopifnot(largest <= 1e-12)
}
stopifnot(all(classes$shared > 0L), all(classes$shared <= pmin(classes$n_truth, classes$n_cluster)),
          all(abs(classes$precision - classes$shared / classes$n_cluster) < 1e-12),
          all(abs(classes$recall - classes$shared / classes$n_truth) < 1e-12))
cat("PASS application ARI, macro Jaccard and cluster totals agree with independent contingency results.\n")
cat("Best-match rows", nrow(classes), "including", sum(classes$tied), "tied rows.\n")
