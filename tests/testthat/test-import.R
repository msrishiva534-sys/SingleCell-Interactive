# Import: from a file to a trustworthy matrix (pages 4-5 and 28).
#
# Page 28 sets the rules. A CSV and a 10x MEX folder must describe the same
# classroom. Corrupt or ambiguous files are rejected with a message that
# names the conflicting field. A missing MT mapping means "unavailable",
# never 0%, and an empty column is unscorable rather than a 0% bag.

testthat::local_edition(3)

classroom_dir <- function() file.path(root, "data", "classroom")
mt_ids <- c("MT01", "MT02", "MT03")

read_classroom_csv <- function() {
  read_counts_csv(file.path(classroom_dir(), "counts.csv"),
                  features_path = file.path(classroom_dir(), "features.csv"))
}
read_classroom_mex <- function(...) {
  read_counts_mex(file.path(classroom_dir(), "mex"), ...)
}

# ---------------------------------------------------------------------------
# The classroom in two formats
# ---------------------------------------------------------------------------

test_that("the page 4 classroom loads from CSV as a sparse 25 x 10 matrix of 98 pencils", {
  csv <- read_classroom_csv()

  expect_s4_class(csv$counts, "dgCMatrix")
  expect_identical(dim(csv$counts), c(25L, 10L))
  expect_identical(rownames(csv$counts), classroom_gene_ids)
  expect_identical(colnames(csv$counts), matrix_order)
  # Page 5: 98 pencils in 77 occupied squares, so 250 - 77 = 173 zeros.
  expect_identical(sum(csv$counts), 98)
  expect_identical(sum(as.matrix(csv$counts) != 0), 77L)
  expect_identical(ids_of(csv$barcodes), matrix_order)
})

test_that("CSV and gzipped MEX agree by ID: same dimnames, same values, 98 counts, 77 nonzeros", {
  csv <- read_classroom_csv()
  mex <- read_classroom_mex(mt_ids = mt_ids)

  expect_s4_class(mex$counts, "dgCMatrix")
  expect_identical(dim(mex$counts), c(25L, 10L))
  expect_identical(dimnames(mex$counts), dimnames(csv$counts))
  expect_identical(as.matrix(mex$counts), as.matrix(csv$counts))
  expect_identical(sum(mex$counts), 98)
  expect_identical(sum(as.matrix(mex$counts) != 0), 77L)
})

test_that("Bob's red pencils are the sparse coordinate (1, 1, 2) in both formats", {
  # Page 5: first gene, first bag, count two.
  csv <- read_classroom_csv()
  mex <- read_classroom_mex()
  expect_identical(entry(csv$counts, "G01", "Bob"), 2)
  expect_identical(entry(mex$counts, "G01", "Bob"), 2)
  expect_identical(entry(mex$counts, "G01", "Empty"), 1)
})

test_that("classroom_data() exposes the same 25 x 10 matrix as the raw files", {
  cls <- classroom()
  csv <- read_classroom_csv()
  expect_identical(dimnames(cls$counts), dimnames(csv$counts))
  expect_identical(as.matrix(cls$counts), as.matrix(csv$counts))
  expect_true(all(c("counts", "features", "barcodes", "labels",
                    "bg_practice_totals", "bg_practice_genes",
                    "bg_classroom", "class_a") %in% names(cls)))
})

test_that("column totals in matrix order are 6, 12, 10, 8, 9, 7, 3, 28, 14 and 1", {
  totals <- Matrix::colSums(read_classroom_mex()$counts)
  expect_identical(unname(as.numeric(totals)),
                   c(6, 12, 10, 8, 9, 7, 3, 28, 14, 1))
  expect_identical(names(totals), matrix_order)
})

# ---------------------------------------------------------------------------
# Mitochondrial mapping: absent means unavailable, never 0%
# ---------------------------------------------------------------------------

test_that("without an MT mapping, is_mt is NA for every feature (never guessed FALSE)", {
  mex <- read_classroom_mex(mt_ids = NULL)
  expect_identical(nrow(mex$features), 25L)
  expect_true(all(is.na(mex$features$is_mt)))
})

test_that("without an MT mapping, QC reports MT columns as NA rather than 0%", {
  mex <- read_classroom_mex(mt_ids = NULL)
  m <- qc_metrics(mex$counts, mex$features$is_mt)
  expect_true(all(is.na(m$mt)))
  expect_true(all(is.na(m$mt_pct)))
  expect_true(all(is.na(m$mt_logodds)))
  # The non-MT metrics are still available.
  expect_false(anyNA(m$total))
  expect_identical(as.numeric(by_barcode(m, "total")[["Bob"]]), 6)
})

test_that("an explicit MT mapping marks exactly MT01-MT03, matching features.csv", {
  mex <- read_classroom_mex(mt_ids = mt_ids)
  is_mt <- stats::setNames(as.logical(mex$features$is_mt),
                           rownames(mex$counts))
  expect_identical(unname(is_mt[mt_ids]), c(TRUE, TRUE, TRUE))
  expect_false(any(is_mt[setdiff(names(is_mt), mt_ids)]))
  expect_identical(unname(is_mt),
                   unname(mt_flags(mex$counts, classroom()$features)))
})

# ---------------------------------------------------------------------------
# Rejected files: the error names the conflicting field
# ---------------------------------------------------------------------------

bad_fixtures <- list(
  mex_corrupt_gzip = list(
    lesson = "a corrupt gzip stream is rejected instead of being half-read",
    field = "matrix\\.mtx|gzip|compress|corrupt"),
  mex_dim_mismatch = list(
    lesson = "a header that disagrees with the feature or barcode sidecars is rejected",
    field = "dimension|features|barcodes|rows|columns"),
  mex_out_of_range = list(
    lesson = "a coordinate outside the declared matrix is rejected",
    field = "coordinate|range|row|column"),
  mex_repeated_coord = list(
    lesson = "the same gene and barcode listed twice is rejected, not summed",
    field = "repeat|duplicat"),
  mex_negative = list(
    lesson = "a negative UMI count is rejected",
    field = "negative|< ?0|>= ?0"),
  mex_fractional = list(
    lesson = "a fractional UMI count is rejected (raw counts are whole molecules)",
    field = "fraction|integer|whole"),
  mex_nonfinite = list(
    lesson = "a non-finite UMI count (NaN or Inf) is rejected",
    field = "finite|NaN|Inf"),
  mex_dup_barcode = list(
    lesson = "a repeated barcode is an ambiguous key and is rejected",
    field = "barcode"),
  mex_dup_feature = list(
    lesson = "a repeated feature ID is an ambiguous key and is rejected",
    field = "feature")
)

for (name in names(bad_fixtures)) {
  local({
    case <- bad_fixtures[[name]]
    dir <- fixture(name)
    test_that(paste0(name, ": ", case$lesson), {
      err <- expect_error(read_counts_mex(dir), class = "pencil_import_error")
      expect_match(conditionMessage(err), case$field, ignore.case = TRUE)
    })
  })
}

test_that("mex_matrix_only: a matrix without feature and barcode sidecars is rejected for now", {
  # Page 28 allows a numeric preview with generated row and column IDs for a
  # bare matrix.mtx.gz. That preview is out of scope for this milestone, so
  # the importer must refuse and say which sidecar files are missing.
  err <- expect_error(read_counts_mex(fixture("mex_matrix_only")),
                      class = "pencil_import_error")
  expect_match(conditionMessage(err), "features|genes|barcodes",
               ignore.case = TRUE)
})

# ---------------------------------------------------------------------------
# Accepted variants
# ---------------------------------------------------------------------------

test_that("mex_uncompressed: plain matrix.mtx with a 2-column genes.tsv loads identically", {
  plain <- read_counts_mex(fixture("mex_uncompressed"))
  gz <- read_classroom_mex()
  expect_identical(dimnames(plain$counts), dimnames(gz$counts))
  expect_identical(as.matrix(plain$counts), as.matrix(gz$counts))
  expect_identical(sum(plain$counts), 98)
  expect_identical(sum(as.matrix(plain$counts) != 0), 77L)
})

test_that("mex_mixed_panel: Gene Expression rows are selected before totals are computed", {
  mixed <- read_counts_mex(fixture("mex_mixed_panel"),
                           gene_expression_only = TRUE)
  expect_identical(nrow(mixed$counts), 25L)
  expect_setequal(rownames(mixed$counts), classroom_gene_ids)

  # The extra non-RNA rows must not leak into any bag's denominator.
  ref <- Matrix::colSums(classroom()$counts)
  got <- Matrix::colSums(mixed$counts)
  expect_setequal(names(got), names(ref))
  expect_identical(as.numeric(got[names(ref)]), as.numeric(ref))
})

test_that("mex_mixed_panel: turning the Gene Expression filter off keeps all 27 rows", {
  mixed <- read_counts_mex(fixture("mex_mixed_panel"),
                           gene_expression_only = FALSE)
  expect_identical(nrow(mixed$counts), 27L)
  expect_identical(nrow(mixed$features), 27L)
  expect_true(any(mixed$features$type != "Gene Expression"))
})

test_that("mex_zero_column: an empty column imports, but Ghost is unscorable with NA ratios (never 0%)", {
  z <- read_counts_mex(fixture("mex_zero_column"), mt_ids = mt_ids)
  expect_true("Ghost" %in% colnames(z$counts))
  expect_identical(sum(z$counts[, "Ghost"]), 0)

  m <- qc_metrics(z$counts, z$features$is_mt)
  ghost <- row_of(m, "Ghost")
  expect_false(ghost$scorable)
  expect_identical(as.numeric(ghost$total), 0)
  expect_true(is.na(ghost$mt_pct))
  expect_true(is.na(ghost$topk_pct))
  expect_true(is.na(ghost$mt_logodds))

  # Every other column still has counts and stays scorable.
  others <- m[m$barcode != "Ghost", , drop = FALSE]
  expect_true(all(others$scorable[others$total > 0]))
})
