# Branches, scaling and log1p (pages 20-26, 34)
#
# Two retained branches share the same seven bags: the observed counts and
# Amy's scripted background example (one red and one orange removed).
# Scaling divides each entry by its own bag's total and multiplies by a
# shared target. log1p then acts on each scaled entry.

testthat::local_edition(3)

fixed60 <- function(branch) normalize_counts(branch, 60)

# ---------------------------------------------------------------------------
# The two branches (page 20)
# ---------------------------------------------------------------------------

test_that("the observed branch is the seven retained bags with 80 counts and 63 nonzeros", {
  obs <- obs_branch()
  expect_identical(colnames(obs), retained7)
  expect_identical(rownames(obs), classroom_gene_ids)
  expect_identical(sum(obs), 80)
  expect_identical(sum(as.matrix(obs) != 0), 63L)
  expect_identical(as.matrix(obs),
                   as.matrix(classroom()$counts)[, retained7])
})

test_that("Amy's example removes one red and one orange: 78 counts and 62 nonzeros", {
  amy <- amy_branch()
  expect_identical(colnames(amy), retained7)
  expect_identical(sum(amy), 78)
  # Red 2 -> 1 stays detected; orange 1 -> 0 leaves the sparse matrix.
  expect_identical(sum(as.matrix(amy) != 0), 62L)
  expect_identical(entry(amy, "G01", "Amy"), 1)
  expect_identical(entry(amy, "G03", "Amy"), 0)
  expect_identical(as.numeric(Matrix::colSums(amy)[["Amy"]]), 8)
})

test_that("Amy's example changes only Amy's red and orange entries", {
  obs <- as.matrix(obs_branch())
  amy <- as.matrix(amy_branch())
  diff <- which(obs != amy, arr.ind = TRUE)
  changed <- paste(rownames(obs)[diff[, 1]], colnames(obs)[diff[, 2]])
  expect_setequal(changed, c("G01 Amy", "G03 Amy"))
  # Amber was never touched.
  expect_identical(amy["G04", "Amy"], 1)
  expect_identical(obs["G04", "Amy"], 1)
})

test_that("toggling the example off restores every original entry exactly", {
  before <- as.matrix(obs_branch())
  invisible(amy_branch())
  after <- make_branch(classroom()$counts, retained7, amy_example = FALSE)
  expect_identical(as.matrix(after), before)
  expect_identical(sum(after), 80)
  # The raw classroom matrix itself is immutable.
  expect_identical(sum(classroom()$counts), 98)
  expect_identical(entry(classroom()$counts, "G01", "Amy"), 2)
  expect_identical(entry(classroom()$counts, "G03", "Amy"), 1)
})

test_that("the scripted Amy change refuses to run when Amy is not retained", {
  expect_error(make_branch(classroom()$counts, setdiff(retained7, "Amy"),
                           amy_example = TRUE))
})

# ---------------------------------------------------------------------------
# Fixed target 60 (pages 21-22)
# ---------------------------------------------------------------------------

test_that("Bob and Joe tie at 20 after scaling to 60 (2 x 10 and 4 x 5)", {
  n <- fixed60(obs_branch())
  ids <- colnames(obs_branch())
  expect_equal(at(n$multipliers, "Bob", ids), 10, tolerance = tol)
  expect_equal(at(n$multipliers, "Joe", ids), 5, tolerance = tol)
  expect_equal(entry(n$scaled, "G01", "Bob"), 20, tolerance = tol)
  expect_equal(entry(n$scaled, "G01", "Joe"), 20, tolerance = tol)
})

test_that("same raw count, different answer: Sam's 2 of 7 becomes 120/7 and Tess's 2 of 28 becomes 60/14", {
  n <- fixed60(obs_branch())
  expect_equal(entry(n$scaled, "G01", "Sam"), 120 / 7, tolerance = tol)
  expect_equal(entry(n$scaled, "G01", "Sam"), 17.142857, tolerance = 1e-6)
  expect_equal(entry(n$scaled, "G01", "Tess"), 60 / 14, tolerance = tol)
})

test_that("Amy toggles between 12 (2 of 10) and 7.5 (1 of 8) red per 60", {
  expect_equal(entry(fixed60(obs_branch())$scaled, "G01", "Amy"), 12, tolerance = tol)
  expect_equal(entry(fixed60(amy_branch())$scaled, "G01", "Amy"), 7.5, tolerance = tol)
})

test_that("Mia and Lee stay at zero red throughout", {
  for (branch in list(obs_branch(), amy_branch())) {
    n <- fixed60(branch)
    expect_identical(entry(n$scaled, "G01", "Mia"), 0)
    expect_identical(entry(n$scaled, "G01", "Lee"), 0)
    expect_identical(entry(n$logged, "G01", "Mia"), 0)
  }
})

test_that("every scaled bag sums to the target, because T x (60 / T) = 60", {
  for (branch in list(obs_branch(), amy_branch())) {
    n <- fixed60(branch)
    expect_equal(unname(as.numeric(colSums(as.matrix(n$scaled)))),
                 rep(60, 7), tolerance = tol)
  }
  m9 <- normalize_counts(obs_branch(), 9)
  expect_equal(unname(as.numeric(colSums(as.matrix(m9$scaled)))),
               rep(9, 7), tolerance = tol)
})

test_that("normalize_counts reports the original totals and multipliers target / total", {
  n <- fixed60(obs_branch())
  ids <- colnames(obs_branch())
  totals <- c(6, 12, 10, 8, 9, 7, 28)
  expect_equal(unname(as.numeric(n$totals)), totals, tolerance = tol)
  expect_equal(unname(as.numeric(n$multipliers)), 60 / totals, tolerance = tol)
  expect_equal(at(n$totals, "Tess", ids), 28, tolerance = tol)
})

test_that("amber G04: Amy moves from 6 to 7.5 while her count stays 1, and no other bag moves", {
  obs <- trace_gene(obs_branch(), "G04", 60)
  amy <- trace_gene(amy_branch(), "G04", 60)
  expect_identical(obs$barcode, retained7)
  expect_identical(amy$barcode, retained7)

  expect_identical(as.numeric(row_of(obs, "Amy")$input), 1)
  expect_identical(as.numeric(row_of(amy, "Amy")$input), 1)
  expect_equal(row_of(obs, "Amy")$scaled, 6, tolerance = tol)
  expect_equal(row_of(amy, "Amy")$scaled, 7.5, tolerance = tol)
  # The 1.5-unit change is 25% of the original six.
  expect_equal((row_of(amy, "Amy")$scaled - row_of(obs, "Amy")$scaled) /
                 row_of(obs, "Amy")$scaled, 0.25, tolerance = tol)
  expect_equal(row_of(obs, "Amy")$logged, log(7), tolerance = tol)
  expect_equal(row_of(amy, "Amy")$logged, log(8.5), tolerance = tol)

  others <- setdiff(retained7, "Amy")
  expect_identical(obs$scaled[obs$barcode %in% others],
                   amy$scaled[amy$barcode %in% others])
  expect_identical(obs$logged[obs$barcode %in% others],
                   amy$logged[amy$barcode %in% others])
})

# ---------------------------------------------------------------------------
# log1p (pages 23-24)
# ---------------------------------------------------------------------------

test_that("Bob's scaled red of 20 logs to ln(21) = 3.044522438", {
  n <- fixed60(obs_branch())
  expect_equal(entry(n$logged, "G01", "Bob"), 3.044522438, tolerance = 1e-8)
  expect_equal(entry(n$logged, "G01", "Bob"), log(21), tolerance = tol)
  expect_equal(entry(n$logged, "G01", "Joe"), log(21), tolerance = tol)
  # Undo it: exp(3.044522438) - 1 is about 20, and 20 x 6 / 60 = 2.
  expect_equal(expm1(entry(n$logged, "G01", "Bob")) * 6 / 60, 2, tolerance = tol)
})

test_that("log1p acts on every scaled entry, so zeros stay zero", {
  n <- fixed60(obs_branch())
  expect_equal(as.matrix(n$logged), log1p(as.matrix(n$scaled)), tolerance = tol)
  expect_identical(as.matrix(n$logged) == 0, as.matrix(obs_branch()) == 0)
})

test_that("the sum of the logs is not the log of the sum: Bob's three values give 8.8764, not ln(61)", {
  n <- fixed60(obs_branch())
  bob <- as.matrix(n$logged)[, "Bob"]
  expect_equal(sum(bob), log(21) + log(31) + log(11), tolerance = tol)
  expect_false(isTRUE(all.equal(sum(bob), log(61))))
})

test_that("Nora skipped QC: scaling her 2 MT of 3 gives 40 per 60 and ln(41)", {
  nora <- make_branch(classroom()$counts, "Nora")
  n <- normalize_counts(nora, 60)
  expect_equal(entry(n$scaled, "MT01", "Nora"), 40, tolerance = tol)
  expect_equal(entry(n$logged, "MT01", "Nora"), log(41), tolerance = tol)
})

# ---------------------------------------------------------------------------
# Median target (page 22)
# ---------------------------------------------------------------------------

test_that("the median target is 9 for the observed branch and 8 after Amy's change", {
  expect_equal(scale_target(obs_branch(), rule = "median"), 9, tolerance = tol)
  expect_equal(scale_target(amy_branch(), rule = "median"), 8, tolerance = tol)
})

test_that("the fixed rule returns its chosen number, 60 by default", {
  expect_equal(scale_target(obs_branch(), rule = "fixed"), 60, tolerance = tol)
  expect_equal(scale_target(obs_branch(), rule = "fixed", fixed = 60), 60, tolerance = tol)
  expect_equal(scale_target(amy_branch(), rule = "fixed", fixed = 60), 60, tolerance = tol)
})

test_that("a recomputed median target moves Bob: 2/6 x 9 = 3, then 2/6 x 8 = 8/3", {
  obs <- normalize_counts(obs_branch(), scale_target(obs_branch(), rule = "median"))
  amy <- normalize_counts(amy_branch(), scale_target(amy_branch(), rule = "median"))
  expect_equal(entry(obs$scaled, "G01", "Bob"), 3, tolerance = tol)
  expect_equal(entry(amy$scaled, "G01", "Bob"), 8 / 3, tolerance = tol)
  expect_equal(entry(amy$scaled, "G01", "Joe"), 8 / 3, tolerance = tol)
})

# ---------------------------------------------------------------------------
# Edge case (pages 22 and 34)
# ---------------------------------------------------------------------------

test_that("a zero-total column has no defined multiplier and cannot be normalized", {
  x <- tiny_counts(Bob = c(2, 3, 1), Ghost = c(0, 0, 0))
  expect_error(normalize_counts(x, 60))
})

# ---------------------------------------------------------------------------
# The full trace for every gene (page 34: 25 genes x 7 bags x 2 runs)
# ---------------------------------------------------------------------------

test_that("trace_gene follows one gene through input, total, multiplier, scaled and logged", {
  tr <- trace_gene(obs_branch(), "G01", 60)
  expect_true(all(c("barcode", "input", "total", "multiplier", "scaled",
                    "logged") %in% names(tr)))
  expect_identical(tr$barcode, retained7)
  expect_identical(as.numeric(tr$input), c(2, 4, 2, 0, 0, 2, 2))
  expect_identical(as.numeric(tr$total), c(6, 12, 10, 8, 9, 7, 28))
  expect_equal(tr$multiplier, 60 / c(6, 12, 10, 8, 9, 7, 28), tolerance = tol)
  expect_equal(tr$scaled, c(20, 20, 12, 0, 0, 120 / 7, 60 / 14), tolerance = tol)
  expect_equal(tr$logged, log1p(c(20, 20, 12, 0, 0, 120 / 7, 60 / 14)),
               tolerance = tol)
})

test_that("the full 350-row trace matches expected/cell_trace.csv", {
  skip_if_not(file.exists(expected_path("cell_trace.csv")),
              "tests/expected/cell_trace.csv is not present")
  ex <- expected("cell_trace.csv")
  expect_identical(nrow(ex), 350L)

  run_col <- intersect(c("run", "branch"), names(ex))[1]
  gene_col <- intersect(c("gene", "feature_id", "feature"), names(ex))[1]
  expect_false(is.na(run_col))
  expect_false(is.na(gene_col))

  runs <- unique(ex[[run_col]])
  expect_identical(length(runs), 2L)
  expect_setequal(unique(ex[[gene_col]]), classroom_gene_ids)
  expect_setequal(unique(ex$barcode), retained7)

  value_cols <- intersect(c("input", "total", "multiplier", "scaled", "logged"),
                          names(ex))
  expect_true(all(c("scaled", "logged") %in% value_cols))

  for (run in runs) {
    is_amy <- grepl("amy|adjust", run, ignore.case = TRUE)
    branch <- if (is_amy) amy_branch() else obs_branch()
    for (gene in classroom_gene_ids) {
      want <- ex[ex[[run_col]] == run & ex[[gene_col]] == gene, , drop = FALSE]
      target <- if ("target" %in% names(want)) unique(want$target) else 60
      got <- trace_gene(branch, gene, target)
      got <- got[match(want$barcode, got$barcode), , drop = FALSE]
      expect_identical(got$barcode, want$barcode)
      for (col in value_cols) {
        expect_equal(as.numeric(got[[col]]), as.numeric(want[[col]]),
                     tolerance = tol,
                     label = paste(run, gene, col))
      }
    }
  }
})
