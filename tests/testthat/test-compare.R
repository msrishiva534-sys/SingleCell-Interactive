# Comparing two runs (pages 20, 26, 27, 34)
#
# Before comparing values, mark which barcodes are shared, added or removed.
# A barcode that left the run is different from a barcode that stayed with a
# value of zero. Only shared barcodes can have "changed" values.

testthat::local_edition(3)

red_counts <- function(counts, ids) {
  stats::setNames(as.numeric(as.matrix(counts)["G01", ids]), ids)
}

scaled_gene <- function(branch, gene, target = 60) {
  tr <- trace_gene(branch, gene, target)
  stats::setNames(as.numeric(tr$scaled), tr$barcode)
}

test_that("review removes Nora and Bag X, while Mia's red zero is retained and shared", {
  before <- red_counts(classroom()$counts, candidates9)
  after <- red_counts(classroom()$counts, retained7)
  cmp <- compare_runs(before, after)

  expect_setequal(ids_of(cmp$shared), retained7)
  expect_setequal(ids_of(cmp$removed), c("Nora", "BagX"))
  expect_identical(ids_of(cmp$added), character(0))
  # Mia has zero red in both runs. She is shared, not removed.
  expect_true("Mia" %in% ids_of(cmp$shared))
  expect_false("Mia" %in% ids_of(cmp$removed))
  # Nora also has zero red, but she left the run.
  expect_identical(before[["Nora"]], 0)
  expect_true("Nora" %in% ids_of(cmp$removed))
  expect_false("Nora" %in% ids_of(cmp$shared))
  # Review changes membership, never the counts of the bags that stay.
  expect_identical(ids_of(cmp$changed), character(0))
})

test_that("reversing the comparison turns removed barcodes into added ones", {
  before <- red_counts(classroom()$counts, candidates9)
  after <- red_counts(classroom()$counts, retained7)
  cmp <- compare_runs(after, before)
  expect_setequal(ids_of(cmp$added), c("Nora", "BagX"))
  expect_identical(ids_of(cmp$removed), character(0))
  expect_setequal(ids_of(cmp$shared), retained7)
})

test_that("observed vs Amy's example for amber G04: same seven bags, only Amy changes", {
  obs <- scaled_gene(obs_branch(), "G04")
  amy <- scaled_gene(amy_branch(), "G04")
  cmp <- compare_runs(obs, amy)
  expect_setequal(ids_of(cmp$shared), retained7)
  expect_identical(ids_of(cmp$added), character(0))
  expect_identical(ids_of(cmp$removed), character(0))
  expect_identical(ids_of(cmp$changed), "Amy")
})

test_that("observed vs Amy's example for red G01: only Amy changes at a fixed target of 60", {
  cmp <- compare_runs(scaled_gene(obs_branch(), "G01"),
                      scaled_gene(amy_branch(), "G01"))
  expect_identical(ids_of(cmp$changed), "Amy")
})

test_that("a recomputed median target can change every nonzero value, not just Amy's", {
  obs <- scaled_gene(obs_branch(), "G01", scale_target(obs_branch(), "median"))
  amy <- scaled_gene(amy_branch(), "G01", scale_target(amy_branch(), "median"))
  cmp <- compare_runs(obs, amy)
  # Target 9 -> 8 moves every bag with red; Mia and Lee stay at zero.
  expect_setequal(ids_of(cmp$changed), c("Bob", "Joe", "Amy", "Sam", "Tess"))
  expect_false(any(c("Mia", "Lee") %in% ids_of(cmp$changed)))
})

test_that("comparison is by ID, not by position", {
  a <- c(Bob = 20, Joe = 20, Amy = 12)
  b <- c(Amy = 12, Bob = 20, Joe = 20)
  cmp <- compare_runs(a, b)
  expect_setequal(ids_of(cmp$shared), c("Bob", "Joe", "Amy"))
  expect_identical(ids_of(cmp$changed), character(0))
})

test_that("a tiny example separates all three kinds of membership change", {
  a <- c(Bob = 2, Mia = 0, Nora = 0)
  b <- c(Bob = 3, Mia = 0, Tess = 2)
  cmp <- compare_runs(a, b)
  expect_setequal(ids_of(cmp$shared), c("Bob", "Mia"))
  expect_identical(ids_of(cmp$added), "Tess")
  expect_identical(ids_of(cmp$removed), "Nora")
  expect_identical(ids_of(cmp$changed), "Bob")
})
