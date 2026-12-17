# Review: which records actually left? (page 20)
#
# A flag asks for review. A decision changes membership. review_cells()
# combines QC flags, imported labels (known doublet) and recorded overrides
# into a keep mask plus a reason for every exclusion. It never zeroes a
# column; it only decides membership.

testthat::local_edition(3)

default_review <- function(overrides = NULL, nmads = default_nmads) {
  review_cells(classroom_qc(nmads = nmads)$flags, classroom()$labels,
               overrides = overrides)
}

kept_ids <- function(rv) rv$barcode[rv$keep %in% TRUE]

kept_total <- function(rv) {
  sum(classroom()$counts[, kept_ids(rv), drop = FALSE])
}

override <- function(barcode, keep, reason) {
  data.frame(barcode = barcode, keep = keep, reason = reason,
             stringsAsFactors = FALSE)
}

test_that("the default review keeps seven bags (Bob, Joe, Amy, Mia, Lee, Sam, Tess) with 80 counts", {
  rv <- default_review()
  expect_true(all(c("barcode", "keep", "reasons") %in% names(rv)))
  expect_identical(kept_ids(rv), retained7)
  # Page 20: 98 - 1 (Empty) - 3 (Nora) - 14 (Bag X) = 80.
  expect_identical(kept_total(rv), 80)
})

test_that("Nora leaves for her MT flag, and her reason says so", {
  nora <- row_of(default_review(), "Nora")
  expect_false(nora$keep)
  expect_match(nora$reasons, "MT|mito", ignore.case = TRUE)
})

test_that("Bag X leaves as a known doublet even though it passed numeric QC", {
  bagx <- row_of(default_review(), "BagX")
  expect_false(bagx$keep)
  expect_match(bagx$reasons, "doublet", ignore.case = TRUE)
})

test_that("every excluded bag has a recorded reason, and every retained bag is kept", {
  rv <- default_review()
  for (id in retained7) {
    expect_true(row_of(rv, id)$keep)
  }
  excluded <- rv[!(rv$keep %in% TRUE), , drop = FALSE]
  expect_setequal(excluded$barcode, c("Nora", "BagX"))
  expect_true(all(nzchar(excluded$reasons)))
})

test_that("a reasoned override keeping Nora wins over her flag, giving eight bags", {
  rv <- default_review(override("Nora", TRUE, "Reviewer: small intact cell is plausible"))
  expect_true(row_of(rv, "Nora")$keep)
  expect_identical(length(kept_ids(rv)), 8L)
  expect_setequal(kept_ids(rv), c(retained7, "Nora"))
  expect_identical(kept_total(rv), 83)
})

test_that("an override excluding Tess leaves six bags and 80 - 28 = 52 counts", {
  rv <- default_review(override("Tess", FALSE, "Stricter total rule from the QC review"))
  expect_false(row_of(rv, "Tess")$keep)
  expect_setequal(kept_ids(rv), setdiff(retained7, "Tess"))
  expect_identical(length(kept_ids(rv)), 6L)
  expect_identical(kept_total(rv), 52)
  expect_match(row_of(rv, "Tess")$reasons, "Stricter total rule", fixed = TRUE)
})

test_that("the stricter total rule excludes Tess too, but Nora is counted once", {
  rv <- default_review(nmads = with_nmads(total = 3))
  expect_setequal(kept_ids(rv), setdiff(retained7, "Tess"))
  expect_identical(kept_total(rv), 52)
  expect_identical(sum(rv$barcode == "Nora"), 1L)
})

test_that("overlapping reasons are all listed: Nora fails total and MT under three MADs", {
  rv <- default_review(nmads = with_nmads(total = 3))
  reasons <- row_of(rv, "Nora")$reasons
  expect_match(reasons, "MT|mito", ignore.case = TRUE)
  expect_match(reasons, "total|count|depth", ignore.case = TRUE)
})

test_that("overlapping reasons are all listed: a flagged bag that is also a known doublet", {
  labels <- classroom()$labels
  labels$known_doublet[labels$barcode == "Nora"] <- TRUE
  rv <- review_cells(classroom_qc()$flags, labels)
  reasons <- row_of(rv, "Nora")$reasons
  expect_false(row_of(rv, "Nora")$keep)
  expect_match(reasons, "MT|mito", ignore.case = TRUE)
  expect_match(reasons, "doublet", ignore.case = TRUE)
})

test_that("turning off exclude_flagged keeps Nora but still drops the known doublet", {
  rv <- review_cells(classroom_qc()$flags, classroom()$labels,
                     exclude_flagged = FALSE)
  expect_true(row_of(rv, "Nora")$keep)
  expect_false(row_of(rv, "BagX")$keep)
})

test_that("an unscorable (zero-total) bag is excluded by review", {
  base <- candidate_counts()
  ghost <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                dims = c(nrow(base), 1L),
                                dimnames = list(rownames(base), "Ghost"))
  x <- cbind(base, ghost)
  m <- qc_metrics(x, mt_flags(x))
  f <- qc_flags(m, qc_limits(m))
  # API.md says review_cells() drops unscorable rows but lists no
  # `scorable` column in qc_flags(); carry it over from the metrics if the
  # flags table does not already include it.
  if (!"scorable" %in% names(f)) {
    f$scorable <- m$scorable[match(f$barcode, m$barcode)]
  }
  labels <- classroom()$labels
  ghost_label <- labels[labels$barcode == "Bob", , drop = FALSE]
  ghost_label$barcode <- "Ghost"
  labels <- rbind(labels, ghost_label)
  rv <- review_cells(f, labels)
  expect_false(row_of(rv, "Ghost")$keep)
  expect_true(nzchar(row_of(rv, "Ghost")$reasons))
  expect_setequal(kept_ids(rv), retained7)
})
