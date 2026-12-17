# Replay (page 34): reload the same source and settings and recover
# identical IDs, flags, distributions and traces.

testthat::local_edition(3)

# The whole first-milestone pipeline, from files on disk to traces and bins,
# with every setting passed in explicitly. No caching: each call re-reads
# data/classroom/ so that two runs are truly independent.
run_pipeline <- function(nmads = default_nmads, mt_pct_min = 8, top_k = 5,
                         target_rule = "fixed", fixed = 60,
                         amy_example = FALSE) {
  cls <- classroom_data(file.path(root, "data", "classroom"))
  empty <- cls$labels$barcode[as.logical(cls$labels$known_empty) %in% TRUE]
  cand <- cls$counts[, setdiff(colnames(cls$counts), empty), drop = FALSE]

  is_mt <- as.logical(cls$features$is_mt[match(rownames(cand),
                                               cls$features$feature_id)])
  metrics <- qc_metrics(cand, is_mt, top_k = top_k)
  limits <- qc_limits(metrics, nmads = nmads)
  flags <- qc_flags(metrics, limits, mt_pct_min = mt_pct_min)
  review <- review_cells(flags, cls$labels)
  retained <- review$barcode[review$keep %in% TRUE]

  branch <- make_branch(cls$counts, retained, amy_example = amy_example)
  target <- scale_target(branch, rule = target_rule, fixed = fixed)
  norm <- normalize_counts(branch, target)
  traces <- lapply(stats::setNames(rownames(branch), rownames(branch)),
                   function(g) trace_gene(branch, g, target))

  lt <- stats::setNames(metrics$log1p_total, metrics$barcode)
  red <- traces[["G01"]]
  bins <- list(
    totals = hist_bins(stats::setNames(metrics$total, metrics$barcode),
                       seq(0, 40, by = 4)),
    log_totals = hist_bins(lt, round((0:10) * 0.4, 10)),
    red_logged = hist_bins(stats::setNames(red$logged, red$barcode),
                           seq(0, 3.5, by = 0.5))
  )

  list(ids = colnames(cls$counts), candidates = colnames(cand),
       metrics = metrics, limits = limits, flags = flags, review = review,
       retained = retained, branch = branch, target = target, norm = norm,
       traces = traces, bins = bins)
}

test_that("replaying the observed run from the same files and settings is identical", {
  a <- run_pipeline()
  b <- run_pipeline()
  expect_identical(a$ids, b$ids)
  expect_identical(a$candidates, b$candidates)
  expect_identical(a$retained, b$retained)
  expect_identical(a$metrics, b$metrics)
  expect_identical(a$limits, b$limits)
  expect_identical(a$flags, b$flags)
  expect_identical(a$review, b$review)
  expect_identical(a$target, b$target)
  expect_identical(a$bins, b$bins)
  expect_identical(a$traces, b$traces)
  expect_identical(as.matrix(a$norm$scaled), as.matrix(b$norm$scaled))
  expect_identical(as.matrix(a$norm$logged), as.matrix(b$norm$logged))
})

test_that("replaying Amy's example with a median target is identical too", {
  a <- run_pipeline(target_rule = "median", amy_example = TRUE)
  b <- run_pipeline(target_rule = "median", amy_example = TRUE)
  expect_identical(a$retained, b$retained)
  expect_identical(a$target, b$target)
  expect_identical(a$bins, b$bins)
  expect_identical(a$traces, b$traces)
})

test_that("the replayed run still tells the page 34 story", {
  run <- run_pipeline()
  expect_identical(run$retained, retained7)
  expect_identical(run$flags$barcode[run$flags$flagged], "Nora")
  expect_identical(sum(run$branch), 80)
  expect_identical(length(run$traces), 25L)
  expect_equal(row_of(run$traces[["G01"]], "Bob")$scaled, 20, tolerance = tol)
})

test_that("a replay with a changed setting differs only where that setting reaches", {
  base <- run_pipeline()
  strict <- run_pipeline(nmads = with_nmads(total = 3))
  # The QC reference is fixed; only the bounds and memberships move.
  expect_identical(base$ids, strict$ids)
  expect_equal(limit_row(base$limits, "total")$median,
               limit_row(strict$limits, "total")$median, tolerance = tol)
  expect_setequal(strict$retained, setdiff(retained7, "Tess"))
})
