# Quality control: what can we tell from one bag? (pages 7-13, 34)
#
# QC runs on the original counts of the nine candidates (the known empty bag
# is set aside). Each metric gets its own median and unscaled MAD
# (mad(x, constant = 1)), and a bag is flagged only when a metric falls
# strictly outside its bounds. For MT, both the relative (log-odds) rule and
# the absolute > 8% rule must agree.

testthat::local_edition(3)

# ---------------------------------------------------------------------------
# Page 7: one row of metrics per bag
# ---------------------------------------------------------------------------

test_that("the nine candidates are the ten bags minus the known empty bag, holding 97 counts", {
  counts <- candidate_counts()
  expect_identical(colnames(counts), candidates9)
  expect_identical(sum(counts), 97)
})

test_that("totals are 6, 12, 10, 8, 9, 7, 3, 28, 14 in matrix order", {
  m <- classroom_qc()$metrics
  expect_identical(m$barcode, candidates9)
  expect_identical(as.numeric(m$total), c(6, 12, 10, 8, 9, 7, 3, 28, 14))
  expect_true(all(m$scorable))
})

test_that("detected colors: Bob and Joe see 3, Tess sees all 25 and Bag X sees 3 + 8 = 11", {
  m <- classroom_qc()$metrics
  expect_identical(as.numeric(m$genes), c(3, 3, 9, 8, 9, 6, 2, 25, 11))
})

test_that("MT counts and MT shares: Bob 1/6 and Joe 2/12 both round to 16.7%, Amy has 0%", {
  m <- classroom_qc()$metrics
  mt <- c(1, 2, 0, 1, 1, 1, 2, 3, 2)
  total <- c(6, 12, 10, 8, 9, 7, 3, 28, 14)
  expect_identical(as.numeric(m$mt), mt)
  expect_identical(as.numeric(m$other), total - mt)
  expect_equal(as.numeric(m$mt_pct), 100 * mt / total, tolerance = tol)
  mt_pct <- by_barcode(m, "mt_pct")
  expect_equal(mt_pct[["Bob"]], mt_pct[["Joe"]], tolerance = tol)
  expect_identical(as.numeric(mt_pct[["Amy"]]), 0)
  expect_equal(mt_pct[["Nora"]], 200 / 3, tolerance = tol)
})

test_that("top-5 share: Amy (2+1+1+1+1)/10 = 60%, Sam 6/7 = 85.7%, Tess 8/28 = 28.57%", {
  m <- classroom_qc()$metrics
  topk_sum <- c(6, 12, 6, 5, 5, 6, 3, 8, 8)
  total <- c(6, 12, 10, 8, 9, 7, 3, 28, 14)
  expect_identical(as.numeric(m$topk_sum), topk_sum)
  expect_equal(as.numeric(m$topk_pct), 100 * topk_sum / total, tolerance = tol)
  expect_equal(by_barcode(m, "topk_pct")[["Sam"]], 600 / 7, tolerance = tol)
  # Bob and Nora both reach 100%: concentration cannot tell sparse from damaged.
  expect_identical(as.numeric(by_barcode(m, "topk_pct")[c("Bob", "Nora")]),
                   c(100, 100))
})

test_that("Bob's QC value is ln(1 + 6) = 1.945910 and every transform matches its formula", {
  m <- classroom_qc()$metrics
  expect_equal(by_barcode(m, "log1p_total")[["Bob"]], log(7), tolerance = tol)
  expect_equal(by_barcode(m, "log1p_total")[["Bob"]], 1.945910, tolerance = 1e-6)
  expect_equal(as.numeric(m$log1p_total), log1p(as.numeric(m$total)),
               tolerance = tol)
  expect_equal(as.numeric(m$log1p_genes), log1p(as.numeric(m$genes)),
               tolerance = tol)
  # Smoothed MT log odds, ln[(M + 1) / (N + 1)]. Amy's zero MT still gives
  # the finite ln(1 / 11).
  expect_equal(as.numeric(m$mt_logodds),
               log((as.numeric(m$mt) + 1) / (as.numeric(m$other) + 1)),
               tolerance = tol)
  expect_equal(by_barcode(m, "mt_logodds")[["Amy"]], log(1 / 11), tolerance = tol)
  expect_equal(by_barcode(m, "mt_logodds")[["Nora"]], log(3 / 2), tolerance = tol)
})

# ---------------------------------------------------------------------------
# Pages 9, 12 and 13: medians, unscaled MADs and bounds
# ---------------------------------------------------------------------------

test_that("qc_limits describes each metric's column, side and reference size", {
  l <- classroom_qc()$limits
  expect_setequal(l$metric, c("total", "genes", "topk", "mt"))
  expect_identical(limit_row(l, "total")$column, "log1p_total")
  expect_identical(limit_row(l, "genes")$column, "log1p_genes")
  expect_identical(limit_row(l, "topk")$column, "topk_pct")
  expect_identical(limit_row(l, "mt")$column, "mt_logodds")
  expect_identical(limit_row(l, "total")$side, "both")
  expect_identical(limit_row(l, "genes")$side, "both")
  expect_identical(limit_row(l, "topk")$side, "both")
  expect_identical(limit_row(l, "mt")$side, "upper")
  expect_identical(as.numeric(l$n_ref), rep(9, 4))
  expect_false(any(l$zero_mad))
  expect_identical(as.numeric(limit_row(l, "total")$nmads), 5)
  expect_identical(as.numeric(limit_row(l, "mt")$nmads), 3)
})

test_that("total: median is Lee's ln(10) and the MAD is Joe's distance 0.262364", {
  r <- limit_row(classroom_qc()$limits, "total")
  mad_total <- abs(log(13) - log(10))
  expect_equal(r$median, log(10), tolerance = tol)
  expect_equal(r$mad, mad_total, tolerance = tol)
  # The PDF prints 6 decimals; testthat tolerance is relative, so compare rounded.
  expect_equal(round(r$mad, 6), 0.262364)
})

test_that("total: five MADs give log bounds 0.990764 to 3.614406", {
  r <- limit_row(classroom_qc()$limits, "total")
  mad_total <- abs(log(13) - log(10))
  expect_equal(r$lower, log(10) - 5 * mad_total, tolerance = tol)
  expect_equal(r$upper, log(10) + 5 * mad_total, tolerance = tol)
  expect_equal(r$lower, 0.990764, tolerance = 1e-6)
  expect_equal(r$upper, 3.614406, tolerance = 1e-6)
  # Back in counts: exp(bound) - 1 gives about 1.693 to 36.129.
  expect_equal(expm1(r$lower), 1.693, tolerance = 1e-3)
  expect_equal(expm1(r$upper), 36.129, tolerance = 1e-4)
})

test_that("genes: median is Mia's ln(9), MAD ln(12) - ln(9) = 0.287682, bounds 0.7588 to 3.6356", {
  r <- limit_row(classroom_qc()$limits, "genes")
  mad_genes <- log(12) - log(9) # = ln(4/3), Bag X's distance from Mia
  expect_equal(r$median, log(9), tolerance = tol)
  expect_equal(r$mad, mad_genes, tolerance = tol)
  expect_equal(r$mad, 0.287682, tolerance = 1e-6)
  expect_equal(r$lower, log(9) - 5 * mad_genes, tolerance = tol)
  expect_equal(r$upper, log(9) + 5 * mad_genes, tolerance = tol)
  expect_equal(r$lower, 0.7588, tolerance = 1e-4)
  expect_equal(r$upper, 3.6356, tolerance = 1e-4)
})

test_that("top-5: median 62.5%, MAD 23.2142857 pp, and limits beyond 0% and 100%", {
  r <- limit_row(classroom_qc()$limits, "topk")
  mad_topk <- 600 / 7 - 62.5 # Sam's |85.7143 - 62.5|
  expect_equal(r$median, 62.5, tolerance = tol)
  expect_equal(r$mad, mad_topk, tolerance = tol)
  expect_equal(r$mad, 23.2142857, tolerance = 1e-8)
  expect_equal(r$lower, 62.5 - 5 * mad_topk, tolerance = tol)
  expect_equal(r$upper, 62.5 + 5 * mad_topk, tolerance = tol)
  # No possible proportion can be flagged by this rule here.
  expect_lt(r$lower, 0)
  expect_gt(r$upper, 100)
})

test_that("MT: median is Mia's ln(0.25), MAD is Sam's 0.133531, upper limit -0.9857, no lower", {
  r <- limit_row(classroom_qc()$limits, "mt")
  mad_mt <- abs(log(2 / 7) - log(0.25)) # = ln(8/7)
  expect_equal(r$median, log(0.25), tolerance = tol)
  expect_equal(r$mad, mad_mt, tolerance = tol)
  expect_equal(round(r$mad, 6), 0.133531)
  expect_equal(r$upper, log(0.25) + 3 * mad_mt, tolerance = tol)
  expect_equal(r$upper, -0.9857, tolerance = 1e-4)
  expect_true(is.na(r$lower))
})

test_that("MADs are unscaled: R's default 1.4826 multiplier would widen the limits", {
  m <- classroom_qc()$metrics
  r <- limit_row(classroom_qc()$limits, "total")
  expect_equal(r$mad, stats::mad(m$log1p_total, constant = 1), tolerance = tol)
  expect_false(isTRUE(all.equal(r$mad, stats::mad(m$log1p_total))))
})

# ---------------------------------------------------------------------------
# Pages 11 and 34: who is flagged, and why
# ---------------------------------------------------------------------------

test_that("Nora alone is flagged, and only by the MT rule", {
  f <- classroom_qc()$flags
  expect_identical(f$barcode, candidates9)
  expect_identical(f$barcode[f$flagged], "Nora")
  expect_identical(f$barcode[f$flag_mt], "Nora")
  expect_false(any(f$flag_total))
  expect_false(any(f$flag_genes))
  expect_false(any(f$flag_topk))
  # No classroom metric has a zero MAD, so nothing needs manual review.
  expect_false(any(f$needs_review))
  nora <- row_of(f, "Nora")
  expect_true(nora$flag_mt_relative)
  expect_true(nora$flag_mt_pct)
  expect_match(nora$reasons, "MT|mito", ignore.case = TRUE)
})

test_that("Bob passes MT: his -1.0986 is below the -0.9857 limit despite 16.7% MT", {
  qc <- classroom_qc()
  bob_m <- row_of(qc$metrics, "Bob")
  bob_f <- row_of(qc$flags, "Bob")
  expect_equal(bob_m$mt_logodds, log(2 / 6), tolerance = tol)
  expect_lt(bob_m$mt_logodds, limit_row(qc$limits, "mt")$upper)
  expect_false(bob_f$flag_mt_relative)
  expect_true(bob_f$flag_mt_pct)
  expect_false(bob_f$flag_mt)
  expect_false(bob_f$flagged)
  expect_identical(bob_f$reasons, "")
})

test_that("every bag except Amy exceeds 8% MT, but only Nora is also relatively high", {
  f <- classroom_qc()$flags
  expect_identical(f$barcode[!f$flag_mt_pct], "Amy")
  expect_identical(f$barcode[f$flag_mt_relative], "Nora")
})

test_that("Bag X passes all numeric QC; only its construction says it is a doublet", {
  qc <- classroom_qc()
  bagx <- row_of(qc$flags, "BagX")
  expect_false(bagx$flag_total)
  expect_false(bagx$flag_genes)
  expect_false(bagx$flag_topk)
  expect_false(bagx$flag_mt_relative)
  expect_false(bagx$flag_mt)
  expect_false(bagx$flagged)
  # Its smoothed MT odds are 3 / 13.
  expect_equal(row_of(qc$metrics, "BagX")$mt_logodds, log(3 / 13), tolerance = tol)
  # The doublet label is separate evidence, not a QC flag.
  lab <- classroom()$labels
  expect_true(as.logical(lab$known_doublet[lab$barcode == "BagX"]))
})

test_that("tightening MT to two MADs (-1.1192) catches Bob but not Joe at the same 16.7%", {
  qc <- classroom_qc(nmads = with_nmads(mt = 2))
  r <- limit_row(qc$limits, "mt")
  expect_equal(r$upper, log(0.25) + 2 * log(8 / 7), tolerance = tol)
  expect_equal(r$upper, -1.1192, tolerance = 1e-4)
  expect_true(row_of(qc$flags, "Bob")$flag_mt_relative)
  expect_false(row_of(qc$flags, "Joe")$flag_mt_relative)
  # The reference (median and MAD) does not move when only nmads changes.
  expect_equal(r$median, log(0.25), tolerance = tol)
  expect_equal(r$mad, log(8 / 7), tolerance = tol)
})

test_that("three MADs on totals (1.5155 to 3.0897): Nora falls below and Tess rises above", {
  qc <- classroom_qc(nmads = with_nmads(total = 3))
  r <- limit_row(qc$limits, "total")
  mad_total <- abs(log(13) - log(10))
  expect_equal(r$lower, log(10) - 3 * mad_total, tolerance = tol)
  expect_equal(r$upper, log(10) + 3 * mad_total, tolerance = tol)
  expect_equal(r$lower, 1.5155, tolerance = 1e-4)
  expect_equal(r$upper, 3.0897, tolerance = 1e-4)
  f <- qc$flags
  expect_setequal(f$barcode[f$flag_total], c("Nora", "Tess"))
  expect_lt(row_of(qc$metrics, "Nora")$log1p_total, r$lower)
  expect_gt(row_of(qc$metrics, "Tess")$log1p_total, r$upper)
  expect_setequal(f$barcode[f$flagged], c("Nora", "Tess"))
})

test_that("Nora flagged by both total and MT lists both reasons, and is counted once", {
  f <- classroom_qc(nmads = with_nmads(total = 3))$flags
  nora <- row_of(f, "Nora")
  expect_match(nora$reasons, "total|count|depth", ignore.case = TRUE)
  expect_match(nora$reasons, "MT|mito", ignore.case = TRUE)
  expect_identical(sum(f$barcode == "Nora"), 1L)
})

# ---------------------------------------------------------------------------
# Page 34 edge cases
# ---------------------------------------------------------------------------

test_that("an exact cutoff passes: a value equal to a bound is not flagged", {
  # Five bags of 8 counts with largest entries 3, 4, 5, 5, 6. Using top_k = 1
  # gives top shares 37.5, 50, 62.5, 62.5 and 75% (all exact in binary).
  # Median 62.5, MAD 12.5, so one MAD puts the bounds at exactly 50 and 75.
  x <- tiny_counts(A = c(3, 3, 2, 0), B = c(4, 2, 2, 0), C = c(5, 2, 1, 0),
                   D = c(5, 1, 1, 1), E = c(6, 1, 1, 0))
  m <- qc_metrics(x, rep(FALSE, 4), top_k = 1)
  expect_identical(as.numeric(m$topk_pct), c(37.5, 50, 62.5, 62.5, 75))

  l <- qc_limits(m, nmads = with_nmads(topk = 1))
  r <- limit_row(l, "topk")
  expect_identical(as.numeric(r$lower), 50)
  expect_identical(as.numeric(r$upper), 75)

  f <- qc_flags(m, l)
  expect_false(row_of(f, "B")$flag_topk) # equal to the lower bound
  expect_false(row_of(f, "E")$flag_topk) # equal to the upper bound
  expect_true(row_of(f, "A")$flag_topk)  # strictly below: flagged
})

test_that("an exact classroom cutoff passes: bounds set to Nora's and Tess's own totals", {
  qc <- classroom_qc()
  l <- qc$limits
  i <- which(l$metric == "total")
  l$lower[i] <- row_of(qc$metrics, "Nora")$log1p_total
  l$upper[i] <- row_of(qc$metrics, "Tess")$log1p_total
  f <- qc_flags(qc$metrics, l)
  expect_false(any(f$flag_total))
})

test_that("relatively high MT alone does not flag: Nora passes if the absolute cutoff is 70%", {
  f <- classroom_qc(mt_pct_min = 70)$flags
  nora <- row_of(f, "Nora")
  expect_true(nora$flag_mt_relative)
  expect_false(nora$flag_mt_pct) # 66.7% is not above 70%
  expect_false(nora$flag_mt)
  expect_false(nora$flagged)
})

test_that("relatively high MT alone does not flag: Bob at two MADs with a 20% cutoff", {
  f <- classroom_qc(nmads = with_nmads(mt = 2), mt_pct_min = 20)$flags
  bob <- row_of(f, "Bob")
  expect_true(bob$flag_mt_relative)
  expect_false(bob$flag_mt_pct) # 16.7% is not above 20%
  expect_false(bob$flag_mt)
})

test_that("a raw MT share above 8% alone does not flag: Joe has 16.7% but typical log odds", {
  joe <- row_of(classroom_qc()$flags, "Joe")
  expect_true(joe$flag_mt_pct)
  expect_false(joe$flag_mt_relative)
  expect_false(joe$flag_mt)
  expect_false(joe$flagged)
})

test_that("zero MAD prompts review instead of automatic exclusion", {
  # Eight identical bags and one different bag: the median distance is 0,
  # so any bound would collapse onto the median.
  same <- c(2, 1, 1, 0)
  x <- tiny_counts(S1 = same, S2 = same, S3 = same, S4 = same,
                   S5 = same, S6 = same, S7 = same, S8 = same,
                   Odd = c(6, 3, 2, 1))
  m <- qc_metrics(x, rep(FALSE, 4))
  l <- qc_limits(m)
  r <- limit_row(l, "total")
  expect_true(r$zero_mad)
  expect_identical(as.numeric(r$mad), 0)

  f <- qc_flags(m, l)
  odd <- row_of(f, "Odd")
  expect_false(odd$flag_total)
  expect_false(odd$flagged)
  expect_true(odd$needs_review)
  expect_true(nzchar(odd$reasons))
  expect_false(any(f$flagged))
})

test_that("a zero-total bag is unscorable and stays out of the medians and MADs", {
  base <- candidate_counts()
  ghost <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                dims = c(nrow(base), 1L),
                                dimnames = list(rownames(base), "Ghost"))
  x <- cbind(base, ghost)
  m <- qc_metrics(x, mt_flags(x))
  g <- row_of(m, "Ghost")
  expect_false(g$scorable)
  expect_identical(as.numeric(g$total), 0)
  expect_true(is.na(g$mt_pct))
  expect_true(is.na(g$topk_pct))
  expect_true(is.na(g$mt_logodds))

  l <- qc_limits(m)
  ref <- classroom_qc()$limits
  for (metric in c("total", "genes", "topk", "mt")) {
    expect_equal(limit_row(l, metric)$median, limit_row(ref, metric)$median,
                 tolerance = tol)
    expect_equal(limit_row(l, metric)$mad, limit_row(ref, metric)$mad,
                 tolerance = tol)
    expect_identical(as.numeric(limit_row(l, metric)$n_ref), 9)
  }

  # The nine real candidates get exactly the same flags as before.
  f <- qc_flags(m, l)
  f9 <- f[match(candidates9, f$barcode), , drop = FALSE]
  expect_identical(f9$flagged, classroom_qc()$flags$flagged)
})
