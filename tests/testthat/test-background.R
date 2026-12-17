# Background: how do we sample loose RNA? (pages 14-17)
#
# soup_profile() pools the counts of low-total droplets (strictly inside the
# range, like SoupX estimateSoup) before dividing, so a droplet with more
# molecules contributes more evidence. estimate_contamination() works
# backward from a marker that a group rarely owns.

testthat::local_edition(3)

practice_totals <- function() as_totals(classroom()$bg_practice_totals)
practice_genes <- function() as_gene_matrix(classroom()$bg_practice_genes)

# Look up one gene in sp$share or sp$gene_sums, named or positional.
pick_gene <- function(v, gene, genes = rownames(practice_genes())) {
  v <- drop(as.matrix(v))
  if (!is.null(names(v))) v[[gene]] else v[[match(gene, genes)]]
}
share_of <- function(sp, gene, genes = rownames(practice_genes())) {
  pick_gene(sp$share, gene, genes)
}
sum_of <- function(sp, gene, genes = rownames(practice_genes())) {
  pick_gene(sp$gene_sums, gene, genes)
}

# ---------------------------------------------------------------------------
# Page 14: the practice run
# ---------------------------------------------------------------------------

test_that("the practice run has droplets A-G with totals 3500, 5200, 12, 23, 4100, 8, 31", {
  totals <- practice_totals()
  expect_identical(names(totals), c("A", "B", "C", "D", "E", "F", "G"))
  expect_identical(unname(as.numeric(totals)), c(3500, 5200, 12, 23, 4100, 8, 31))
})

test_that("range (0, 100) selects C, D, F and G: 37 red of 74 pooled counts = 50%", {
  sp <- soup_profile(practice_totals(), practice_genes(), range = c(0, 100))
  expect_identical(ids_of(sp$selected), c("C", "D", "F", "G"))
  expect_identical(as.numeric(sp$pooled_total), 74)
  expect_identical(as.numeric(sum_of(sp, "G01")), 37)
  expect_equal(share_of(sp, "G01"), 37 / 74, tolerance = tol)
  expect_equal(share_of(sp, "G01"), 0.5, tolerance = tol)
})

test_that("the page 14 pool: orange 22/74, blue 9/74 and green 6/74", {
  sp <- soup_profile(practice_totals(), practice_genes(), range = c(0, 100))
  expect_equal(share_of(sp, "G03"), 22 / 74, tolerance = tol)
  expect_equal(share_of(sp, "G12"), 9 / 74, tolerance = tol)
  expect_equal(share_of(sp, "G07"), 6 / 74, tolerance = tol)
  expect_equal(sum(drop(as.matrix(sp$share))), 1, tolerance = tol)
})

test_that("the default range is (0, 100)", {
  a <- soup_profile(practice_totals(), practice_genes())
  b <- soup_profile(practice_totals(), practice_genes(), range = c(0, 100))
  expect_identical(ids_of(a$selected), ids_of(b$selected))
  expect_equal(drop(as.matrix(a$share)), drop(as.matrix(b$share)), tolerance = tol)
})

test_that("lowering the upper bound to 25 drops G: C, D and F give 20 red of 43 = 46.51%", {
  sp <- soup_profile(practice_totals(), practice_genes(), range = c(0, 25))
  expect_identical(ids_of(sp$selected), c("C", "D", "F"))
  expect_identical(as.numeric(sp$pooled_total), 43)
  expect_identical(as.numeric(sum_of(sp, "G01")), 20)
  expect_equal(share_of(sp, "G01"), 20 / 43, tolerance = tol)
  expect_equal(share_of(sp, "G01"), 0.4651, tolerance = 1e-4)
})

test_that("endpoints are excluded: a droplet whose total equals the bound is not selected", {
  # D has exactly 23 counts and F exactly 8.
  upper <- soup_profile(practice_totals(), practice_genes(), range = c(0, 23))
  expect_identical(ids_of(upper$selected), c("C", "F"))
  lower <- soup_profile(practice_totals(), practice_genes(), range = c(8, 100))
  expect_identical(ids_of(lower$selected), c("C", "D", "G"))
})

# ---------------------------------------------------------------------------
# Page 15: the classroom's own background bags
# ---------------------------------------------------------------------------

test_that("the classroom background bags hold 10 orange of 20 pencils, so orange share is 50%", {
  bg <- as_gene_matrix(classroom()$bg_classroom)
  expect_identical(colnames(bg), c("Empty", "Bag2", "Bag3", "Bag4"))
  expect_identical(sum(bg), 20)
  expect_identical(sum(bg["G03", ]), 10)
  expect_identical(sum(bg["G01", ]), 10)
  expect_equal(sum(bg["G03", ]) / sum(bg), 10 / 20, tolerance = tol)
})

test_that("the classroom background bags all fall below 100 counts, so explicit labels are needed", {
  bg <- as_gene_matrix(classroom()$bg_classroom)
  totals <- colSums(bg)
  sp <- soup_profile(totals, bg)
  expect_identical(ids_of(sp$selected), c("Empty", "Bag2", "Bag3", "Bag4"))
  expect_identical(as.numeric(sp$pooled_total), 20)
  expect_equal(share_of(sp, "G03", rownames(bg)), 10 / 20, tolerance = tol)
  expect_equal(share_of(sp, "G01", rownames(bg)), 10 / 20, tolerance = tol)
})

test_that("Class A has 100 pencils in ten bags, 10 of them orange", {
  ca <- classroom()$class_a
  expect_identical(nrow(ca), 10L)
  expect_identical(as.numeric(sum(ca$total)), 100)
  expect_identical(as.numeric(sum(ca$orange)), 10)
  expect_identical(as.numeric(ca$total[ca$cell == "Amy"]), 10)
  expect_identical(as.numeric(ca$orange[ca$cell == "Amy"]), 1)
})

# ---------------------------------------------------------------------------
# Pages 16-17: the contamination estimate under different assumptions
# ---------------------------------------------------------------------------

class_a_estimate <- function(owned) {
  ca <- classroom()$class_a
  estimate_contamination(observed_marker = sum(ca$orange),
                         owned_marker = owned,
                         marker_share = 10 / 20,
                         group_total = sum(ca$total))
}

test_that("owning no orange: 10 orange / 0.5 = 20 background pencils, a 20% contamination", {
  e <- class_a_estimate(0)
  expect_equal(e$attributed, 10, tolerance = tol)
  expect_equal(e$background_total, 20, tolerance = tol)
  expect_equal(e$fraction, 0.20, tolerance = tol)
})

test_that("owning four orange: 6 / 0.5 = 12 background pencils, 12%", {
  e <- class_a_estimate(4)
  expect_equal(e$attributed, 6, tolerance = tol)
  expect_equal(e$background_total, 12, tolerance = tol)
  expect_equal(e$fraction, 0.12, tolerance = tol)
})

test_that("owning all ten orange leaves nothing for the floor: 0%", {
  e <- class_a_estimate(10)
  expect_equal(e$attributed, 0, tolerance = tol)
  expect_equal(e$background_total, 0, tolerance = tol)
  expect_equal(e$fraction, 0, tolerance = tol)
})

test_that("the page 16 slider table: 0, 2, 4, 6, 8, 10 owned give 20, 16, 12, 8, 4, 0%", {
  owned <- c(0, 2, 4, 6, 8, 10)
  fractions <- vapply(owned, function(o) class_a_estimate(o)$fraction, numeric(1))
  expect_equal(fractions, c(0.20, 0.16, 0.12, 0.08, 0.04, 0), tolerance = tol)
})

test_that("a marker absent from the background cannot support the calculation", {
  expect_error(estimate_contamination(observed_marker = 10, owned_marker = 0,
                                      marker_share = 0, group_total = 100))
})
