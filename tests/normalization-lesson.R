# Independent arithmetic and lineage checks. Run Rscript --vanilla tests/normalization-lesson.R.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
cell <- "ATGCCAGAACGACT"
# Build the same sparse log layer as Explore without requiring graph or solver packages.
fixture <- function(x, raw = x, target = 10000) {
  run <- list(branch = x, raw = raw, retained = colnames(x), target = target,
              settings = list(target_rule = "fixed", target_fixed = target,
                              artifact = if (!identical(x, raw)) list(layer = "corrected")))
  list(run = run, expr = pl_expression(run))
}
a <- fixture(panel)
# Verify that the bundled example itself is intact before attributing a failure to the lesson.
stopifnot(identical(dim(panel), c(230L, 80L)), sum(panel) == 19633,
          sum(panel[, cell]) == 70, sum(panel["IL7R", ]) == 58, sum(panel["CD79A", ]) == 56)
failures <- character()
check <- function(label, code) {
  # Accumulate independent failures so one missing calculation cannot hide another.
  tryCatch({ force(code); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
near <- function(x, y) stopifnot(length(x) == length(y), max(abs(x - y)) < 1e-12)
check("fixed and median use both middle totals and all measured genes", {
  fixed <- pl_method_trace(a, "target_fixed", "IL7R", cell)
  median <- pl_method_trace(a, "target_median", "IL7R", cell)
  stopifnot(fixed$available, median$available, fixed$observed == 5, fixed$n == 70)
  near(median$middle, c(173,187))
  near(fixed$value, log(1 + 5 * 10000/70))
  near(median$value, log(1 + 5 * 180/70))
})
check("show the unclipped and clipped IL7R residual separately", {
  tr <- pl_method_trace(a, "pearson", "IL7R", cell)
  mu <- 70 * 58/19633
  near(tr$mu, mu)
  near(tr$variance, mu + mu^2/100)
  near(tr$residual, (5 - mu)/sqrt(mu + mu^2/100))
  near(tr$value, sqrt(80))
  stopifnot(tr$residual > tr$value, tr$clipped)
})
check("an observed zero can have a negative residual", {
  z <- pl_method_trace(a, "pearson", "CD79A", cell)
  stopifnot(z$available, z$observed == 0, !z$clipped)
  near(z$value, -0.4463921697742629)
  near(pl_method_trace(a, "target_fixed", "CD79A", cell)$value, 0)
})
check("zero expectation is undefined and excluded, never a fabricated zero", {
  x <- panel
  x["IL7R", ] <- 0
  z <- pl_method_trace(fixture(x), "pearson", "IL7R", cell)
  stopifnot(!z$available, is.na(z$value), grepl("undefined", z$reason))
})
check("corrected counts keep observed numerator and depth separate", {
  x <- panel
  x["IL7R", cell] <- 2
  z <- pl_method_trace(fixture(x, panel), "pearson", "IL7R", cell)
  near(c(z$observed, z$observed_n, z$y, z$n), c(5,70,2,67))
  near(z$mu, 67 * 55 / 19630)
})
check("odd cohort and custom target do not inherit example constants", {
  x <- panel[,c(2:9,1),drop=FALSE]
  fit <- fixture(x, target = 931)
  near(pl_method_trace(fit,"target_fixed","IL7R",cell)$value, log1p(5 * 931/70))
  m <- stats::median(Matrix::colSums(x))
  near(pl_method_trace(fit,"target_median","IL7R",cell)$middle, m)
  stopifnot(!pl_method_trace(fit,"pearson","IL7R",colnames(panel)[10])$available)
})
check("a saved input and a selected observation must agree", {
  z <- a$expr$log
  z["IL7R",cell] <- 999
  stopifnot(!pl_method_trace(a,"target_fixed","IL7R",cell, values=z)$available)
})
check("explanations use the chosen method and keep diagnostic trials separate", {
  for (m in pl_normalization_methods) {
    lesson <- pl_method_guide(m)
    stopifnot(nzchar(lesson$question), nzchar(lesson$use), nzchar(lesson$assumption), nzchar(lesson$check))
  }
  stopifnot(is.null(pl_method_guide("pearson_genes")))
})
if (length(failures)) stop(sprintf("%d method lesson checks failed", length(failures)))
