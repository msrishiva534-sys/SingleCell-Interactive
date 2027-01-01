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
check("source coordinates respect format, filtering, earlier corrections and imported IDs", {
  r <- a$run
  i <- match("IL7R",rownames(panel))
  j <- match(cell,colnames(panel))
  r$features <- data.frame(feature_id=rownames(panel),name=rownames(panel),mtx_row=seq_len(nrow(panel)))
  r$features$name[i] <- "<T-cell marker>"
  text <- function(r) gsub("[[:space:]]+"," ",as.character(pl_matrix_source(r,"IL7R",cell)))
  r$format <- "tsv"
  stopifnot(grepl(sprintf("TSV line %d, field %d",i+1L,j+1L),text(r),fixed=TRUE),
            grepl("&lt;T-cell marker&gt;",text(r),fixed=TRUE),
            grepl("Correction history is unknown",text(r),fixed=TRUE))
  r$format <- "mex"
  r$features$mtx_row <- r$features$mtx_row+4L
  r$settings$correction <- "yes"
  stopifnot(grepl(sprintf("Source matrix row %d, column %d",i+4L,j),text(r),fixed=TRUE),
            grepl("Earlier counts are unavailable",text(r),fixed=TRUE))
  r$format <- "baron"
  r$baron_rows <- setNames(312L,cell)
  stopifnot(grepl(sprintf("CSV line 312, field %d",i+4L),text(r),fixed=TRUE))
  r$format <- "pdc101"
  r$pdc_columns <- setNames(422L,cell)
  stopifnot(grepl(sprintf("TSV line %d, field 422",i+5L),text(r),fixed=TRUE))
  r$settings$amy_applied <- TRUE
  with_edit <- a
  with_edit$run <- r
  stopifnot(grepl("Amy example",text(r),fixed=TRUE),pl_method_trace(with_edit,"target_fixed","IL7R",cell)$corrected)
  stopifnot(grepl("unavailable",as.character(pl_matrix_source(r,"unmeasured",cell))))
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
check("biological examples cover both sides of every method without offering a diagnostic trial", {
  for (method in c(pl_preview_methods,"log10k","log1k","FT10k")) {
    x <- pl_normalization_example(method)
    stopifnot(length(x)==3L,all(nzchar(x)),!anyDuplicated(x))
  }
  stopifnot(identical(pl_normalization_example("target_fixed",1000),pl_normalization_example("log1k")),
            identical(pl_normalization_example("target_fixed",10000),pl_normalization_example("log10k")),
            identical(pl_normalization_example("FT10k"),pl_normalization_example("freeman_tukey")),
            !identical(pl_normalization_example("target_median"),pl_normalization_example("target_fixed")),
            is.null(pl_normalization_example("pearson_genes")),is.null(pl_normalization_example("modelgenevar")),
            grepl("plasma cells",pl_normalization_example("scran")[1]),
            grepl("activated T cells",pl_normalization_example("scran")[2]),
            grepl("independent",pl_normalization_example("scran")[3]))
})
if (length(failures)) stop(sprintf("%d method lesson checks failed", length(failures)))
