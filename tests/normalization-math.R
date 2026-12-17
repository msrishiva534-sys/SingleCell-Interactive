# From the project root run Rscript --vanilla tests/normalization-math.R.
# Keep the first failure from hiding other, independent regressions.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
failed <- character()
check <- function(label, expr) {
  # Collect each failed assertion and still fail the script at the end.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failed <<- c(failed, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}

# Exercise the real 230-gene, 80-cell panel. The denominator includes every measured gene.
counts <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
expr <- pl_expression(list(branch = counts, target = 10000))
genes <- rownames(counts)
fit <- pl_fit(expr, genes, npc = 30L)
scores <- fit$scores
stopifnot(ncol(scores) == 30L, nrow(scores) == 80L, sum(counts) == 19633)

# Exercise the existing scores-only interface used in historical diagnostic scripts.
check("a 15-PC trial leaves a 10-PC reference intact", {
  ref <- pl_knn(scores[, 1:10], 5L)
  result <- pl_representation(counts, scores, "npcs", 15L, npcs = 10L, k = 5L)
  stopifnot(identical(result$base_idx, ref$idx), identical(result$new_idx, pl_knn(scores[, 1:15], 5L)$idx))
})

# Synthetic sparse residuals can be negative everywhere except for implicit zeros.
check("signed sparse and dense moments agree with sample SD", {
  values <- cbind(negative = c(-2, -1, 0), constant = rep(-3, 3), mixed = c(-3, 0, 4))
  # The constant negative feature has no variance. The first column has sample SD one.
  for (x in list(Matrix::Matrix(values, sparse = TRUE), values)) {
    moments <- pl_moments(x)
    stopifnot(isTRUE(all.equal(moments$sd, apply(values, 2, sd))), identical(moments$center, colMeans(values)))
  }
})

# A missing expectation is different from seeing the expected value exactly.
check("zero expected count cannot become a zero residual in PCA", {
  empty <- rbind(counts, absent = 0)
  err <- tryCatch(pl_pearson_residuals(empty, "absent"), error = conditionMessage)
  stopifnot(is.character(err), grepl("undefined|zero", err, ignore.case = TRUE))
})

# Use the fit rank for PCA and the committed graph for all neighbor settings.
preview <- function(g, change = "target_median", value = NULL, used = genes, sc = scores) {
  pl_representation(counts, sc, change, value, npcs = ncol(sc), baseline_graph = g, baseline_genes = used)
}

# Independent check of distance order using only base R on the small panel.
nearest <- function(sc, metric, k) {
  # On unit vectors Euclidean distance is monotone in cosine distance.
  if (metric == "cosine") sc <- sc / sqrt(rowSums(sc^2))
  d <- as.matrix(stats::dist(sc))
  diag(d) <- Inf                         # Exclude the query cell by identity.
  t(vapply(seq_len(nrow(d)), function(i) order(d[i, ], seq_len(nrow(d)))[seq_len(k)], integer(k)))
}

# Refit with prcomp on the full panel, keeping 30 scores but comparing only ten.
median_layer <- log1p(sweep(as.matrix(counts), 2L, expr$totals / median(expr$totals), "/"))
reference <- prcomp(t(median_layer), scale. = TRUE, rank. = 30L)
for (metric in c("euclidean", "cosine")) {
  g <- pl_graph(scores, 10L, 5L, metric)
  check(paste(metric, "same-target preview preserves all links, distances and weights"), {
    r <- preview(g, "target_fixed", 10000)
    stopifnot(identical(r$base_idx, g$idx), identical(r$new_idx, g$idx), sum(r$shared) == 400L,
              identical(r$trial_graph$dist, g$dist), identical(r$trial_graph$W, g$W),
              identical(r$trial_graph$G, g$G), identical(r$genes, fit$genes))
  })
  check(paste(metric, "median preview matches independent 10-PC / k=5 calculation"), {
    r <- preview(g)
    expected <- nearest(reference$x[, 1:10], metric, 5L)
    # Compare ordered IDs and the per-cell intersections, including the denominator.
    kept <- vapply(1:80, function(i) sum(expected[i, ] %in% g$idx[i, ]), integer(1))
    stopifnot(identical(r$base_idx, g$idx), identical(r$new_idx, expected), r$links == 400L,
              identical(unname(r$shared), kept), r$npcs == 10L, identical(r$metric, metric))
    cat(sprintf("  %s retained %d/400 directed links\n", metric, sum(kept)))
  })
}

check("controlled Pearson trial freezes ordered genes and uses all measured counts for depth", {
  # Deliberately choose a reversed subset, independent of the deviance ranking.
  selected <- rev(genes[1:65])
  original <- pl_fit(expr, selected, npc = 20L)
  g <- pl_graph(original$scores, 7L, 4L, "cosine")
  x <- preview(g, "pearson", used = selected, sc = original$scores)
  # Calculate the expected counts independently of the app's residual helper.
  y <- as.matrix(counts[selected, ])
  mu <- outer(rowSums(y) / sum(counts), as.numeric(expr$totals))
  residual <- (y - mu) / sqrt(mu + mu^2 / 100)
  clipped <- pmin(pmax(residual, -sqrt(ncol(y))), sqrt(ncol(y)))
  trial <- prcomp(t(clipped), scale. = TRUE, rank. = 20L)
  stopifnot(identical(x$genes, selected), identical(x$baseline_genes, selected),
            identical(x$new_idx, nearest(trial$x[, 1:7], "cosine", 4L)))
})

# Return a failing status even when the final individual assertion succeeded.
if (length(failed)) stop(length(failed), " normalization regression(s) failed.", call. = FALSE)
