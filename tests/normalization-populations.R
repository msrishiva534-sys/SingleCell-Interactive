# From the app root, run Rscript --vanilla tests/normalization-populations.R.
# The first fixtures are synthetic arithmetic checks, with deliberately chosen directed edges.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
failures <- character()
check <- function(label, expr) {
  # Run all scenarios even when the first one fails, then exit nonzero on any failure.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}
near <- function(a, b) stopifnot(length(a) == length(b), length(a) > 0, max(abs(a - b)) < 1e-12)
ids <- letters[1:6]
depth <- setNames(2^(2:7), ids)                           # Equally spaced on the log-depth scale.
marker <- c(1L, 0L, 2L, 0L, 3L, 0L)                     # a, c, e have at least one observed marker count.
raw <- rbind(G = marker, H = depth - marker, Zero = 0)
input <- raw
input["G", "a"] <- 0                                    # Simulate a correction without changing the observed row.
input["H", "a"] <- depth["a"]                            # Keep input depth fixed in this algebra fixture.
scores <- cbind(log(depth), c(1, 0, 1, 0, 1, 0), 100 * depth)
# A third fitted PC exists but the graphs only use two.
a <- list(key = "first", source = "capture-hash", capture = "one", mask = "fixed",
          expr = list(counts = input, totals = depth), run = list(raw = raw, retained = ids),
          fit = list(scores = scores, genes = "G"))
b <- a
b$key <- "second"
b$fit$genes <- "H"
# Change signs and rotate the plane. These geometric operations must preserve the diagnostic.
b$fit$scores[, 1:2] <- scores[, 1:2] %*% matrix(c(3, 4, 4, -3) / 5, ncol = 2)
graph <- function(key, edges) list(ids = ids, fit_key = key, idx = matrix(edges, ncol = 2, byrow = TRUE),
  settings = list(npcs = 2L, metric = "euclidean"), k = 2L)
g <- graph(a$key, c(2,3, 3,4, 1,6, 2,5, 6,4, 5,1))
h <- graph(b$key, c(4,5, 1,5, 4,6, 1,6, 6,1, 5,2))
labels <- setNames(c("A","A","A","B","B",NA), ids)      # Missing labels must not create another group.

check("frozen labels, directed denominators and imported observations", {
  z <- pl_population_evidence(a, b, "G", g, h, rev(labels))
  x <- z$rows[z$rows$group == "A", ]
  stopifnot(z$missing_groups == 1L, z$measured, z$in_before, !z$in_after, nrow(z$rows) == 2L,
            nrow(x) == 1L, x$cells == 3L, x$detected == 2L,
            x$same_before == 4L, x$labelled_before == 5L, x$same_after == 1L, x$labelled_after == 5L,
            x$marker_before == 2L, x$marker_after == 1L, x$marker_links == 4L)
  stopifnot(is.na(z$rows$depth_before[z$rows$group == "B"]))  # Two cells always lie on a line.
})

# Fit each selected score on log depth with an intercept, then combine sums of squares.
independent <- function(x, n, cosine = FALSE) {
  if (cosine) x <- x / sqrt(rowSums(x^2))
  sums <- apply(x, 2, function(y) {
    f <- lm(y ~ log(n))
    c(total = sum((y - mean(y))^2), unexplained = sum(resid(f)^2))
  })
  1 - sum(sums[2, ]) / sum(sums[1, ])
}
check("depth fraction matches independent regression after rotation, sign reversal and cosine scaling", {
  for (metric in c("euclidean", "cosine")) {
    left <- g
    right <- h
    left$settings$metric <- right$settings$metric <- metric
    z <- pl_population_evidence(a, b, "G", left, right, labels)
    x <- z$rows[z$rows$group == "A", ]
    expected <- independent(scores[1:3, 1:2], depth[1:3], metric == "cosine")
    near(x$depth_before, expected)
    near(x$depth_after, expected)
  }
})
check("constant depths or scores, unmeasured genes and measured zeros stay distinct", {
  flat <- a
  flat$expr$totals[] <- 7
  flat$expr$counts["H", ] <- 7 - flat$expr$counts["G", ]
  z <- pl_population_evidence(flat, flat, "unmeasured", g, g)
  x <- z$rows
  stopifnot(!z$measured, nrow(x) == 1L, x$cells == 6L, is.na(x$detected), is.na(x$depth_before),
            is.na(x$marker_before), is.na(x$marker_links), is.na(x$labelled_before))
  flat <- a
  flat$fit$scores[,] <- 1
  z <- pl_population_evidence(flat, flat, "Zero", g, g)
  stopifnot(z$measured, z$rows$detected == 0L, z$rows$marker_links == 0L, is.na(z$rows$depth_after))
})
check("sample-specific rare groups and missing sample coverage", {
  samples <- setNames(c("x", "y", "x", "x", NA, "y"), ids)
  z <- pl_population_evidence(a, b, "G", g, h, labels, rev(samples))
  row <- z$rows[z$rows$sample == "y" & z$rows$group == "A", ]
  stopifnot(z$missing_samples == 1L, nrow(z$rows) == 3L, nrow(row) == 1L,
            row$cells == 1L, row$detected == 0L, row$marker_links == 0L, is.na(row$depth_after))
  # b's first neighbor is c, which has label A but comes from the other sample.
  stopifnot(row$same_before == 1L, row$labelled_before == 2L)
})
check("refuse duplicate metadata keys, stale graphs and changed input layers", {
  # Require a real diagnostic first, so a missing implementation cannot satisfy a rejection test.
  stopifnot(pl_population_evidence(a, b, "G", g, h)$measured)
  reject <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
  reject(pl_population_evidence(a, b, "G", g, h, c(labels, labels[1])))
  reject(pl_population_evidence(a, b, "G", g, g))
  stale <- b
  stale$mask <- "other"
  reject(pl_population_evidence(a, stale, "G", g, h))
  stale <- b
  stale$expr$totals[1] <- 0
  reject(pl_population_evidence(a, stale, "G", g, h))
})

# Public expression data. Compare real PC scores and graph edges using an independent calculation.
check("80-cell public panel agrees with direct raw count and fitted graph arithmetic", {
  panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
  panel$labels <- blank_labels(panel$barcodes)
  run <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000))
  snapshot <- pl_snapshot(run, pl_identity(panel), list(n = 50L, npc = 10L, scale = TRUE, seed = 42L), pl_versions())
  parent <- c(snapshot, pl_compute(pl_payload(snapshot)))
  baseline <- pl_graph(parent$fit$scores, 5L, 5L, "cosine", fit_key = parent$key)
  trial <- pl_representation(run$branch, parent$fit$scores, "pearson", n_genes = 50L,
    baseline_graph = baseline, baseline_genes = parent$fit$genes, keep_fit = TRUE)
  child <- pl_adopt_preview(parent, baseline, trial, "Public PBMC")
  active <- trial$trial_graph
  active$fit_key <- child$key
  positive <- as.numeric(panel$counts["IL7R", baseline$ids]) > 0
  x <- pl_population_evidence(parent, child, "IL7R", baseline, active)$rows
  stopifnot(x$cells == 80L, x$detected == sum(positive), x$marker_links == sum(positive) * 5L,
            x$marker_before == sum(positive[baseline$idx[positive, ]]),
            x$marker_after == sum(positive[active$idx[positive, ]]))
  n <- Matrix::colSums(run$branch)
  near(x$depth_before, independent(parent$fit$scores[, 1:5], n, TRUE))
  near(x$depth_after, independent(child$fit$scores[, 1:5], n, TRUE))
  cat("  IL7R positive cells", x$detected, "links before and after", x$marker_before, x$marker_after,
      "out of", x$marker_links, "depth fractions", x$depth_before, x$depth_after, "\n")
})
if (length(failures)) stop(length(failures), " population checks failed.", call. = FALSE)
