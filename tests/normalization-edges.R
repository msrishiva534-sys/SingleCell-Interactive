# From the project root run Rscript --vanilla tests/normalization-edges.R.
# These synthetic checks isolate mathematical edge cases from empirical PBMC results.
for (file in c("phase_math", "graph_math", "norm_math")) source(file.path("R", paste0(file, ".R")))

# Require an informative rejection so unrelated errors cannot satisfy a guard test.
reject <- function(expr, pattern) {
  message <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(pattern, message, ignore.case = TRUE)) stop("Expected ", pattern, ", got '", message, "'")
}

# This four-cell fixture has duplicate profiles B and D, one constant and one absent gene.
raw <- as.matrix(read.delim("tests/acceptance/fixtures/counts.tsv", row.names = 1L))
expr <- pl_expression(list(branch = raw, target = 10000))        # Retain all measured genes for depth.
genes <- c("other", "signal")                                  # Reverse the usual feature order.
fit <- pl_fit(expr, genes, npc = 2L, seed = 123L)               # Fit two components before choosing one.
g <- pl_graph(fit$scores, 1L, 1L)                             # Force a tie at the last neighbor.
stopifnot(ncol(fit$scores) == 2L, identical(g$boundary_ties, c("A", "C")))

# Run the same controlled comparison with a different choice of graph or counts.
preview <- function(change, value = NULL, graph = g, ids = genes, counts = expr$counts) {
  pl_representation(counts, fit$scores, change, value, baseline_graph = graph,
                    baseline_genes = ids, seed = fit$seed)
}

# A and C choose B before the equally close D. B and D choose each other at distance zero.
same <- preview("target_fixed", 10000)
stopifnot(identical(same$new_idx, matrix(c(2L, 4L, 2L, 2L), ncol = 1L)),
          identical(same$genes, genes), identical(same$base_idx, g$idx), !same$detached,
          same$seed == 123L, same$npcs == 1L, same$links == 4L, all(same$shared == 1L),
          all(same$trial_graph$dist[c(2, 4), 1] == 0), identical(same$trial_graph$W, g$W))
cat("PASS one-PC graph, ordered ties, zero-distance duplicates and frozen feature order\n")

# In a saturated graph every cell retains every other cell, even if ranks change.
full <- pl_graph(fit$scores, 2L, 99L, "cosine")
fewer <- preview("npcs", 1L, graph = full)                     # Vary only the graph dimensions.
stopifnot(fewer$base_npcs == 2L, fewer$npcs == 1L, fewer$metric == "cosine",
          fewer$trial_graph$requested == 99L, fewer$k == 3L, fewer$links == 12L,
          all(fewer$shared == 3L), !identical(fewer$new_idx, fewer$base_idx))
cat("PASS capped k retains every directed pair despite changed ranks\n")

# Older scripts supply only scores. Their reconstructed graph must be labeled as detached.
old <- pl_representation(expr$counts, fit$scores, "npcs", 1L, npcs = 2L, k = 1L)
stopifnot(isTRUE(old$detached), identical(old$new_idx, g$idx),
          identical(old$base_idx, pl_knn(fit$scores, 1L)$idx))
cat("PASS scores-only compatibility retains the separate reference dimensionality\n")

# A different cell order, a missing feature or a new constant would invalidate a paired trial.
reject(preview("target_median", counts = expr$counts[, 4:1]), "ordered cells")
reject(preview("target_median", ids = c(genes, "missing")), "absent")
reject(preview("target_median", ids = c(genes, "steady")), "constant")
reject(preview("target_median", ids = rep("signal", 2L)), "unique")
reject(preview("npcs", 3L), "rank|PC count|available")
cat("PASS mismatched cells, missing or duplicated IDs, constant genes and unavailable PCs rejected\n")

# Extremely small limits exercise the guards without allocating a large stress matrix.
local({
  prior <- options(pencil.phase.max_mib = 0.0001)              # Insufficient even for this tiny trial.
  on.exit(options(prior))                                       # Restore the caller's memory budget.
  for (trial in c("pearson", "pearson_genes", "target_median", "npcs")) {
    # Reusing existing scores still allocates new neighbor and weight matrices.
    reject(preview(trial, value = if (trial == "npcs") 1L), "workspace|estimate|limit")
  }
  # A capped request can still require all n × (n - 1) directed entries.
  reject(pl_graph(fit$scores, 1L, 99L), "workspace|estimate|limit")
})
cat("PASS low-memory log, residual, residual-ranking and graph checks\n")

# With equal totals, these two genes deviate from their means by opposite amounts.
# Standardization makes the residual columns collinear, even though log PCA had rank two.
residuals <- pl_pearson_residuals(expr$counts, genes)
stopifnot(qr(scale(t(residuals)))$rank == 1L)                    # Independent rank calculation.
reject(preview("pearson"), "rank|fitted PC|component")          # A one-PC graph would mask the loss.
cat("PASS controlled trial rejects loss of fitted rank above the graph cutoff\n")

# Ranking and fitting need the same parameter domain. Positive infinity is a valid limit.
for (bad in list(0, NA_real_, c(1, 2))) {
  reject(pl_pearson_variance(expr$counts, theta = bad), "dispersion|theta")
  reject(pl_pearson_variance(expr$counts, clip = bad), "clip")
  reject(pl_pearson_residuals(expr$counts, genes, theta = bad), "dispersion|theta")
  reject(pl_pearson_residuals(expr$counts, genes, clip = bad), "clip")
}
# Under Poisson variation the signal residuals are 2, 0, -2 and 0. Check sample variance.
pv <- pl_pearson_variance(expr$counts, theta = Inf, clip = Inf, block = 1L)
stopifnot(abs(pv[["signal"]] - 8 / 3) < 1e-12, pv[["absent"]] == 0)
# A base matrix and implicit sparse zeros must produce the same named rankings across block sizes.
dense <- pl_pearson_variance(raw, theta = Inf, clip = Inf, block = 2L)
stopifnot(isTRUE(all.equal(dense, pv, tolerance = 1e-12)))
reject(pl_pearson_residuals(expr$counts, "absent"), "undefined|zero")
cat("PASS Pearson parameter guards, Poisson limit and absent-gene exclusion\n")
