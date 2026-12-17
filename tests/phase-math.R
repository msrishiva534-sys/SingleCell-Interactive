# From the project root: Rscript --vanilla tests/phase-math.R
for (file in c("import", "normalize", "review", "qc", "pipeline", "phase_math"))
  source(file.path("R", paste0(file, ".R")))

close_to <- function(x, y, tolerance = 1e-10) {
  stopifnot(identical(dim(x), dim(y)), length(x) == length(y),
            all(is.finite(x)), all(is.finite(y)), max(abs(x - y)) <= tolerance)
}
must_fail <- function(expression, pattern) {
  message <- tryCatch({ force(expression); "" }, error = conditionMessage)
  if (!grepl(pattern, message, fixed = TRUE)) stop("Expected error containing '", pattern, "', got '", message, "'")
}
layer <- function(y, target = 10000) {
  if (nrow(y) && is.null(rownames(y))) rownames(y) <- paste0("g", seq_len(nrow(y)))
  if (ncol(y) && is.null(colnames(y))) colnames(y) <- paste0("cell", seq_len(ncol(y)))
  pl_expression(list(branch = y, retained = colnames(y), target = target))
}

# Independent dense reference, including both binomial terms at every cell.
reference_deviance <- function(y) {
  totals <- colSums(y)
  pooled <- rowSums(y) / sum(totals)
  xlog <- function(x, e) if (x == 0) 0 else x * log(x / e)
  result <- y * 0
  for (i in seq_len(nrow(y))) for (j in seq_len(ncol(y))) {
    n <- totals[j]
    e <- n * pooled[i]
    result[i, j] <- 2 * (xlog(y[i, j], e) + xlog(n - y[i, j], n - e))
  }
  result
}

fixture <- classroom_data()
before <- serialize(fixture$counts, NULL)
run <- run_pipeline(fixture)
expr <- pl_expression(run)
y <- as.matrix(run$branch)
stopifnot(inherits(expr$counts, "dgCMatrix"), inherits(expr$log, "dgCMatrix"),
          identical(dimnames(expr$log), dimnames(y)), identical(names(expr$totals), run$retained),
          identical(expr$totals, run$totals), sum(expr$totals) == 80)
close_to(as.matrix(expr$log), log(1 + 60 * sweep(y, 2L, colSums(y), "/")), 1e-14)
for (id in rownames(y)) {
  trace <- run_trace(run, id)
  stopifnot(identical(trace$barcode, colnames(expr$log)), identical(trace$logged, as.numeric(expr$log[id, ])))
}

# The 5th and 6th features tie. The six selected IDs also reproduce the
# standalone reference run's explained fraction in its first three PCs.
features <- pl_features(expr, 5L)
genes <- features$gene[features$selected]
stopifnot(identical(features$gene, rownames(y)),
          identical(genes, c("G01", "G02", "G03", "G05", "G12", "MT01")),
          all(features$rank[features$gene %in% c("G03", "G05")] == 5L))
dense_terms <- reference_deviance(y)
close_to(features$deviance, rowSums(dense_terms))
reordered <- expr
reordered$totals <- rev(reordered$totals)
stopifnot(identical(pl_features(reordered, 5L), features),
          identical(pl_deviance_terms(reordered, "G01"), pl_deviance_terms(expr, "G01")))
names(reordered$totals)[1] <- "unknown"
must_fail(pl_features(reordered), "keyed by")
for (id in rownames(y)) {
  terms <- pl_deviance_terms(expr, id)
  stopifnot(identical(terms$barcode, colnames(y)))
  close_to(terms$contribution, dense_terms[id, ])
  close_to(terms$expected, colSums(y) * sum(y[id, ]) / sum(y))
}
# Exact equality when only the membership of other cells changes at fixed
# target. The new population must still recompute pooled deviance shares.
small <- layer(y[, c("Tess", "Amy", "Bob", "Joe")], 60)
stopifnot(identical(as.matrix(small$log), as.matrix(expr$log[, colnames(small$log)])),
          !identical(pl_features(small, 5L)$share, features$share))
run10 <- run_pipeline(fixture, list(target_fixed = 10000))
runmed <- run_pipeline(fixture, list(target_rule = "median"))
fixed <- pl_expression(run10)
med <- pl_expression(runmed)
stopifnot(med$target == median(colSums(y)), fixed$target == 10000,
          identical(pl_features(fixed, 5L), pl_features(med, 5L)),
          identical(fixed$counts, med$counts), !identical(fixed$log, med$log))
close_to(fixed$log["G01", "Bob"], log1p(10000 * 2 / 6))
close_to(fixed$log["G01", "Joe"], log1p(10000 * 4 / 12))
stopifnot(identical(serialize(fixture$counts, NULL), before))

for (scaled in c(TRUE, FALSE)) {
  fit <- pl_fit(expr, genes, npc = 3L, scale = scaled)
  values <- t(log1p(sweep(y[genes, ], 2L, colSums(y), "/") * 60))
  ref <- stats::prcomp(values, center = TRUE, scale. = scaled, rank. = 3L)
  stopifnot(identical(rownames(fit$scores), colnames(y)), identical(rownames(fit$loadings), genes),
            identical(colnames(fit$scores), c("PC1", "PC2", "PC3")), identical(names(fit$center), genes),
            identical(names(fit$scale), genes), identical(names(fit$variance), colnames(fit$scores)))
  close_to(fit$center, colMeans(values))
  close_to(fit$sd, apply(values, 2L, stats::sd))
  close_to(fit$variance, ref$sdev[1:3]^2)
  close_to(fit$total_variance, sum(ref$sdev^2))
  stopifnot(sum(fit$variance) < fit$total_variance)
  if (scaled) close_to(sum(fit$variance) / fit$total_variance, 0.9682254, 1e-6)
  else stopifnot(all(fit$scale == 1))
  close_to(tcrossprod(fit$loadings), tcrossprod(ref$rotation))
  close_to(as.matrix(dist(fit$scores)), as.matrix(dist(ref$x)))
  z <- scale(values, center = TRUE, scale = scaled)
  close_to(fit$scores, z %*% fit$loadings)
  close_to(fit$variance, colSums(fit$scores^2) / (nrow(values) - 1L))
  shuffled <- fit
  shuffled$loadings <- fit$loadings[rev(genes), 3:1]
  shuffled$center <- rev(fit$center)
  shuffled$scale <- rev(fit$scale)
  shuffled$scores <- fit$scores[rev(rownames(fit$scores)), 3:1]
  stopifnot(identical(pl_triangle(expr, shuffled, "Amy", 2L), pl_triangle(expr, fit, "Amy", 2L)))
  for (cell in rownames(values)) for (k in 1:3) {
    tri <- pl_triangle(expr, fit, cell, k)
    stopifnot(identical(tri$terms$gene, genes))
    close_to(tri$terms$z, z[cell, ])
    close_to(tri$total, sum(z[cell, ]^2))
    close_to(tri$kept, sum(ref$x[cell, seq_len(k)]^2))
    close_to(tri$residual, sum((z[cell, ] - tri$terms$projected)^2))
    close_to(tri$total, tri$kept + tri$residual)
  }
}
# Hand-check a two-gene fit. Repeated profiles give rank one and PC1 scores
# +/-sqrt(3/2), independently of the arbitrary sign of the fitted vector.
pair <- layer(rbind(a = c(0, 0, 1, 1), b = c(0, 0, 1, 1),
                    other = c(4, 4, 2, 2), constant = rep(1, 4), absent = rep(0, 4)))
pair_fit <- pl_fit(pair, c("b", "constant", "a", "absent"), npc = 3L)
stopifnot(identical(pair_fit$genes, c("b", "a")), identical(pair_fit$dropped, c("constant", "absent")),
          ncol(pair_fit$scores) == 1L, pair_fit$rank == 1L)
close_to(abs(pair_fit$scores[, 1L]), rep(sqrt(3 / 2), 4L))
close_to(abs(pair_fit$loadings[, 1L]), rep(1 / sqrt(2), 2L))
close_to(pair_fit$variance, 2)
close_to(pl_triangle(pair, pair_fit, "cell2", 1L)$residual, 0)
must_fail(pl_triangle(pair, pair_fit, "cell2", 2L), "available")
must_fail(pl_triangle(pair, pair_fit, "missing", 1L), "barcode")
must_fail(pl_fit(pair, c("constant", "absent")), "No varying genes")
must_fail(pl_fit(pair, c("a", "a")), "unique")
must_fail(pl_fit(pair, c("missing", "a")), "absent")
must_fail(pl_fit(pair, "a", npc = 0), "whole number")
single <- pl_fit(pair, "a")
stopifnot(ncol(single$scores) == 1L, !any(single$tied))
# Two orthogonal directions, exactly tied. Check the whole subspace.
symmetric <- layer(diag(3L))
equal <- pl_fit(symmetric, paste0("g", 1:3), npc = 30L)
stopifnot(ncol(equal$scores) == 2L, all(equal$tied),
          pl_fit(symmetric, paste0("g", 1:3), 1L)$tied[1L])
close_to(equal$variance, c(1.5, 1.5))
close_to(tcrossprod(equal$loadings), diag(3) - matrix(1 / 3, 3, 3))
# Empty, constant-share and boundary counts.
boundary <- layer(rbind(only = c(3, 11, 7), absent = c(0, 0, 0)))
b <- pl_features(boundary)
stopifnot(all(b$deviance == 0), !any(b$selected), all(b$zero_variance),
          all(pl_deviance_terms(boundary, "only")$contribution == 0))
constant <- layer(outer(c(1, 2, 3), c(1, 7, 10, 100)))
stopifnot(all(pl_features(constant)$deviance == 0), all(pl_features(constant)$zero_variance))
must_fail(pl_fit(constant, "g1"), "No varying genes")
must_fail(pl_fit(layer(y[, 1L, drop = FALSE]), "G01"), "at least two")
must_fail(layer(cbind(y, Empty = 0)), "zero-total")
must_fail(layer(y[, FALSE, drop = FALSE]), "No retained")
must_fail(layer(y, 0), "positive finite target")
must_fail(layer(y + 0.5), "whole counts")
must_fail(layer(-y), "whole counts")
must_fail(layer(cbind(y, y[, 1:2])), "unique")
must_fail(layer(rbind(y, y[1L, , drop = FALSE])), "unique")
must_fail(pl_expression(list(branch = run$branch, retained = rev(run$retained), target = 60)), "disagree")
# MEX import removes non-RNA features before normalization. An empty
# barcode should remain in QC evidence but stay out of the retained fit.
for (name in c("mex_mixed_panel", "mex_zero_column")) {
  data <- read_counts_mex(file.path("tests", "fixtures", name))
  data$labels <- blank_labels(data$barcodes)
  unlabelled <- run_pipeline(data, list(target_fixed = 10000))
  rna <- pl_expression(unlabelled)
  stopifnot(all(is.na(data$features$is_mt)), identical(rownames(rna$log), rownames(y)),
            rna$totals["Bob"] == 6, !"Ghost" %in% colnames(rna$log))
  if (name == "mex_zero_column") stopifnot(!unlabelled$metrics$scorable[unlabelled$metrics$barcode == "Ghost"])
}
# Deliberately low memory cap tests the guard without allocating a huge matrix.
local({
  old <- options(pencil.phase.max_mib = 0.001)
  on.exit(options(old))
  stopifnot(!pl_pca_plan(expr, genes)$allowed)
  must_fail(pl_expression(run), "exceeds")
  must_fail(pl_fit(expr, genes), "exceeds")
})
# Cross blocks, mixed sparsity and explicitly stored zeros.
set.seed(1729)
random <- matrix(rbinom(193 * 47, 5, 0.04), nrow = 193)
random[1L, ] <- 1L
rnd <- layer(random)
rnd$counts@x[2L] <- 0
rnd <- layer(rnd$counts)
close_to(pl_features(rnd, 25L)$deviance, rowSums(reference_deviance(as.matrix(rnd$counts))), 1e-9)
cat("PASS sparse expression, deviance, ties, IDs, mask and target, memory guard, exact PCA and triangles.\n")

if (requireNamespace("irlba", quietly = TRUE)) {
  # 512,000 entries triggers the announced sparse approximation. Independent
  # exact reference checks both scaling modes without comparing arbitrary signs.
  set.seed(52)
  x <- Matrix::rsparsematrix(128, 4000, density = 0.07, rand.x = function(k) rpois(k, 8) + 1)
  x[1L, ] <- 1
  big <- layer(x)
  ids <- rev(rownames(big$log))
  previous <- .Random.seed
  for (scaled in c(FALSE, TRUE)) {
    fit <- pl_fit(big, ids, npc = 3L, scale = scaled, seed = 42L)
    stopifnot(fit$solver == "irlba::irlba", identical(.Random.seed, previous))
    ref <- stats::prcomp(t(as.matrix(big$log[ids, ])), scale. = scaled, rank. = 3L)
    close_to(fit$variance, ref$sdev[1:3]^2, 1e-7)
    close_to(fit$total_variance, sum(ref$sdev^2), 1e-7)
    close_to(tcrossprod(fit$loadings), tcrossprod(ref$rotation), 1e-6)
    tri <- pl_triangle(big, fit, "cell375", 2L)
    close_to(tri$total, tri$kept + tri$residual, 1e-7)
  }
  # Every selected row is the same. Even on the sparse path there can
  # only be one independent direction, regardless of the requested 30.
  repeated <- layer(rbind(matrix(rep(0:1, 2000), 128, 4000, byrow = TRUE), 1))
  low_rank <- pl_fit(repeated, paste0("g", 1:128), 30L)
  stopifnot(low_rank$solver == "irlba::irlba", ncol(low_rank$scores) == 1L)
  close_to(low_rank$variance, 128, 1e-7)
  cat("PASS sparse irlba vs prcomp, centered and scaled, with RNG restoration.\n")
} else cat("SKIP sparse approximation parity. Optional irlba is unavailable.\n")
