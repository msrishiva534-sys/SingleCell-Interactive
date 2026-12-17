#!/usr/bin/env Rscript
# From the SingleCell Interactive project folder: Rscript --vanilla tools/ruler_math.R [new-folder]
# The PCA lesson deliberately uses a different cohort from the QC and UMAP lesson.
# All calculations and file writes use base R and the standard R distribution.

audit_rulers <- function(destination) {
  if (!file.exists("R/pca.R")) stop("Run from the SingleCell Interactive project folder.")
  if (file.exists(destination)) stop("Choose a new output folder: ", destination)
  source("R/pca.R", local = TRUE)
  counts <- as.matrix(read.csv("data/classroom/counts.csv", row.names = 1))
  features <- read.csv("data/classroom/features.csv")
  stopifnot(identical(rownames(counts), features$feature_id))
  lesson <- pca_classroom(list(counts = counts, features = features))
  raw <- lesson$raw
  dimnames(raw) <- list(lesson$names, features$feature_id)
  target <- lesson$target
  totals <- rowSums(raw)
  n <- nrow(raw)
  stopifnot(n == 36L, ncol(raw) == 25L, all(totals > 0))

  # Normalize once across all 25 colors, before restricting the PCA input.
  per_target <- target * raw / totals
  logged <- log1p(per_target)
  means <- colMeans(logged)
  centered <- sweep(logged, 2L, means)
  ss <- colSums(centered^2)
  sds <- sqrt(ss / (n - 1L))
  stopifnot(all(sds > 0))
  z <- sweep(centered, 2L, sds, "/")
  stopifnot(max(abs(colMeans(z))) < 1e-10, max(abs(colSums(z^2) - (n - 1))) < 1e-10)

  # Keep a failed or interrupted export separate until all tables pass the checks.
  stage <- tempfile("rulers-", tmpdir = dirname(destination))
  if (!dir.create(stage, recursive = TRUE)) stop("Cannot create output folder")
  on.exit(unlink(stage, recursive = TRUE))
  save_table <- function(values, name) {
    write.csv(values, file.path(stage, paste0(name, ".csv")), row.names = FALSE)
  }
  bag <- rep(rownames(raw), ncol(raw))
  color <- rep(features$name, each = n)
  save_table(data.frame(
    bag, color, count = c(raw), total = rep(totals, ncol(raw)), target,
    per_target = c(per_target), log1p = c(logged), mean_log = rep(means, each = n),
    deviation = c(centered), deviation_sq = c(centered^2),
    sample_sd = rep(sds, each = n), z = c(z), z_sq = c(z^2)
  ), "color_terms")
  save_table(data.frame(
    feature_id = features$feature_id, color = features$name, n,
    sum_log = colSums(logged), mean_log = means, sum_deviation = colSums(centered),
    sum_deviation_sq = ss, sample_variance = ss / (n - 1L), sample_sd = sds,
    sum_z = colSums(z), sum_z_sq = colSums(z^2)
  ), "color_summary")
  products <- crossprod(z)
  save_table(data.frame(
    color_a = rep(features$name, ncol(z)), color_b = rep(features$name, each = ncol(z)),
    sum_z_products = c(products), correlation = c(products) / (n - 1L)
  ), "cross_products")

  audit_fit <- function(fit) {
    columns <- fit$cols + 1L
    colors <- features$name[columns]
    data <- z[, columns, drop = FALSE]
    weights <- fit$weights
    p <- length(columns)
    pcs <- paste0("PC", seq_len(p))
    dimnames(weights) <- list(colors, pcs)
    # Anchor nonzero axes to the same sign convention as the classroom graphic.
    # Either direction on an axis gives identical squared lengths and distances.
    if (p == 2L) {
      stopifnot(max(abs(weights - matrix(c(1, -1, 1, 1), 2) / sqrt(2))) < 1e-10)
    } else {
      reference <- c(1, -1, -1, -1, 1, 1, 1, 1, -1, -1, 1, -1)
      stopifnot(fit$rank == length(reference))
      active <- seq_len(fit$rank)
      orientation <- reference * sign(drop(data["BagX", ] %*% weights[, active]))
      weights[, active] <- sweep(weights[, active], 2, orientation, "*")
    }

    scores <- data %*% weights
    energy <- colSums(scores^2)
    total_ss <- sum(data^2)
    expected_ss <- (n - 1L) * p
    contributions <- weights * data["BagX", ]
    stopifnot(max(abs(colSums(contributions) - scores["BagX", ])) < 1e-10,
              max(abs(crossprod(weights) - diag(p))) < 1e-10,
              max(abs(crossprod(scores) - diag(energy))) < 1e-9,
              max(abs(rowSums(scores^2) - rowSums(data^2))) < 1e-9,
              abs(total_ss - expected_ss) < 1e-9, qr(data)$rank == fit$rank)
    # Long tables are ordered by component, then by bag or color.
    loadings <- data.frame(colors_in_fit = p, pc = rep(pcs, each = p),
                           color = rep(colors, p), weight = c(weights))
    bagx <- data.frame(loadings, bagx_z = rep(data["BagX", ], p),
                       product = c(contributions), bagx_score = rep(scores["BagX", ], each = p))
    by_bag <- data.frame(colors_in_fit = p, pc = rep(pcs, each = n),
                         bag = rep(rownames(data), p), score = c(scores),
                         score_sq = c(scores^2))
    variance <- data.frame(colors_in_fit = p, pc = pcs,
                           score_ss = energy, total_ss, variance = energy / (n - 1L),
                           fraction = energy / total_ss, cumulative = cumsum(energy) / total_ss)
    singular <- svd(data, nu = 0, nv = 0)$d
    rank <- data.frame(colors_in_fit = p, n, rank = fit$rank,
                       tolerance = max(singular) * max(dim(data)) * .Machine$double.eps,
                       dependent_axes = p - fit$rank)

    # For each k, add one more squared coordinate difference for every pair.
    # Remove only the same bag. A distinct bag can have distance zero.
    cumulative <- matrix(0, n, n)
    nearest <- vector("list", p)
    i <- rep(seq_len(n), each = n - 1L)
    for (k in seq_len(p)) {
      difference <- outer(scores[, k], scores[, k], "-")
      cumulative <- cumulative + difference^2
      distances <- sqrt(cumulative)
      diag(distances) <- Inf
      # Deterministic ordering for equivalent distances, including numerical ties.
      ordered <- apply(round(distances, 10), 1L, order)
      j <- c(ordered[seq_len(n - 1L), , drop = FALSE])
      index <- cbind(i, j)
      nearest[[k]] <- data.frame(
        colors_in_fit = p, pcs_kept = k, bag = rownames(data)[i],
        position = rep(seq_len(n - 1L), n), neighbor = rownames(data)[j],
        new_pc_difference = difference[index], new_pc_sq = difference[index]^2,
        sum_sq = cumulative[index], distance = distances[index]
      )
    }
    stopifnot(max(abs(cumulative - as.matrix(dist(data))^2)) < 1e-8)
    list(loadings = loadings, scores = by_bag, variance = variance, rank = rank,
         bagx_contributions = bagx, neighbors = do.call(rbind, nearest))
  }
  results <- lapply(lesson$fits[c(1L, 3L)], audit_fit)
  for (name in names(results[[1L]])) {
    save_table(do.call(rbind, lapply(results, "[[", name)), name)
  }
  writeLines(c(
    "SingleCell Interactive   |   PCA classroom calculations",
    paste("Generated with", R.version.string),
    "The cohort contains 9 original bags plus 8 x 7 / 2 - 1 = 27 artificial pairs.",
    "Empty is set aside. Bob + Mia would duplicate BagX and is omitted.",
    "Each pair count is the sum of the two original counts for that color.",
    "color_terms.csv     per_target = target x count / total across all 25 colors.",
    "                    log1p = ln(1 + per_target). deviation = log1p - mean_log.",
    "color_summary.csv   mean_log = sum_log / n. sample_sd = sqrt(sum_deviation_sq / (n - 1)).",
    "                    z = deviation / sample_sd. Each color has n - 1 = 35 squared z units.",
    "cross_products.csv  Sum z_a x z_b over bags. Divide by n - 1 for the correlation.",
    "loadings.csv        Each column of svd(Z)$v gives one ruler, with an arbitrary sign.",
    "                    Two colors use (red - green) / sqrt(2) and (red + green) / sqrt(2).",
    "scores.csv          score = sum over colors of z x weight for a bag and a PC.",
    "bagx_contributions.csv  Add the products for each fit and PC to obtain BagX's score.",
    "variance.csv        score_ss = sum of score_sq over bags. variance = score_ss / (n - 1).",
    "                    fraction = score_ss / total_ss. cumulative sums fractions through this PC.",
    "rank.csv            Count singular values above tolerance. Remaining axes have zero variation",
    "                    to numerical precision and their individual directions are arbitrary.",
    "neighbors.csv       For each bag and k, sum the squared score differences through PC k.",
    "                    distance = sqrt(sum_sq). Position orders neighbors, with ties at",
    "                    10 decimal places resolved by classroom order. Filter by colors_in_fit,",
    "                    bag and pcs_kept, e.g. 25, BagX, 2. Compare the same neighbor across k.",
    "Values in the tables are rounded for file output only. Tiny deviations from zero reflect floating-point arithmetic."
  ), file.path(stage, "formulas.txt"))
  if (!file.rename(stage, destination)) stop("Could not publish completed calculation tables.")
  message("PCA calculations saved to ", destination)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Use Rscript --vanilla tools/ruler_math.R [new-folder]")
audit_rulers(if (length(args)) args[1] else "ruler-math")
