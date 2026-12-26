# Inspect the retained count layer before PCA. Never apply a transform to a transformed value.
# Sparse columns keep the count matrix intact. The largest extra count block is 128 columns.
pl_guide_stats <- function(counts, totals = Matrix::colSums(counts)) {
  stopifnot(nrow(counts) > 0L, ncol(counts) > 0L, length(totals) == ncol(counts))
  n <- ncol(counts)
  g <- nrow(counts)
  sums <- as.numeric(Matrix::rowSums(counts))
  mean_gene <- sums / n
  detected <- squares <- numeric(g)
  # Filling a data-frame column one cell at a time repeatedly copies all preceding observations.
  per_cell <- integer(n)
  leaders <- rep.int(NA_character_, n)
  gene_ids <- rownames(counts)
  top <- matrix(NA_real_, n, 4, dimnames = list(NULL, c("top1", "top5", "top10", "top20")))
  for (first in seq.int(1L, n, by = 128L)) {
    js <- first:min(n, first + 127L)
    x <- Matrix::drop0(counts[, js, drop = FALSE])
    detected <- detected + tabulate(x@i + 1L, nbins = g)
    per_cell[js] <- diff(x@p)
    # Keep ties reproducible using RNA row order. Only positive counts can be a leader.
    for (j in which(per_cell[js] > 0)) {
      k <- (x@p[j] + 1L):x@p[j + 1L]
      order_by_count <- order(x@x[k], decreasing = TRUE, method = "radix")
      a <- js[j]
      leaders[a] <- gene_ids[x@i[k[order_by_count[1]]] + 1L]
      cumulative <- cumsum(x@x[k[head(order_by_count, 20L)]])
      top[a, ] <- cumulative[pmin(length(k), c(1,5,10,20))] / totals[a]
    }
    # Compute the centered sum of squares of stored values, then account for every implicit zero.
    x@x <- (x@x - mean_gene[x@i + 1L])^2
    squares <- squares + as.numeric(Matrix::rowSums(x))
  }
  variance <- if (n > 1) (squares + (n - detected) * mean_gene^2) / (n - 1) else NA_real_
  genes <- data.frame(gene = rownames(counts), mean = mean_gene, variance = variance,
                      detected = detected, fraction = detected / n)
  cells <- data.frame(barcode = colnames(counts), total = as.numeric(totals),
                      genes = per_cell, leader = leaders)
  list(cells = cbind(cells, top), genes = genes, zeros = 1 - sum(detected) / (as.double(g) * n))
}

# Match metadata to retained barcodes, never to the order of the uploaded rows.
pl_guide_parts <- function(cells, meta, field, what, gene_counts) {
  by <- rep("All retained", nrow(cells))
  if (field != "all") {
    stopifnot(field %in% names(meta), !anyDuplicated(meta$barcode))
    by <- as.character(meta[[field]][match(cells$barcode, meta$barcode)])
    missing <- is.na(by) | !nzchar(trimws(by))
    # Keep missing labels distinct from any sample actually named "(unlabelled)".
    unknown <- tail(make.unique(c(unique(by[!missing]), "(unlabelled)")), 1)
    by[missing] <- unknown
  }
  # Each row is still a cell. A selected gene's counts describe the dot in the mean/variance view.
  v <- if (what == "mean") as.numeric(gene_counts[cells$barcode]) else cells[[what]]
  stopifnot(length(v) == nrow(cells))
  if (startsWith(what, "top")) v <- v * 100
  split(setNames(v,cells$barcode), by)
}

# The plotted values and tabulated percentiles use the same units and handling of missing shares.
pl_guide_groups <- function(cells, meta, field, what = "total", gene_counts = NULL) {
  pl_guide_summary(pl_guide_parts(cells, meta, field, what, gene_counts), what)
}

pl_guide_summary <- function(parts, what) {
  rows <- lapply(names(parts), function(label) {
    all <- parts[[label]]
    # Names belong on observations. An empty named median cannot supply a row name.
    v <- unname(all[is.finite(all)])
    q <- quantile(v, c(.1,.25,.75,.9), names = FALSE)
    row <- data.frame(group = label, cells = length(all), used = length(v),
      mean = if (length(v)) mean(v) else NA_real_, p10 = q[1], p25 = q[2],
      median = median(v), p75 = q[3], p90 = q[4])
    if (what == "total") {
      positive <- v[v > 0]
      bounds <- quantile(positive, c(.1, .9), names = FALSE)
      row$positive_cells <- length(positive)
      row$positive_ratio <- bounds[2] / bounds[1]
    } else if (what == "mean") {
      row$detected <- sum(v > 0)
      row$variance <- var(v)
    }
    row
  })
  do.call(rbind, rows)
}

# The two teaching distributions have the same mean and different variances.
# The target is continuous. Only the nearest feasible integer enters the discrete probabilities.
pl_guide_sampling <- function(n, p, fold, theta) {
  stopifnot(length(n) == 1L, is.finite(n), n == round(n), n >= 1, n <= 10000,
            is.finite(p), p > 0, p < 1, is.finite(fold), fold >= 0, p * fold <= 1,
            is.finite(theta), theta >= 1, theta <= 1e5)
  mu <- n*p
  observed <- round(n*p*fold)
  variance <- mu + mu^2/theta
  # Omit at most one millionth of the tail for drawing only. Summary probabilities use full laws.
  k <- 0:max(qbinom(.999999, n, p), qnbinom(.999999, theta, mu = mu), observed)
  list(mu = mu, target = p*fold, observed = observed, k = k, n = n, p = p, theta = theta,
       variance = variance, sd = sqrt(variance), score = (observed-mu)/sqrt(variance),
       bin = dbinom(k, n, p), nb = dnbinom(k, theta, mu = mu))
}

# An abundant gene changes the denominator shared by all measured genes.
pl_guide_bias <- function(value) {
  y <- c(A = 10, B = 20, C = value)
  data.frame(gene = names(y), raw = y, share = y/sum(y), per100 = 100*y/sum(y),
             log = log1p(100*y/sum(y)), row.names = NULL)
}

# The deliberately small, exactly solvable system illustrates pooling without calling it a package fit.
pl_guide_pools <- function(value) {
  raw <- cbind(A = c(10, 20, 30), B = c(5, 10, 15), C = c(5, 10, value))
  rownames(raw) <- c("I", "II", "III")
  total <- rowSums(raw)
  pre <- raw / total
  ref <- colMeans(pre)
  pool <- rbind("I + II" = c(1,1,0), "II + III" = c(0,1,1), "I + III" = c(1,0,1))
  colnames(pool) <- rownames(raw)
  merged <- pool %*% pre
  ratio <- sweep(merged, 2, ref, "/")
  typical <- apply(ratio, 1, median)
  solution <- qr.solve(pool, typical)
  restored <- solution * total
  factor <- restored / mean(restored)
  list(raw = raw, total = total, pre = pre, ref = ref, pool = pool, merged = merged, ratio = ratio,
       median = typical, solution = solution, restored = restored, factor = factor, scaled = raw / factor)
}

# The two columns of absolute quantities differ by one common multiplier.
pl_guide_same <- function(fold) {
  cbind(Start = c(A = 10, B = 20, C = 60), C_falls = c(10,20,60/fold),
        AB_rise = c(10*fold,20*fold,60))
}
