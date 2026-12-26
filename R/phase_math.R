# Explore numerical layer. All matrices have genes in rows and barcodes in
# columns until the fit, where rows become observations. No Shiny dependencies.

pl_integer <- function(x, field, min_value = 1L) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x != floor(x) || x < min_value || x > .Machine$integer.max)
    stop(sprintf("%s must be a whole number from %d to %d.", field, min_value, .Machine$integer.max))
  as.integer(x)
}

pl_check_ids <- function(ids, field) {
  if (!is.character(ids) || !length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop(sprintf("Provide unique, nonempty %s.", field))
}

pl_memory_limit <- function() {
  limit <- getOption("pencil.phase.max_mib", 512)
  if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) || limit <= 0)
    stop("Set option pencil.phase.max_mib to a positive number of MiB.")
  limit
}

# Reserve space for sparse copies, pointers, metadata and per-gene workspace.
# This estimates the current job, not R's resident memory or other sessions.
pl_sparse_mib <- function(x) {
  nnz <- if (inherits(x, "dgCMatrix")) length(x@x) else prod(dim(x))
  (64 * nnz + 256 * sum(as.double(dim(x)))) / 2^20
}

# Both foreground and worker processes need the same list for fitting and replay.
pl_log_methods <- c("target_fixed", "target_median")
pl_depth_methods <- c(pl_log_methods, "freeman_tukey")
pl_normalization_methods <- c(pl_depth_methods, "pearson", "scran", "sct")
# The preset is a recipe, not an extra mathematical transform.
pl_preview_methods <- c(pl_normalization_methods, "wagner")

# Freeman–Tukey for counts, shifted down by one so an unobserved gene stays at zero.
# Rationalizing sqrt(1+x) - 1 avoids subtracting nearly equal numbers for small x.
pl_freeman_tukey <- function(x) sqrt(x) + x / (sqrt(x + 1) + 1)

# Apply the chosen transform only after scaling each cell to the same total.
pl_depth_layer <- function(run, transform) {
  counts <- run$branch
  if (length(dim(counts)) != 2L || !ncol(counts) || !nrow(counts))
    stop("No retained cells or genes. Review QC and the RNA feature layer.")
  pl_check_ids(rownames(counts), "feature IDs")
  pl_check_ids(colnames(counts), "barcodes")
  if (!is.null(run$retained) && !identical(colnames(counts), run$retained))
    stop("Retained IDs and the active count layer disagree. Re-run QC.")
  peak <- pl_sparse_mib(counts)
  if (peak > pl_memory_limit())
    stop(sprintf("Sparse analysis estimate %.1f MiB exceeds %.1f MiB. Use a smaller capture or raise pencil.phase.max_mib if memory permits.",
                 peak, pl_memory_limit()))
  if (!inherits(counts, "dgCMatrix")) {
    counts <- Matrix::Matrix(counts, sparse = TRUE)
    counts <- methods::as(methods::as(counts, "generalMatrix"), "CsparseMatrix")
    if (!inherits(counts, "dgCMatrix")) stop("A numeric RNA count matrix is required.")
  }
  x <- counts@x
  if (any(!is.finite(x)) || any(x < 0) || any(x != floor(x)))
    stop("Binomial ranking requires finite, nonnegative whole counts.")
  totals <- Matrix::colSums(counts)
  if (sum(totals) >= 2^53) stop("Pooled counts exceed the exact integer range of this analysis.")
  if (any(totals == 0))
    stop(sprintf("%d zero-total barcodes cannot be normalized, including %s. Exclude them in QC and run again.",
                 sum(totals == 0), names(totals)[which(totals == 0)[1L]]))
  target <- run$target
  if (!is.numeric(target) || length(target) != 1L || !is.finite(target) || target <= 0)
    stop("Normalization needs a positive finite target. Check retained totals.")
  # Same operation order as trace_gene. A zero stays zero, including implicit
  # sparse entries. Copy on modify protects the source and accepted QC branch.
  values <- counts
  # A column has one multiplier per stored count. Implicit zeros remain sparse.
  values@x <- transform(x * rep.int(as.numeric(target / totals), diff(counts@p)))
  if (any(!is.finite(values@x))) stop("Normalization overflow. Use a smaller target.")
  list(counts = counts, totals = totals, target = target, values = values, peak_mib = peak)
}

# Initial fits, marker summaries and the log lesson always keep the original log scale.
pl_expression <- function(run) {
  layer <- pl_depth_layer(run, log1p)
  # Preserve the choice even when the current median happens to equal the fixed target.
  method <- if (identical(run$settings$target_rule, "median")) "target_median" else "target_fixed"
  # The initial PCA and the teaching view share one sparse matrix until another fit is adopted.
  list(counts = layer$counts, totals = layer$totals, target = layer$target, log = layer$values,
       peak_mib = layer$peak_mib, values = layer$values, method = method)
}

# Every full-fit calculation must use the numeric input that generated its scores.
pl_input_values <- function(expr) {
  if (!is.null(expr[["values"]])) return(expr[["values"]])  # Keep signed residuals untouched.
  # The separate two-gene lesson and earlier log snapshots only carry a log matrix.
  if (is.null(expr$method) || expr$method %in% pl_log_methods)
    return(expr$log)
  stop("The selected PCA input is missing. Run that normalization again.")
}

# Use the method recorded with the fit, even if the sidebar now shows a different draft.
pl_input_label <- function(expr) {
  if (is.null(expr$method)) return("Log expression")      # Older log-only teaching snapshots.
  switch(expr$method,
         target_fixed = "Fixed-target log expression",
         target_median = "Median-depth log expression",
         freeman_tukey = "Freeman–Tukey square root",
         wagner = "Wagner-inspired median square root · all varying genes",
         scran = "scran pooled log expression",
         pearson = "Analytic Pearson residuals",
         sct = "SCTransform v2 residuals",
         stop("Unknown PCA input method."))
}

# Townes et al. 2019, doi:10.1186/s13059-019-1861-6. For each half of
# the split, subtract observed - expected to reduce cancellation. These
# corrections cancel in the sum. log1p is stable near the expected count.
pl_dev_part <- function(observed, expected) {
  delta <- observed - expected
  out <- expected
  active <- observed > 0
  close <- active & abs(delta) < 0.5 * expected
  far <- active & !close
  out[close] <- observed[close] * log1p(delta[close] / expected[close]) - delta[close]
  out[far] <- observed[far] * log(observed[far] / expected[far]) - delta[far]
  out
}

pl_binomial <- function(y, total, share) {
  e <- total * share
  d <- 2 * (pl_dev_part(y, e) + pl_dev_part(total - y, total - e))
  # Include implicit zeros exactly as in the sparse aggregation below.
  zero <- y == 0
  d[zero] <- -2 * total[zero] * log1p(-rep_len(share, length(y))[zero])
  d[y / total == share] <- 0
  if (any(!is.finite(d)) || any(d < -1e-9)) stop("Invalid binomial deviance. Check counts and totals.")
  pmax(d, 0)
}

pl_depths <- function(counts, totals) {
  ids <- colnames(counts)
  if (length(totals) != length(ids) || anyDuplicated(names(totals)) ||
      !setequal(names(totals), ids) || any(!is.finite(totals)) || any(totals <= 0))
    stop("Positive depths must be keyed by the retained barcodes.")
  unname(totals[ids])
}

pl_deviance_terms <- function(expr, gene) {
  if (length(gene) != 1L || !gene %in% rownames(expr$counts)) stop("Choose a gene from this count layer.")
  y <- as.numeric(expr$counts[gene, ])
  total <- pl_depths(expr$counts, expr$totals)
  share <- sum(y) / sum(total)
  data.frame(barcode = colnames(expr$counts), count = y, total = total,
             expected = total * share, contribution = pl_binomial(y, total, share),
             stringsAsFactors = FALSE)
}

# A sparse transpose makes each feature a contiguous slice. Process no more
# than one feature's nonzero entries at a time, in groups of up to 64 genes.
# For zeros the contribution is -2*n*log(1-p), linear in cell depth n.
pl_feature_scores <- function(counts, totals, n = 2000L) {
  n <- pl_integer(n, "Requested feature count")
  totals <- pl_depths(counts, totals)
  grand <- sum(totals)
  share <- unname(Matrix::rowSums(counts)) / grand
  a <- Matrix::t(counts)
  score <- numeric(ncol(a))
  for (start in seq.int(1L, ncol(a), by = 64L)) {
    for (j in start:min(ncol(a), start + 63L)) {
      p <- share[j]
      if (p == 0 || p == 1) next
      idx <- (a@p[j] + 1):a@p[j + 1L]
      depths <- totals[a@i[idx] + 1L]
      score[j] <- sum(pl_binomial(a@x[idx], depths, p)) -
        2 * (grand - sum(depths)) * log1p(-p)
    }
  }
  # Same minimum positive score and cutoff tolerance as trace_to_umap.R.
  ordered <- sort(score)
  positive <- sum(score > 1e-9)
  cutoff <- if (positive) ordered[length(ordered) + 1L - min(n, positive)] else Inf
  data.frame(gene = rownames(counts), share = share, deviance = score,
             rank = length(score) + 1L - findInterval(score + 1e-10, ordered),
             selected = score > 1e-9 & score >= cutoff - 1e-10,
             stringsAsFactors = FALSE)
}

# Rows are cells. A gene can contain negative residuals, positive values and zeros.
pl_moments <- function(a) {
  # Every retained cell contributes to the mean, including unrecorded sparse zeros.
  n <- nrow(a)
  # Only a general compressed column stores all its nonzero observations in this layout.
  compressed <- inherits(a, "dgCMatrix")
  # An empty sparse column has mean and standard deviation zero.
  center <- sd <- numeric(ncol(a))
  # Work one gene at a time to avoid materializing a dense cells-by-genes matrix.
  for (j in seq_len(ncol(a))) {
    if (compressed) {
      # Adjacent offsets delimit the stored entries for this gene.
      stored <- a@p[j + 1L] - a@p[j]
      if (!stored) next  # No stored values means every cell has a zero here.
      values <- a@x[(a@p[j] + 1):a@p[j + 1L]]  # Read just this column's entries.
    } else {
      # Dense residuals and structured matrices expose the full column by indexing.
      values <- as.numeric(a[, j])
      stored <- n  # These values already include every zero.
    }
    # An undefined residual must be resolved before fitting principal components.
    if (any(!is.finite(values))) stop("PCA needs finite values in every selected feature.")
    # Implicit zeros add nothing to the numerator but still count toward n.
    center[j] <- sum(values) / n
    # If entries were omitted, zero may be either endpoint of the signed range.
    lo <- min(values)
    hi <- max(values)
    if (stored < n) {
      lo <- min(lo, 0)  # For a positive-only column, an implicit zero is the minimum.
      hi <- max(hi, 0)  # For a negative-only column, an implicit zero is the maximum.
    }
    # Scale the roundoff tolerance by magnitude so a negative constant also drops out.
    if (n > 1L && hi - lo > 16 * .Machine$double.eps * max(abs(lo), abs(hi)))
      # Sum centered squares for stability. Each omitted zero contributes the squared mean.
      sd[j] <- sqrt((sum((values - center[j])^2) + (n - stored) * center[j]^2) / (n - 1))
  }
  # Preserve gene identity when a downstream fit filters or reorders the columns.
  names(center) <- names(sd) <- colnames(a)
  list(center = center, sd = sd)
}

# A marker is a measured feature ID, never the first match for a possibly ambiguous symbol.
# Canonical order gives identical cache and replay keys for equivalent sets of requests.
pl_include_ids <- function(requested, measured) {
  if (!length(requested)) return(NULL)
  if (!is.character(requested) || !is.null(dim(requested)) || anyNA(requested) ||
      any(!nzchar(trimws(requested))) || !all(requested %in% measured))
    stop("A requested PCA marker is missing or invalid. Choose measured gene IDs from this dataset.")
  unname(measured[measured %in% requested])
}

# Reapply the marker request after each new count ranking. Never change scores or displace a tie.
pl_include_ranked <- function(ranking, requested) {
  ids <- pl_include_ids(requested, ranking$gene)
  if (!length(ids)) return(ranking)
  ranking$deviance_selected <- ranking$selected
  ranking$marker_requested <- ranking$gene %in% ids
  # Keep the request visible after cell filtering or sampling. A zero share has no fitted Pearson value.
  ranking$marker_added <- ranking$marker_requested & !ranking$deviance_selected & ranking$share > 0
  ranking$selected <- ranking$deviance_selected | ranking$marker_added
  ranking
}

pl_features <- function(expr, n = 2000L, include_genes = NULL) {
  result <- pl_include_ranked(pl_feature_scores(expr$counts, expr$totals, n), include_genes)
  result$zero_variance <- unname(pl_moments(Matrix::t(expr$log))$sd == 0)
  if (length(include_genes)) {
    # A request can be recorded even when there is no usable variation between retained cells.
    result$marker_added <- result$marker_added & !result$zero_variance
    result$selected <- result$deviance_selected | result$marker_added
  }
  result
}

# Estimate the actual PCA input, which may be denser than the teaching matrix.
pl_pca_plan <- function(expr, genes, npc = 30L) {
  pl_layer_plan(pl_input_values(expr), genes, npc)
}

# Estimate memory directly from the genes-by-cells layer before allocating scores.
# Full SVD reserves matrix copies, a thin factorization and LAPACK workspace.
# Truncated SVD reserves sparse copies and a Krylov basis plus score buffers.
pl_layer_plan <- function(values, genes, npc = 30L) {
  npc <- pl_integer(npc, "Number of PCs")
  cells <- as.double(ncol(values))  # Use double arithmetic for large allocation estimates.
  features <- length(genes)
  width <- min(cells, features)
  entries <- cells * features
  k <- min(width, npc)
  truncated <- entries > 5e5 && k * 3 < width && width >= 6
  solver <- if (truncated) "irlba::irlba" else "base::svd"
  extra <- if (truncated) {
    8 * (6 * (cells + features) * (k + 10) + 10 * (k + 10)^2)
  } else {
    8 * (10 * entries + 6 * width^2 + (cells + features) * k)
  }
  limit <- pl_memory_limit()
  peak <- pl_sparse_mib(values) + extra / 2^20  # Include the layer and solver workspace.
  reason <- if (cells < 2) "PCA needs at least two retained cells. Review QC." else
    if (!features) "No varying genes selected. Check counts and retained cells." else
    if (peak > limit)
      sprintf("PCA estimate %.1f MiB exceeds %.1f MiB. Request fewer features or PCs, check cutoff ties, or raise pencil.phase.max_mib if memory permits.",
              peak, limit) else
    if (truncated && !requireNamespace("irlba", quietly = TRUE))
      "This fit needs the optional irlba package. Install it locally or request fewer features for an exact small fit." else ""
  list(solver = solver, peak_mib = peak, limit_mib = limit, allowed = !nzchar(reason), reason = reason)
}

# Keep a seeded approximation local to this fit. Do not perturb the user's
# RNG stream or leave behind a new seed when there was none.
pl_truncated <- function(a, k, center, divisor, seed) {
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (!is.null(previous)) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(seed)
  # Compute one additional value to detect a tie at the retained boundary.
  withCallingHandlers(
    irlba::irlba(a, nv = k + 1L, center = center, scale = divisor, tol = 1e-8),
    warning = function(w) stop("Truncated PCA warning. Try fewer PCs or a smaller exact fit. ",
                               conditionMessage(w), call. = FALSE))
}

# Keep the existing expression interface for Explore and its workers.
pl_fit <- function(expr, genes, npc = 30L, scale = TRUE, seed = 42L) {
  pl_fit_layer(pl_input_values(expr), genes, npc, scale, seed)  # Never log residuals again.
}

# Fit the supplied genes-by-cells values as they are, including signed residuals.
pl_fit_layer <- function(values, genes, npc = 30L, scale = TRUE, seed = 42L) {
  npc <- pl_integer(npc, "Number of PCs")
  seed <- pl_integer(seed, "Seed", 0L)
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) stop("Choose whether to scale genes.")
  if (!length(genes)) stop("No varying genes selected. Check counts and retained cells.")
  pl_check_ids(genes, "selected feature IDs")
  # Fail explicitly if a requested feature is missing from the trial layer.
  if (!all(genes %in% rownames(values))) stop("Selected genes are absent from this expression layer.")
  plan <- pl_layer_plan(values, genes, npc)  # Guard the allocation before slicing the input.
  if (!plan$allowed) stop(plan$reason)
  a <- Matrix::t(values[genes, , drop = FALSE])  # Present ordered features as PCA columns.
  moments <- pl_moments(a)
  dropped <- genes[moments$sd == 0]
  if (length(dropped)) {
    genes <- genes[moments$sd > 0]
    plan <- pl_layer_plan(values, genes, npc)  # Dropping a constant can change the solver.
    if (!plan$allowed) stop(plan$reason)
    a <- a[, genes, drop = FALSE]
  }
  center <- moments$center[genes]
  sd <- moments$sd[genes]
  divisor <- if (scale) sd else stats::setNames(rep(1, length(genes)), genes)
  cap <- min(nrow(a) - 1L, ncol(a))
  k <- min(cap, npc)
  if (plan$solver == "base::svd") {
    z <- base::scale(as.matrix(a), center = center, scale = divisor)
    decomposition <- base::svd(z, nu = 0L, nv = k)
  } else {
    decomposition <- pl_truncated(a, k, center, divisor, seed)
  }
  d <- decomposition$d
  tolerance <- max(dim(a)) * .Machine$double.eps * d[1L]
  rank <- min(cap, sum(d > tolerance))
  if (!rank) stop("No nonzero PCA direction. Check whether all retained profiles are identical.")
  take <- seq_len(min(k, rank))
  v <- decomposition$v[, take, drop = FALSE]
  # A reproducible orientation for display. Within a tied subspace the basis
  # is still arbitrary. Validate distances/subspaces rather than signs.
  sign_at_max <- vapply(take, function(j) sign(v[which.max(abs(v[, j])), j]), numeric(1))
  v <- sweep(v, 2L, sign_at_max, "*")
  if (max(abs(crossprod(v) - diag(length(take)))) > 1e-8)
    stop("PCA directions failed the orthogonality check. Try fewer PCs.")
  if (plan$solver == "base::svd") {
    scores <- z %*% v
  } else {
    # Project onto the actual fitted basis. Use A V/s - mean V/s to keep
    # A sparse, rather than building a dense centered cell-by-gene matrix.
    weights <- v / divisor
    scores <- sweep(as.matrix(a %*% weights), 2L, as.numeric(center %*% weights), "-")
  }
  labels <- paste0("PC", take)
  dimnames(scores) <- list(rownames(a), labels)
  dimnames(v) <- list(genes, labels)
  variance <- colSums(scores^2) / (nrow(a) - 1L)
  total <- sum((sd / divisor)^2)
  if (any(!is.finite(variance)) || sum(variance) > total * (1 + 1e-8) ||
      max(abs(variance - d[take]^2 / (nrow(a) - 1L))) > 1e-7 * total)
    stop("PCA projection and fitted variances disagree. Try fewer PCs or a smaller exact fit.")
  pairs <- abs(diff(d)) <= 1e-8 * d[-length(d)]
  tied <- (c(FALSE, pairs) | c(pairs, FALSE))[take]
  list(scores = scores, loadings = v, center = center, sd = sd, scale = divisor,
       variance = variance, total_variance = total, genes = genes, dropped = dropped,
       solver = plan$solver, plan = plan, seed = seed, rank = rank, tolerance = tolerance,
       tied = stats::setNames(tied, labels))
}

pl_triangle <- function(expr, fit, barcode, k) {
  k <- pl_integer(k, "Retained PCs")
  if (k > ncol(fit$scores)) stop("Choose a number of PCs available in this fit.")
  values <- pl_input_values(expr)                       # Match both axes to the matrix used by PCA.
  if (length(barcode) != 1L || !barcode %in% rownames(fit$scores) || !barcode %in% colnames(values))
    stop("Choose a barcode retained in this fit.")
  value <- as.numeric(values[fit$genes, barcode])        # Center and divide this cell in fitted gene order.
  center <- fit$center[fit$genes]
  divisor <- fit$scale[fit$genes]
  z <- (value - center) / divisor
  axes <- names(fit$variance)[seq_len(k)]
  v <- fit$loadings[fit$genes, axes, drop = FALSE]
  scores <- fit$scores[barcode, axes]
  projected <- as.numeric(v %*% scores)
  residual <- z - projected
  ca2 <- sum(z^2)
  cb2 <- sum(scores^2)
  ba2 <- sum(residual^2)
  if (abs(ca2 - cb2 - ba2) > 1e-8 * max(1, ca2) ||
      max(abs(as.numeric(z %*% v) - scores)) > 1e-8 * max(1, sqrt(ca2)))
    stop("Cell projection does not match this fitted space. Check the active fit and layer.")
  list(total = ca2, kept = cb2, residual = ba2,
       terms = data.frame(gene = fit$genes, value = value, center = center,
                          scale = divisor, z = z, projected = projected, residual = residual,
                          row.names = NULL, stringsAsFactors = FALSE))
}
