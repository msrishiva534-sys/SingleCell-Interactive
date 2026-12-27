# Experimental scTerrain v0.1 (project) and v0.2 (conserve). Genes are rows, cells are columns.
# This estimates relative composition, never integer counts or absolute RNA.
# Keep global RNG state untouched. Local Park–Miller draws only randomize ties
# and permute six roles within each consecutive set of depth-ranked cells.
pl_scterrain_folds <- function(depth, seed) {
  n <- length(depth)
  n_pad <- 6 * ceiling(n / 6)
  z <- numeric(n + n_pad)
  state <- (as.double(seed) %% 2147483646) + 1
  for (j in seq_along(z)) {
    state <- (48271 * state) %% 2147483647
    z[j] <- state
  }
  slots <- seq_len(n_pad)
  in_order <- order(depth, z[seq_len(n)], method = "radix")
  groups <- (slots - 1L) %/% 6L
  perm <- order(groups, z[n + slots], method = "radix")
  answer <- integer(n)
  answer[in_order] <- ((perm[seq_len(n)] - 1L) %% 6L) + 1L
  answer
}

# Rank ties retain the input order. Zero is reserved for a missing gene.
pl_scterrain_bands <- function(values) {
  n <- length(values)
  ranked <- integer(n)
  ranked[order(values, method = "radix")] <- as.integer(floor((seq_len(n) - 1) * 8 / n)) + 1L
  ranked
}

pl_scterrain_counts <- function(counts) {
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("scTerrain needs the Matrix package.")
  if (!inherits(counts, "dgCMatrix")) {
    base_numeric <- is.matrix(counts) && is.numeric(counts) && !is.complex(counts)
    if (!base_numeric && !methods::is(counts, "dMatrix"))
      stop("Supply a numeric UMI matrix with genes in rows and cells in columns.")
    # Matrix may detect symmetric or triangular structure in a square input.
    counts <- methods::as(methods::as(counts, "CsparseMatrix"), "generalMatrix")
    if (!inherits(counts, "dgCMatrix"))
      stop("Could not convert input counts to a numeric sparse matrix.")
  }
  if (nrow(counts) < 8L) stop("scTerrain needs at least 8 measured genes.")
  if (ncol(counts) < 48L) stop("scTerrain needs at least 48 cells with two or more RNA counts.")
  methods::validObject(counts)
  # Avoid allocating a validation mask as long as the full sparse payload.
  nnz <- length(counts@x)
  if (nnz > 0L) {
    for (lo in seq.int(1, nnz, by = 500000)) {
      v <- counts@x[lo:min(nnz, lo + 499999)]
      if (any(!is.finite(v)) || any(v < 0) || any(v != floor(v)))
        stop("scTerrain needs finite, nonnegative, integer UMI counts.")
    }
  }
  counts
}

# Verify support before any callback can write a partial result. Eight distinct
# detections suffice per two-fold reference. Stop scanning a role at eight.
pl_scterrain_preflight <- function(counts, eligible, role) {
  by_role <- vector("list", 6L)
  for (id in seq_len(6L)) {
    seen <- integer()
    for (j in eligible[role == id]) {
      at <- seq.int(counts@p[j] + 1L, counts@p[j + 1L])
      seen <- unique(c(seen, counts@i[at][counts@x[at] > 0]))
      if (length(seen) >= 8L) break
    }
    by_role[[id]] <- utils::head(seen, 8L)
  }
  for (id in seq_len(6L)) {
    if (length(union(by_role[[id]], by_role[[id %% 6L + 1L]])) < 8L)
      stop("At least 8 genes must have a positive count in each two-fold reference set.")
  }
  invisible(NULL)
}

# Only the reference cells set the gene moments and gene bands. Include every
# zero when dividing by n. A reference-absent gene has no band and weight one.
pl_scterrain_reference <- function(counts, depth, index) {
  n <- length(index)
  g <- nrow(counts)
  total <- first <- second <- noise <- numeric(g)
  ptr <- counts@p
  for (j in index) {
    at <- seq.int(ptr[j] + 1L, ptr[j + 1L])
    gene <- counts@i[at] + 1L
    x <- counts@x[at]
    y <- x / depth[j]
    total[gene] <- total[gene] + x
    first[gene] <- first[gene] + y
    second[gene] <- second[gene] + y * y
    noise[gene] <- noise[gene] + y * ((1 - y) / (depth[j] - 1))
  }
  yes <- total > 0
  if (sum(yes) < 8L)
    stop("At least 8 genes must have a positive count in each two-fold reference set.")
  bands <- integer(g)
  bands[yes] <- pl_scterrain_bands(total[yes])
  m <- first / n
  ordinary_var <- pmax(0, (second - n * m * m) / (n - 1))
  raw <- ordinary_var - noise / n
  upper <- pmax(0, m * (1 - m))
  v <- pmin(upper, pmax(0, raw))
  list(m = m, v = v, h = upper - v, absent = sum(!yes), genes = bands, active = which(yes),
       fixed = which(upper == 0), negative = sum(raw < 0), flat = sum(v == 0 & upper > 0))
}

# Working arrays have genes in rows while computing each batch. There is no
# dense copy of the entire sparse input or of all fitted values.
pl_scterrain_block <- function(counts, depth, index, ref, risk = TRUE) {
  g <- nrow(counts)
  ptr <- counts@p
  d <- depth[index]
  y <- matrix(0, nrow = g, ncol = length(index))
  for (i in seq_along(index)) {
    j <- index[i]
    at <- seq.int(ptr[j] + 1L, ptr[j + 1L])
    y[counts@i[at] + 1L, i] <- counts@x[at] / d[i]
  }
  dv <- outer(ref$v, d)
  w <- dv / (dv + ref$h)
  if (length(ref$fixed)) w[ref$fixed, ] <- 1
  if (!risk) return(list(y = y, w = w))
  a <- (y - ref$m)^2
  t <- y * (1 - y) / rep.int(d - 1, rep.int(g, length(index)))
  list(w = w, a = a, e = (1 - w) * a - t)
}

pl_scterrain_chunks <- function(index, size) {
  if (!length(index)) return(list())
  if (length(index) <= size) return(list(index))
  split(index, (seq_along(index) - 1L) %/% size)
}

# Separately estimate a weight change on each depth-by-gene square. Empty
# squares, or squares in which every measured share equals the mean, stay zero.
pl_scterrain_map <- function(counts, depth, rows, index, ref, size) {
  h <- matrix(0, 8L, 8L)
  yes <- ref$active
  bands <- ref$genes[yes]
  for (i in 1:8) {
    total <- matrix(0, 8L, 2L)
    lane <- index[rows[index] == i]
    for (ix in pl_scterrain_chunks(lane, size)) {
      z <- pl_scterrain_block(counts, depth, ix, ref)
      grouped <- cbind(rowSums(z$e)[yes], rowSums(z$a)[yes])
      total <- total + rowsum(grouped, bands, reorder = TRUE)
    }
    use <- total[, 2L] > 0
    h[i, use] <- pmin(1, pmax(-1, total[use, 1L] / total[use, 2L]))
  }
  h
}

# Pair adjacent rows, then adjacent columns, updating both endpoints. Each
# square can keep only a height that it shares with a same-sign edge neighbor.
pl_scterrain_connect <- function(h) {
  strength <- function(a, b) (a * b > 0) * pmin(abs(a), abs(b))
  side <- strength(h[, 1:7], h[, 2:8])
  down <- strength(h[1:7, ], h[2:8, ])
  support <- pmax(cbind(0, side), cbind(side, 0), rbind(0, down), rbind(down, 0))
  sign(h) * support
}

# Clip the proposed change before applying alpha. A zero band has a zero step.
pl_scterrain_calibrate <- function(counts, depth, rows, index, ref, size, terrain, map) {
  maps <- list(terrain = terrain, map = map)
  numerator <- denominator <- c(terrain = 0, map = 0)
  for (i in 1:8) {
    lane <- index[rows[index] == i]
    for (ix in pl_scterrain_chunks(lane, size)) {
      z <- pl_scterrain_block(counts, depth, ix, ref)
      for (nm in names(maps)) {
        proposed <- c(0, maps[[nm]][i, ])[ref$genes + 1L]
        move <- pmax(-z$w, pmin(1 - z$w, proposed))
        numerator[nm] <- numerator[nm] + sum(move * z$e)
        denominator[nm] <- denominator[nm] + sum(move * move * z$a)
      }
    }
  }
  alpha <- c(terrain = 0, map = 0)
  good <- denominator > 0
  alpha[good] <- pmin(1, pmax(0, numerator[good] / denominator[good]))
  list(alpha = alpha[["terrain"]], alpha_map = alpha[["map"]],
       numerator = numerator, denominator = denominator)
}

# v0.2 conserves each cell's observed share total. Retain w*y and
# redistribute the removed mass B in proportion to (1-w)*m. D is the
# corresponding reference mass. D=0 defaults to the identity operator.
# Columns are cells. No gene-by-gene covariance matrix is constructed.
pl_scterrain_conserve <- function(w, y, m, d) {
  a <- 1 - w
  num <- a * m
  D <- colSums(num)
  B <- colSums(a * y)
  none <- D == 0
  den <- D
  den[none] <- 1
  repeats <- rep.int(nrow(w), ncol(w))
  u <- num / rep.int(den, repeats)
  p <- w * y + rep.int(B, repeats) * u
  diagonal <- w + a * u
  if (any(none)) {
    p[, none] <- y[, none, drop = FALSE]
    diagonal[, none] <- 1
  }
  trace <- (colSums(diagonal * y) - colSums(y * p)) / (d - 1)
  if (any(!is.finite(p)) || min(p) < 0 || max(abs(colSums(p) - 1)) > 1e-10)
    stop("scTerrain could not verify conserved gene shares.")
  list(value = p, trace = trace, discrepancy = B - D)
}

pl_scterrain_risk <- function(p, y, d, trace) {
  colSums((p - y)^2) + 2 * trace - (1 - colSums(y * y)) / (d - 1)
}

pl_scterrain_step <- function(w, map, row, genes) {
  proposed <- t(cbind(0, map)[row, genes + 1L, drop = FALSE])
  pmin(pmax(w + proposed, 0), 1)
}

# Fit alpha between two complete, mass-conserving operators. Applying the
# mean weight vector to the conservation formula would give a different fit.
pl_scterrain_calibrate_conserve <- function(counts, depth, rows, index, ref, size, terrain, map) {
  maps <- list(terrain = terrain, map = map)
  numerator <- denominator <- c(terrain = 0, map = 0)
  for (ix in pl_scterrain_chunks(index, size)) {
    z <- pl_scterrain_block(counts, depth, ix, ref, risk = FALSE)
    base <- pl_scterrain_conserve(z$w, z$y, ref$m, depth[ix])
    for (nm in names(maps)) {
      w1 <- pl_scterrain_step(z$w, maps[[nm]], rows[ix], ref$genes)
      full <- pl_scterrain_conserve(w1, z$y, ref$m, depth[ix])
      move <- full$value - base$value
      numerator[nm] <- numerator[nm] + sum(colSums((z$y - base$value) * move) - (full$trace - base$trace))
      denominator[nm] <- denominator[nm] + sum(move * move)
    }
  }
  alpha <- c(terrain = 0, map = 0)
  good <- denominator > 0
  alpha[good] <- pmin(1, pmax(0, numerator[good] / denominator[good]))
  list(alpha = alpha[["terrain"]], alpha_map = alpha[["map"]],
       numerator = numerator, denominator = denominator)
}

# Orthogonal projection on the nonnegative unit simplex, column by column.
# The active set only shrinks. Small negative offsets add mass to raw zeros.
pl_scterrain_project <- function(q) {
  offset <- numeric(ncol(q))
  for (j in seq_len(ncol(q))) {
    v <- q[, j]
    active <- v
    tau <- (sum(v) - 1) / length(v)
    while (tau > 0) {
      keep <- active[active > tau]
      if (length(keep) == length(active)) break
      if (!length(keep)) stop("No active gene in simplex projection.")
      active <- keep
      tau <- max(tau, (sum(active) - 1) / length(active))
    }
    q[, j] <- pmax(v - tau, 0)
    offset[j] <- tau
  }
  if (!all(is.finite(q)) || max(abs(colSums(q) - 1)) > 1e-10)
    stop("scTerrain could not verify the projected gene shares.")
  list(value = q, offset = offset)
}

pl_scterrain_emit <- function(counts, depth, rows, ix, j, ref, terrain, alpha, callback, mode) {
  z <- pl_scterrain_block(counts, depth, ix, ref, risk = FALSE)
  as_rows <- function(v) {
    value <- t(v)
    dimnames(value) <- list(colnames(counts)[ix], rownames(counts))
    value
  }
  details <- list()
  if (mode == "conserve") {
    d <- depth[ix]
    w1 <- pl_scterrain_step(z$w, terrain, rows[ix], ref$genes)
    base <- pl_scterrain_conserve(z$w, z$y, ref$m, d)
    full <- pl_scterrain_conserve(w1, z$y, ref$m, d)
    blend <- function(a, b) (1 - alpha) * a + alpha * b
    weight <- blend(z$w, w1)
    p0 <- base$value
    p <- blend(p0, full$value)
    offset0 <- base$discrepancy
    offset <- blend(offset0, full$discrepancy)
    details <- list(weight1 = as_rows(w1),
                    risk0 = pl_scterrain_risk(p0, z$y, d, base$trace),
                    risk = pl_scterrain_risk(p, z$y, d, blend(base$trace, full$trace)))
    if (any(!is.finite(c(details$risk, details$risk0))))
      stop("scTerrain could not verify estimated share risk.")
  } else {
    shift <- t(cbind(0, terrain)[rows[ix], ref$genes + 1L, drop = FALSE])
    weight <- z$w + alpha * pmax(-z$w, pmin(1 - z$w, shift))
    base <- pl_scterrain_project(z$w * z$y + (1 - z$w) * ref$m)
    final <- pl_scterrain_project(weight * z$y + (1 - weight) * ref$m)
    p0 <- base$value
    p <- final$value
    offset0 <- base$offset
    offset <- final$offset
  }
  if (min(weight) < 0 || max(weight) > 1) stop("scTerrain fitted an invalid weight.")
  callback(c(list(index = ix, fold = j, share = as_rows(z$y), mode = mode, alpha = alpha,
                  ordinary = as_rows(p0), terrain = as_rows(p),
                  weight0 = as_rows(z$w), weight = as_rows(weight),
                  adjustment = as_rows(weight - z$w), delta = as_rows(p - p0),
                  offset0 = offset0, offset = offset, mean = ref$m), details))
  invisible(NULL)
}

# counts is a genes-by-cells numeric matrix or dgCMatrix. Supplied folds must
# label the original columns 1..6. Cells below depth two are never inferred.
# callback(block) receives the following fields. All matrices have one row
# per emitted cell and one column per original gene. No block is retained.
#   index             Original, one-based cell column positions in counts
#   fold, mode, alpha Held role, calculation and fitted map strength
#   mean              Reference gene shares, one vector in input gene order
#   share             Observed RNA fractions (UMIs divided by cell total)
#   ordinary, terrain Gene-only and connected fitted fractions
#   weight0, weight   Direct coefficients on observed shares, baseline and fit
#   adjustment        weight minus weight0, before redistribution or projection
#   delta             terrain minus ordinary, the actual fitted share change
#   offset0, offset   Per-cell correction summaries for baseline and fit
# In "project", subtract the common offset from all genes and floor at zero.
# In "conserve", offsets measure removed mass minus reference mass (B-D).
# They are not additive shifts. This mode also supplies three fields.
#   weight1           Matrix of coefficients for the full connected map step
#   risk0, risk       Estimated per-cell squared share errors before any log
# The conserved fit mixes two complete estimates at alpha. The displayed
# weight is the same blend of direct coefficients. To reconstruct the output
# use weight0 and weight1 separately with share and mean, then blend results.
# progress(fold, 6L) runs after each completed rotation. Without a callback
# no dense predictions are materialized. All summary indices are one-based.
pl_scterrain_fit <- function(counts, seed = 20261226L, folds = NULL, callback = NULL,
                             block_size = 16L, progress = NULL,
                             mode = c("project", "conserve")) {
  mode <- match.arg(mode)
  calibrate <- if (mode == "conserve") pl_scterrain_calibrate_conserve else pl_scterrain_calibrate
  whole <- function(x, low) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x == floor(x) && x >= low && x <= .Machine$integer.max
  if (!whole(seed, 0)) stop("Choose a nonnegative integer seed.")
  if (!whole(block_size, 1)) stop("Choose a positive integer block size.")
  if (!is.null(callback) && !is.function(callback)) stop("callback must be a function.")
  if (!is.null(progress) && !is.function(progress)) stop("progress must be a function.")
  counts <- pl_scterrain_counts(counts)
  depth <- as.numeric(Matrix::colSums(counts))
  if (any(!is.finite(depth)) || any(depth > 2^53))
    stop("RNA depth exceeds exact integer precision.")
  eligible <- which(depth >= 2)
  excluded <- which(depth < 2)
  n <- length(eligible)
  if (n < 48L) stop("scTerrain needs at least 48 cells with two or more RNA counts.")
  rows <- rep.int(NA_integer_, length(depth))
  rows[eligible] <- pl_scterrain_bands(depth[eligible])
  supplied <- !is.null(folds)
  if (supplied) {
    if (!is.numeric(folds) || length(folds) != length(depth) ||
        !is.null(dim(folds)) || !setequal(folds[eligible], 1:6))
      stop("Supply one fold per original cell and use all six labels 1 through 6.")
    role <- as.integer(folds[eligible])
  } else role <- pl_scterrain_folds(depth[eligible], seed)
  folds <- rep.int(NA_integer_, length(depth))
  folds[eligible] <- role
  pl_scterrain_preflight(counts, eligible, role)
  # Stay bounded even when a caller requests very large batches. The sparse
  # input remains in column-compressed form throughout all six rotations.
  size <- as.integer(min(block_size, max(1, floor(250000 / nrow(counts)))))
  plan <- vector("list", 6L)
  for (j in 1:6) {
    position <- (role - j) %% 6L
    test <- eligible[position == 0L]
    reference <- eligible[position %in% 1:2]
    first <- eligible[position == 3L]
    second <- eligible[position == 4L]
    calibration <- eligible[position == 5L]
    ref <- pl_scterrain_reference(counts, depth, reference)
    a <- pl_scterrain_map(counts, depth, rows, first, ref, size)
    b <- pl_scterrain_map(counts, depth, rows, second, ref, size)
    common <- sign(a) * (a * b > 0) * pmin(abs(a), abs(b))
    terrain <- pl_scterrain_connect(common)
    strength <- calibrate(counts, depth, rows, calibration, ref, size, terrain, common)
    plan[[j]] <- c(list(fold = j, cells1 = a, cells2 = b, map = common, terrain = terrain,
                        genes = ref$genes, absent = ref$absent, negative = ref$negative,
                        flat = ref$flat, sizes = c(test = length(test), reference = length(reference),
                          cells1 = length(first), cells2 = length(second), calibration = length(calibration))),
                   strength)
    if (!is.null(callback)) {
      for (ix in pl_scterrain_chunks(test, size))
        pl_scterrain_emit(counts, depth, rows, ix, j, ref, terrain, strength$alpha, callback, mode)
    }
    if (!is.null(progress)) progress(j, 6L)
  }
  settings <- list(mode = mode, available_modes = c("project", "conserve"),
                   folds = 6L, depth_groups = 8L, gene_groups = 8L,
                   min_depth = 2L, min_cells = 48L, min_reference_genes = 8L,
                   fold_assignment = if (supplied) "supplied" else "depth-balanced Park-Miller",
                   seed = if (supplied) NA_integer_ else as.integer(seed),
                   ties = "input order for rank groups", block_size = size,
                   correction = if (mode == "conserve") "mass redistribution" else "simplex projection",
                   scale = "relative RNA composition")
  list(folds = folds, depth = depth, rows = rows, plan = plan, eligible = eligible,
       excluded = excluded, supplied_folds = supplied, seed = as.integer(seed), block_size = size,
       n = n, genes = nrow(counts), mode = mode, settings = settings,
       version = if (mode == "conserve") "scTerrain 0.2 experimental" else "scTerrain 0.1 experimental")
}
