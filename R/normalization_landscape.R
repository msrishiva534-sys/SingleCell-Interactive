# Inspect the retained observed count matrix before fitting a PCA. No changes to the run.
# Counts outside the display always contribute to depth and to the pooled total.
pl_landscape_methods <- c("Log1k", "Log10k", "Log100k", "FT", "Pearson10", "Pearson100")

pl_landscape_reference <- function(depth, p, N) {
  # Expected sample variance of X - depth*p under random assignment with both margins fixed.
  # The second term includes the covariance between different cells in the same draw.
  (N / (N - 1)) * p * (1 - p) * (mean(depth) - stats::var(depth) / N)
}

pl_landscape_scale <- function(q, name, target = NULL) {
  switch(name, Median = log1p(target * q), Log1k = log1p(1e3 * q), Log10k = log1p(1e4 * q),
         Log100k = log1p(1e5 * q), FT = pl_freeman_tukey(1e4 * q),
         stop("Unknown height scale."))
}

# Conditional on x molecules among d, draw exactly floor(d/2) without replacement.
# Sum f(H) and f(H)^2 together. Work on a bounded number of support points at once.
pl_landscape_draw <- function(x, d, transform) {
  m <- floor(d / 2)
  lo <- pmax(0, m + x - d)
  hi <- pmin(x, m)
  # For very long supports, intersect with a Hoeffding bound. We can treat the x
  # marked molecules (or their complement) as the sample. Omitted mass <= 2 exp(-42).
  center <- m * (x / d)
  radius <- sqrt(21 * pmin(x, d - x, m, d - m))
  lo <- pmax(lo, floor(center - radius))
  hi <- pmin(hi, ceiling(center + radius))
  width <- as.integer(hi - lo + 1)
  if (any(width < 1L)) stop("Invalid sampling support.")
  batches <- split(seq_along(x), floor(cumsum(as.double(width)) / 60000))
  first <- second <- numeric(length(x))
  for (j in batches) {
    id <- rep.int(j, width[j])
    h <- lo[id] + sequence(width[j]) - 1
    w <- stats::dhyper(h, x[id], d[id] - x[id], m[id])
    y <- transform(h, id, m[id])
    s <- rowsum(cbind(w, w*y, w*y*y), id, reorder = FALSE)
    if (any(!is.finite(s)) || any(abs(s[,1] - 1) > 1e-7))
      stop("Could not verify the molecule sampling probabilities.")
    first[j] <- s[,2] / s[,1]
    second[j] <- s[,3] / s[,1]
  }
  list(first = first, second = second)
}

# Each repeated (count, depth) pair has exactly the same log or square-root moments.
pl_landscape_pairs <- function(x, d) {
  pos <- which(x > 0)
  counts <- x[pos]
  depth <- d[(pos - 1L) %% length(d) + 1L]
  key <- counts + (max(counts) + 1) * match(depth, unique(depth))
  keep <- !duplicated(key)
  list(pos = pos, x = counts[keep], d = depth[keep], index = match(key, key[keep]))
}

pl_landscape_positive <- function(x, pairs, name, target = NULL) {
  f <- function(q) pl_landscape_scale(q, name, target)
  before <- after <- square <- matrix(0, nrow(x), ncol(x))
  before[pairs$pos] <- f(pairs$x / pairs$d)[pairs$index]
  # A single molecule either survives or disappears.
  m <- floor(pairs$d / 2)
  v <- f(1 / m)
  a <- v * (m / pairs$d)
  b <- a * v
  more <- which(pairs$x > 1)
  if (length(more)) {
    result <- pl_landscape_draw(pairs$x[more], pairs$d[more], function(h, id, m) f(h / m))
    a[more] <- result$first
    b[more] <- result$second
  }
  after[pairs$pos] <- a[pairs$index]
  square[pairs$pos] <- b[pairs$index]
  list(before = before, after = after, square = square)
}

# Holding the observed pooled gene fractions fixed makes the unclipped residual affine
# in H. Integrate the finite distribution only if part of its support could be clipped.
pl_landscape_pearson <- function(x, d, p, theta, technical, explain = FALSE) {
  m <- floor(d / 2)
  clip <- sqrt(length(d))
  bound <- function(v) pmin(pmax(v, -clip), clip)
  # Match the analytic normalization exactly. For a share such as 1/49,
  # multiplying back by 49 can otherwise give a spurious nonzero residual.
  mu <- t(pl_shared_mean(t(x), d, p))
  unbounded <- (x - mu) / sqrt(mu + mu^2 / theta)
  before <- bound(unbounded)
  clipped <- if (explain) abs(unbounded) > clip
  if (!technical) return(list(before = before, clipped = clipped))
  mu <- outer(m, p)
  den <- sqrt(mu + mu^2 / theta)
  q <- x / d
  after <- bound((m*q - mu) / den)
  square <- after^2 + m * q * (1-q) * ((d-m)/(d-1)) / den^2
  cross <- which(x > 0 & (pmin(x, m) > mu + clip*den | pmax(x + m - d, 0) < mu - clip*den))
  if (length(cross)) {
    center <- mu[cross]
    scale <- den[cross]
    depth <- d[(cross - 1L) %% length(d) + 1L]
    result <- pl_landscape_draw(x[cross], depth, function(h, id, m)
      bound((h - center[id]) / scale[id]))
    after[cross] <- result$first
    square[cross] <- result$second
  }
  list(before = before, after = after, square = square, clipped = clipped)
}

# The between-treatment fraction is gap^2 / [2*(variance0+variance1) + gap^2].
# Splitting one factor of gap over cells gives an additive, signed map of that score.
pl_landscape_effect <- function(moments) {
  a <- colMeans(moments$before)
  b <- colMeans(moments$after)
  v0 <- pmax(0, colMeans(moments$before^2) - a^2)
  v1 <- pmax(0, colMeans(moments$square) - b^2)
  den <- 2 * (v0 + v1) + (a - b)^2
  weight <- ifelse(den > 1e-20, (a - b) / den, 0)
  list(gene = (a - b) * weight, weight = weight, change = moments$before - moments$after)
}

# In this second experiment every cell is thinned independently. The expected
# sample variance equals the sample variance of the conditional means plus the
# average conditional variance. The first term can still contain technical noise.
pl_landscape_spread <- function(before, after, added) {
  sample_sum <- function(x) {
    delta <- x - rep(colMeans(x), each = nrow(x))
    sum(delta^2) / (nrow(x) - 1)
  }
  c(initial = sample_sum(before), centers = sample_sum(after),
    added = sum(pmax(0, added)) / nrow(before))
}

# Return file or increasing-rank groups. File position breaks ties reproducibly.
pl_landscape_groups <- function(values, b, ranked) {
  pos <- seq_along(values)
  index <- if (ranked) order(values, pos) else pos
  group <- integer(length(pos))
  group[index] <- as.integer(((pos - 1) * b) %/% length(pos)) + 1L
  group
}

pl_landscape_check <- function(run, demo) {
  s <- run$settings
  if (identical(s$artifact$layer, "corrected") || isTRUE(s$amy_applied) || identical(s$correction, "yes"))
    stop("Return to observed counts before comparing these formulas. Corrected estimates use another model.")
  if (identical(s$units, "other")) stop("Use observed UMI counts for this calculation.")
  if (demo) return("The classroom illustrates shapes with invented counts. Try the 1,000-cell blood example for the molecule test.")
  if (!identical(s$units, "umi") || !identical(s$correction, "no") ||
      !isTRUE(s$input_mode %in% c("filtered", "raw")))
    return(paste("The molecule test needs confirmed UMI units, called cells and no prior ambient correction.",
                 "Check the source before changing the import answers. The 1,000-cell blood example has this information."))
  NULL
}

# Restrict the calculation before any dense expansion. The current job uses at most
# cap cells. R's random stream is restored, and the original file order is preserved.
pl_landscape_sample <- function(x, cap, seed) {
  cap <- min(1536L, pl_integer(cap, "Maximum cells", 4L))
  pl_check_ids(rownames(x), "gene IDs")
  pl_check_ids(colnames(x), "barcode IDs")
  if ((256 * nrow(x) + 64 * ncol(x)) / 2^20 + 64 > pl_memory_limit())
    stop("The map exceeds the memory budget. Use a smaller count panel.")
  totals <- as.numeric(Matrix::colSums(x))
  if (any(!is.finite(totals)) || any(totals <= 0)) stop("Every retained barcode needs a positive total.")
  eligible <- which(totals >= 2)
  if (length(eligible) < 4L) stop("Keep at least four barcodes with two or more counts.")
  # Bound even the densest possible sample, then draw uniformly. Stopping when
  # a random running total hit a limit could favor less expensive cells.
  budget <- (pl_memory_limit() - 96) * 2^20 - 512*nrow(x) - 64*ncol(x)
  size <- if (inherits(x, "dgCMatrix")) diff(x@p)[eligible] else rep(nrow(x), length(eligible))
  worst <- head(sort(size, decreasing = TRUE), cap)
  cap <- sum(64 * cumsum(as.double(worst)) <= budget)
  if (cap < 4L) stop("This map exceeds the memory budget. Use a smaller set of cells or genes.")
  use <- if (length(eligible) > cap)
    sort(pl_with_seed(seed, eligible[sample.int(length(eligible), cap)])) else eligible
  y <- x[,use,drop=FALSE]
  vals <- if (inherits(y, "dgCMatrix")) y@x else as.numeric(y)
  if (any(!is.finite(vals)) || any(vals < 0) || any(vals != floor(vals)))
    stop("Use nonnegative whole UMI counts.")
  if (any(totals[use] > .Machine$integer.max)) stop("Check the unusually large barcode totals before sampling.")
  if (inherits(y, "dgCMatrix") && any(vals == 0)) y <- Matrix::drop0(y)
  detected <- if (inherits(y, "dgCMatrix")) tabulate(y@i + 1L, nbins = nrow(y)) else rowSums(y > 0)
  list(x = y, use = use, eligible = length(eligible), depth = totals[use], detected = detected)
}


pl_landscape_prepare <- function(run, active = NULL, demo = FALSE, cap = 1536L, seed = 20261226L,
                                 terrain = FALSE, guide = NULL, keep_index = FALSE) {
  reason <- pl_landscape_check(run, demo)
  input <- run$branch
  if (!identical(unname(run$retained), colnames(input))) stop("The retained barcode order changed. Review QC.")
  sample <- pl_landscape_sample(input, cap, seed)
  d <- sample$depth
  N <- sum(d)
  n <- length(d)
  totals <- as.numeric(Matrix::rowSums(sample$x))
  # Keep tiny classroom matrices usable for describing shapes only.
  threshold <- if (n >= 5L && sum(sample$detected >= 5L) >= 2L) 5L else 1L
  if (threshold == 1L) reason <- "Too few genes occur in five or more cells. Only the observed shapes are shown."
  ids <- which(sample$detected >= threshold)
  instructions <- NULL
  if (!is.null(guide)) {
    if (terrain || !is.null(active)) stop("Use the observed count layer for the comparison.")
    if (!is.null(reason)) stop("The guide needs confirmed UMI counts in called cells. ", reason)
    spec <- pl_terrain_guide_design(guide,run,sample,ids)
    ids <- spec$ids
    instructions <- spec$opt
  }
  fitted <- NULL
  terms <- NULL
  signed <- FALSE
  if (!is.null(active)) {
    if (!identical(active$expr$counts, input)) stop("The count matrix for the active fit changed.")
    fitted <- pl_input_values(active$expr)
    if (!identical(colnames(fitted), colnames(input))) stop("The active fit has different barcode IDs or order.")
    pl_check_ids(rownames(fitted), "fitted gene IDs")
    if (!all(rownames(fitted) %in% rownames(input))) stop("The active fit has different gene IDs.")
    ids <- ids[rownames(input)[ids] %in% rownames(fitted)]
    signed <- active$expr$method %in% c("pearson", "sct")
    if (!inherits(fitted, "dgCMatrix") &&
        (112 + 24 * as.double(length(ids)) * n / 2^20 + pl_sparse_mib(sample$x)) > pl_memory_limit())
      stop("The fitted surface exceeds the memory budget. Inspect the observed counts instead.")
    fitted <- fitted[rownames(input)[ids], sample$use, drop = FALSE]
    # Keep only matched numeric parameters for explaining a saved value. The
    # selected cell's depth is unchanged by sampling. Model parameters and
    # clipping always come from the full fit, never from the display sample.
    info <- active$normalization$info
    if (identical(active$expr$method, "scran") && !is.null(info$scran$factors)) {
      sf <- info$scran$factors
      if (!identical(names(sf),colnames(input)) || any(!is.finite(sf) | sf <= 0))
        stop("The saved scran factors do not match these cells.")
      terms <- list(factor=unname(sf[sample$use]))
    }
    if (identical(active$expr$method, "sct") && !is.null(info$model_pars_fit)) {
      co <- info$model_pars_fit
      if (!all(rownames(fitted) %in% rownames(co)) ||
          !all(c("(Intercept)","log_umi","theta") %in% colnames(co)))
        stop("The saved SCTransform parameters do not match these genes.")
      co <- co[rownames(fitted),,drop=FALSE]
      terms <- list(gene=list(intercept=unname(co[,"(Intercept)"]), slope=unname(co[,"log_umi"]),
        inverseTheta=unname(1 / co[,"theta"])),
        fit=list(floor=unname(info$set_min_var), medianFloor=identical(info$min_variance,"umi_median"),
                 limits=unname(info$clip)))
    }
    if (identical(active$expr$method, "pearson") && length(info$theta) && length(info$clip)) {
      # Formula stencils use the sampled cells. A saved analytic layer used the
      # original retained cells, including any omitted by the display cap.
      terms <- list(gene=list(geneTotal=as.numeric(Matrix::rowSums(input))[ids]),
        fit=list(fullTotal=sum(input), limits=c(-info$clip,info$clip)))
    }
    dimnames(fitted) <- NULL
  }
  G <- length(ids)
  if (G < 2L) stop("At least two measured genes are needed for a surface.")
  if (terrain) {
    if (!is.null(active)) stop("Use the observed counts to fit scTerrain.")
    if (!is.null(reason)) stop("scTerrain needs verified UMI counts in called cells. ", reason)
    if (n < 48L || nrow(input) < 8L)
      stop("Use at least 48 cells with two or more counts and eight measured genes for scTerrain.")
    if (pl_sparse_mib(sample$x) + 96 + 256 * nrow(input) / 2^20 > pl_memory_limit())
      stop("The fitted preview exceeds the memory budget. Try a smaller count panel.")
  }
  # Fitted stencils need the complete library. The other formulas use the original totals.
  refit <- isTRUE(instructions$sct)
  x <- if (terrain || refit) sample$x else sample$x[ids,,drop = FALSE]
  dimnames(x) <- NULL
  panel <- list(x = x, d = d, totals = totals[ids], fitted = fitted, terms = terms, display = if (terrain) ids,
       guide = instructions, sct_ids = if (refit) ids,
       info = list(n = n, genes = G, total = N, eligible = sample$eligible, seed = seed,
                   retained = ncol(input), measured = nrow(input), threshold = threshold,
                   signed = signed, technical = is.null(reason), reason = reason,
                   active = if (!is.null(active)) active$expr$method,
                   target = active$expr$target, theta = active$normalization$info$theta))
  # Numeric permutations stay in the Shiny session. Never serialize these
  # pointers, source IDs or the imported matrix into a map or worker payload.
  if (isTRUE(keep_index) && !terrain && is.null(guide)) {
    panel$index <- list(cells=as.integer(sample$use), genes=as.integer(ids),
                        cell_order=order(d,seq_along(d)), gene_order=order(totals[ids],seq_along(ids)))
  }
  panel
}

pl_landscape <- function(run, active = NULL, demo = FALSE, cap = 1536L, seed = 20261226L,
                         terrain = FALSE) {
  pl_landscape_compute(pl_landscape_prepare(run, active, demo, cap, seed, terrain))
}

# The preview is learned from all measured genes of the sampled cells. Keep
# one short prediction block and reduce it immediately onto the four grids.
# Neither a barcode, a gene ID nor a per-cell prediction goes to the browser.
pl_landscape_terrain <- function(panel, maps, keys, rows, cols, b) {
  ids <- panel$display
  d <- panel$d
  n <- length(d)
  done <- logical(n)
  mass <- numeric(n)
  sums <- c("GeneFit", "Terrain", "TerrainLog", "geneShare", "fitShare",
            "weight0", "weight", "weightChanged", "movement", "geneMovement", "mapMovement", "givenZero", "geneZero")
  accumulate <- function(block) {
    ix <- block$index
    if (any(done[ix]) || anyDuplicated(ix)) stop("A cell was counted twice in the fitted preview.")
    done[ix] <<- TRUE
    mass[ix] <<- rowSums(block$terrain * (block$share == 0))
    # Rows in a batch may belong to just one of the displayed cell groups.
    # Reduce once per gene grouping and keep the original grid position.
    add <- function(label, mat) {
      for (j in 1:2) {
        by_col <- t(rowsum(t(mat), cols[[j]]))
        for (i in 1:2) {
          z <- maps[[keys[i,j]]]
          group <- rows[[i]][ix]
          where <- unique(group)
          v <- z[[label]]
          if (is.null(v)) v <- matrix(0, b, b)
          v[where,] <- v[where,,drop=FALSE] + rowsum(by_col, group, reorder = FALSE)
          z[[label]] <- v
        }
      }
    }
    y <- block$share[,ids,drop=FALSE]
    base <- block$ordinary[,ids,drop=FALSE]
    fit <- block$terrain[,ids,drop=FALSE]
    add("GeneFit", d[ix] * base)
    add("Terrain", d[ix] * fit)
    add("TerrainLog", log1p(10000 * fit))
    add("geneShare", base)
    add("fitShare", fit)
    add("weight0", block$weight0[,ids,drop=FALSE])
    add("weight", block$weight[,ids,drop=FALSE])
    add("weightChanged", 1 * (abs(block$adjustment[,ids,drop=FALSE]) > 1e-12))
    add("movement", d[ix] * abs(fit - y))
    add("geneMovement", d[ix] * abs(base - y))
    add("mapMovement", d[ix] * abs(fit - base))
    add("givenZero", d[ix] * fit * (y == 0))
    add("geneZero", d[ix] * base * (y == 0))
    invisible(NULL)
  }
  result <- pl_scterrain_fit(panel$x, seed = panel$info$seed, callback = accumulate, mode = "conserve")
  # Check all rotations, all original UMI totals, and conservation before
  # restricting plotted estimates to genes with the display support threshold.
  if (!all(done) || !identical(result$depth, as.numeric(d)) || any(mass < 0 | mass > 1 + 1e-10))
    stop("Could not verify the fitted shares against the original counts.")
  for (name in sums) {
    check <- vapply(maps, function(z) sum(z[[name]]), numeric(1))
    if (any(!is.finite(check)) || max(abs(check - check[1])) > 1e-9 * (1 + abs(check[1])))
      stop("Changing display order changed the total fitted values.")
  }
  list(version = result$version, alpha = vapply(result$plan, function(p) p$alpha, numeric(1)),
       zeroMass = mean(mass), folds = length(result$plan))
}


pl_landscape_compute <- function(panel) {
  d <- panel$d
  N <- sum(d)
  n <- length(d)
  G <- panel$info$genes
  custom <- !is.null(panel$display)
  technical <- panel$info$technical
  totals <- panel$totals
  fitted <- panel$fitted
  b <- min(8L, G, max(2L, n %/% 4L))
  rows <- lapply(c(FALSE, TRUE), function(sort) pl_landscape_groups(d, b, sort))
  cols <- lapply(c(FALSE, TRUE), function(sort) pl_landscape_groups(totals, b, sort))
  keys <- matrix(c("file", "cells", "genes", "both"), 2L)
  guided <- !is.null(panel$guide)
  if (!is.null(panel$sct_ids)) {
    fitted <- pl_terrain_guide_sct(panel$x,panel$sct_ids)
    panel$x <- panel$x[panel$sct_ids,,drop=FALSE]
    panel$info$active <- "sct"
    panel$info$signed <- TRUE
  }
  methods <- c(pl_landscape_methods, if (guided) "Median")
  if (guided) {
    effects <- matrix(0,G,length(methods),dimnames=list(NULL,methods))
    scores <- NULL
    if (panel$guide$goal=="assay") {
      candidates <- c(methods,if (!is.null(fitted)) "Active")
      scores <- matrix(0,G,length(candidates),dimnames=list(NULL,candidates))
    }
  }
  # The ordinary viewer and Advisor show the arithmetic for a block. Keep an
  # anonymous illustration using the smallest cell total already reported for
  # each band. Read one column at a time, never the full dense matrix.
  explain <- !custom && !guided
  saved <- explain && !is.null(fitted)
  signed_methods <- methods[startsWith(methods,"Pearson")]
  signed_layers <- c(signed_methods, if (saved && panel$info$signed) "Active")
  if (explain) {
    # Display positions only. Ties keep the file order, as in pl_landscape_groups.
    cell_pos <- list(seq_len(n),rank(d,ties.method="first"))
    gene_order <- list(seq_len(G),order(totals,seq_len(G)))
  }
  # Save summaries for all four orders. The example carries positions without identifiers.
  maps <- lapply(as.vector(keys), function(key) new.env(parent = emptyenv()))
  names(maps) <- as.vector(keys)
  exposure <- function(v, group) unname(lapply(split(v, group), range))
  for (i in 1:2) for (j in 1:2) {
    z <- maps[[keys[i,j]]]
    z$cellCount <- tabulate(rows[[i]], b)
    z$geneCount <- tabulate(cols[[j]], b)
    z$depth <- exposure(d, rows[[i]])
    z$totals <- exposure(totals, cols[[j]])
    if (explain) {
      z$example <- z$genePosition <- z$geneTotal <- matrix(0, b, b)
      z$cellPosition <- integer(b)
      selected <- integer(b)
      gene_pos <- split(seq_len(G),cols[[j]][gene_order[[j]]])
      for (r in seq_len(b)) {
        first <- which(rows[[i]] == r & d == z$depth[[r]][1L])[1L]
        z$cellPosition[r] <- cell_pos[[i]][first]
        selected[r] <- first
        column <- as.numeric(panel$x[,first])[gene_order[[j]]]
        for (g in seq_len(b)) {
          values <- column[gene_pos[[g]]]
          # Prefer a one-count example. For other blocks use the first maximum.
          pick <- match(1,values,nomatch=which.max(values))
          z$example[r,g] <- values[pick]
          z$genePosition[r,g] <- gene_pos[[g]][pick]
          z$geneTotal[r,g] <- totals[gene_order[[j]][z$genePosition[r,g]]]
        }
      }
      if (saved) {
        # One anonymous fitted entry per block, at exactly the illustrated raw position.
        ci <- rep(selected,each=b)
        gi <- gene_order[[j]][as.numeric(t(z$genePosition))]
        z$saved <- c(list(value=as.numeric(fitted[cbind(gi,ci)]),
                          factor=panel$terms$factor[ci]),
                     lapply(panel$terms$gene, function(v) v[gi]), panel$terms$fit)
      }
    }
  }
  if (custom) {
    panel$info$terrain <- pl_landscape_terrain(panel, maps, keys, rows, cols, b)
    panel$x <- panel$x[panel$display,,drop=FALSE]
  }
  risk <- stats::setNames(numeric(length(methods)), methods)
  if (technical) {
    spread <- stats::setNames(lapply(c("Equal", methods), function(k) numeric(3)), c("Equal", methods))
    m <- floor(d / 2)
  }
  median_target <- if (guided) stats::median(d)
  choose_block <- max(1L, floor(90000 / n))
  # Column slicing a transposed sparse matrix only touches the requested genes.
  by_gene <- Matrix::t(panel$x)
  for (start in seq.int(1L, G, by = choose_block)) {
    k <- start:min(G, start + choose_block - 1L)
    x <- unname(as.matrix(by_gene[,k,drop=FALSE]))
    p <- totals[k] / N
    # Add cell-group by gene values to their display blocks. Groups can span chunks.
    add <- function(name, values, i) {
      for (j in 1:2) {
        z <- maps[[keys[i,j]]]
        band <- cols[[j]][k]
        present <- unique(band)
        v <- z[[name]]
        if (is.null(v)) v <- matrix(0, b, b)
        v[,present] <- v[,present,drop=FALSE] + t(rowsum(t(values), band, reorder=FALSE))
        z[[name]] <- v
      }
    }
    group_sum <- function(name, mat) {
      for (i in 1:2) add(name, rowsum(mat, rows[[i]]), i)
    }
    group_sum("raw", x)
    single <- x == 1
    group_sum("single", 1.0 * single)
    group_sum("detected", 1.0 * (x > 0))
    share <- x / d
    group_sum("Equal", share)
    if (explain) group_sum("oneEqual", share * single)
    if (technical) {
      added <- share * (1-share) * ((d-m)/(m*(d-1)))
      spread$Equal <- spread$Equal + pl_landscape_spread(share, share, added) / G
    }
    # First compute the variance for each gene over the cells in its own depth band.
    for (i in 1:2) {
      variance <- deviation <- reference <- matrix(0, b, length(k))
      for (r in seq_len(b)) {
        take <- which(rows[[i]] == r)
        block <- x[take,,drop=FALSE]
        v <- function(mat) colSums((mat - rep(colMeans(mat), each = length(take)))^2) / (length(take)-1L)
        variance[r,] <- v(block)
        deviation[r,] <- v(block - outer(d[take], p))
        reference[r,] <- pl_landscape_reference(d[take], p, N)
      }
      add("variance", variance, i)
      add("deviation", deviation, i)
      add("reference", reference, i)
    }
    if (!is.null(fitted)) {
      values <- as.matrix(fitted[k,,drop=FALSE])
      if (any(!is.finite(values))) stop("The fitted layer contains invalid values.")
      layer <- t(values)
      group_sum("Active", layer)
      if (saved) {
        group_sum("oneActive", layer * single)
        if (panel$info$signed) {
          group_sum("zeroActive", layer * (x == 0))
          group_sum("positiveActive", pmax(layer,0))
          group_sum("negativeActive", pmin(layer,0))
          group_sum("aboveActive", 1.0 * (layer > 0))
          group_sum("belowActive", 1.0 * (layer < 0))
        }
      }
      if (guided && !is.null(scores)) scores[k,"Active"] <- pl_terrain_guide_association(t(values),panel$guide)
    }
    if (technical) pairs <- pl_landscape_pairs(x, d)
    for (name in methods) {
      moments <- if (startsWith(name, "Pearson")) {
        pl_landscape_pearson(x, d, p, if (name == "Pearson10") 10 else 100, technical, explain)
      } else if (technical) pl_landscape_positive(x, pairs, name, median_target)
      else list(before = pl_landscape_scale(x / d, name))
      group_sum(name, moments$before)
      if (explain) {
        group_sum(paste0("one",name), moments$before * single)
        if (name %in% signed_methods) {
          # Use the same clipped values as the surface. Keep both signs so
          # cancellation stays visible even when the mean is almost zero.
          residual <- moments$before
          group_sum(paste0("zero",name), residual * (x == 0))
          group_sum(paste0("positive",name), pmax(residual,0))
          group_sum(paste0("negative",name), pmin(residual,0))
          group_sum(paste0("clipped",name), moments$clipped * 1.0)
          # Both the spread and clipping preserve the sign at either theta.
          if (name == signed_methods[1L]) {
            group_sum("above", 1.0 * (residual > 0))
            group_sum("below", 1.0 * (residual < 0))
          }
        }
      }
      if (technical) {
        effect <- pl_landscape_effect(moments)
        if (guided) {
          effects[k,name] <- 100*effect$gene
          if (!is.null(scores)) scores[k,name] <- pl_terrain_guide_association(moments$before,panel$guide)
        }
        spread[[name]] <- spread[[name]] + pl_landscape_spread(
          moments$before, moments$after, moments$square - moments$after^2) / G
        risk[name] <- risk[name] + 100 * sum(effect$gene) / G
        for (i in 1:2) {
          change <- rowsum(effect$change, rows[[i]])
          add(paste0("loss", name), change, i)
          part <- sweep(change, 2L, effect$weight, "*") * (100 / (n*G))
          add(paste0("part", name), part, i)
        }
      }
    }
  }

  output <- lapply(maps, function(z) {
    # Row-major block IDs run across gene totals first, then down cell depth.
    flat <- function(mat) as.numeric(t(mat))
    area <- outer(z$cellCount, z$geneCount)
    mean_by_gene <- function(mat) flat(sweep(mat, 2L, z$geneCount, "/"))
    layers <- function(names, prefix = "", divisor = area)
      stats::setNames(lapply(names, function(key) flat(z[[paste0(prefix, key)]] / divisor)), names)
    parts <- if (technical) layers(methods, "part", 1)
    if (technical && any(abs(vapply(parts, sum, numeric(1)) - risk) > 1e-8))
      stop("Block contributions do not reproduce the overall sensitivity.")
    list(cells = z$cellCount, genes = z$geneCount, depth = z$depth, totals = z$totals,
         # Use the unrounded sums and a single example count per block.
         # The small example is separate from the calculation over all cells.
         saved = if (saved) z$saved,
         sums = if (explain) layers(c("raw", "Equal", methods, if (saved) "Active"), divisor = 1),
         onesSum = if (explain) layers(c("Equal",methods,if (saved) "Active"), "one", divisor = 1),
         zerosSum = if (explain) layers(signed_layers, "zero", divisor = 1),
         positiveSum = if (explain) layers(signed_layers, "positive", divisor = 1),
         negativeSum = if (explain) layers(signed_layers, "negative", divisor = 1),
         aboveActive = if (saved && panel$info$signed) flat(z$aboveActive),
         belowActive = if (saved && panel$info$signed) flat(z$belowActive),
         clipped = if (explain) layers(signed_methods, "clipped", divisor = 1),
         above = if (explain) flat(z$above), below = if (explain) flat(z$below),
         geneTotal = if (explain) flat(z$geneTotal),
         example = if (explain) flat(z$example),
         cellPosition = if (explain) z$cellPosition,
         genePosition = if (explain) flat(z$genePosition),
         raw = flat(z$raw / area), single = flat(z$single), detected = flat(z$detected),
         variance = mean_by_gene(z$variance), deviation = mean_by_gene(z$deviation),
         reference = mean_by_gene(z$reference),
         values = layers(c("Equal", methods, if (!is.null(fitted)) "Active",
                           if (custom) c("GeneFit", "Terrain", "TerrainLog"))),
         fit = if (custom) layers(c("geneShare", "fitShare", "weight0", "weight", "weightChanged",
                                  "movement", "geneMovement", "mapMovement", "givenZero", "geneZero")),
         loss = if (technical) layers(methods, "loss"), contribution = parts)
  })
  if (technical && !all(is.finite(unlist(spread))))
    stop("Could not verify the forecast of gene variance.")
  if (guided) {
    panel$info$guide <- pl_terrain_guide_summary(panel$guide,effects,scores,cols[[2]],d)
    if (any(abs(unlist(panel$info$guide$all$loss)-risk)>1e-8)) stop("Guide and map disagree.")
  }
  c(panel$info, list(b = b, risk = if (technical) risk,
                     spread = if (technical) lapply(spread, as.list), orders = output))
}
