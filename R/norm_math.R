# Count models for one gene and alternative representations for the same cells.
# Inputs are the retained count layer, including an explicitly accepted correction. Signed residuals are
# never logged and never treated as counts.

# ---- One gene -----------------------------------------------------------------

# The common share is total gene counts divided by total cell counts.
# Multiplying a rounded fraction such as 1/49 by 49 can give 0.9999999999999999.
# Restore exact agreement only for matching proportions. Never threshold a real count difference.
pl_shared_mean <- function(y, depth, share) {
  if (is.null(dim(y))) {
    mu <- depth * share
    same <- y / depth == share
    mu[same] <- y[same]
    return(mu)
  }
  mu <- outer(share, depth)
  # Inspect only near matches. This avoids a second dense gene-by-cell matrix of proportions.
  near <- which(y != mu & abs(y - mu) <= .Machine$double.eps * mu)
  if (length(near)) {
    # R stores columns consecutively. Match each candidate to its gene and cell.
    row <- (near - 1L) %% nrow(y) + 1L
    col <- (near - 1L) %/% nrow(y) + 1L
    same <- near[y[near] / depth[col] == share[row]]
    mu[same] <- y[same]
  }
  mu
}

# Expected count under one common share: mu_i = n_i * p, p = sum(y) / sum(n).
pl_gene_model <- function(y, n, theta = 100, clip = sqrt(length(y))) {
  if (length(y) != length(n) || any(n <= 0)) stop("Counts and positive totals must align.")
  p <- sum(y) / sum(n)
  mu <- pl_shared_mean(y, n, p)
  if (!is.finite(theta) || theta <= 0) theta <- Inf
  var_nb <- mu + if (is.finite(theta)) mu^2 / theta else 0
  r_pois <- ifelse(mu > 0, (y - mu) / sqrt(mu), NA_real_)
  r_nb <- ifelse(var_nb > 0, (y - mu) / sqrt(var_nb), NA_real_)
  r_clip <- pmin(pmax(r_nb, -clip), clip)
  list(share = p, mu = mu, var = var_nb, theta = theta, clip = clip,
       # Use the histogram's density function even when θ + μ rounds back to θ.
       p0_pois = exp(-mu), p0_nb = if (is.finite(theta)) stats::dnbinom(0, size = theta, mu = mu) else exp(-mu),
       resid_pois = r_pois, resid_nb = r_nb, resid = r_clip, clipped = sum(abs(r_nb) > clip, na.rm = TRUE),
       defined = sum(y) > 0)
}

# Depth-aware expected frequency at each integer count x: sum_i P(Y_i = x).
# The last bin collects the upper tail so the expected totals equal the cell count.
pl_count_frequencies <- function(y, n, theta = Inf, max_x = NULL) {
  p <- sum(y) / sum(n)
  mu <- pl_shared_mean(y, n, p)
  # Cap the upper tail before integer conversion so a large count cannot overflow the bin index.
  if (is.null(max_x)) max_x <- as.integer(max(3, min(60, stats::quantile(y, 0.995) + 2)))
  xs <- 0:max_x
  dens <- function(x) if (is.finite(theta)) stats::dnbinom(x, size = theta, mu = mu) else stats::dpois(x, mu)
  tail <- function(x) if (is.finite(theta)) stats::pnbinom(x - 1, size = theta, mu = mu, lower.tail = FALSE)
                      else stats::ppois(x - 1, mu, lower.tail = FALSE)
  e <- vapply(xs[-length(xs)], function(x) sum(dens(x)), numeric(1))
  e <- c(e, sum(tail(max_x)))
  obs <- c(tabulate(pmin(y, max_x) + 1L, nbins = max_x + 1L))
  data.frame(x = xs, label = c(as.character(xs[-length(xs)]), paste0("≥", max_x)), observed = obs, expected = e)
}

# Maximum-likelihood NB dispersion for one gene with fixed depth-aware means.
# Returns Inf when the data show no extra spread (variance at or below Poisson).
pl_fit_theta <- function(y, n) {
  p <- sum(y) / sum(n)
  mu <- pl_shared_mean(y, n, p)
  if (!sum(y)) return(list(theta = NA_real_, note = "All counts are zero. No dispersion can be estimated."))
  ll <- function(lt) sum(stats::dnbinom(y, size = exp(lt), mu = mu, log = TRUE))
  lp <- sum(stats::dpois(y, mu, log = TRUE))
  o <- stats::optimize(function(lt) -ll(lt), c(log(1e-3), log(1e6)))
  if (-o$objective <= lp + 1e-8 || o$minimum > log(1e6) - 0.01)
    return(list(theta = Inf, loglik = lp, poisson = lp, note = "No extra spread beyond Poisson at these depths."))
  # A rare gene can put the optimum at the edge of the search interval.
  note <- if (o$minimum < log(1e-3) + 0.01)
    "The fit is near the lower bound of the search (θ = 0.001). A smaller θ may fit better." else
    "Maximum-likelihood fit for this gene with means fixed at n × p."
  list(theta = exp(o$minimum), loglik = -o$objective, poisson = lp, note = note)
}

# ---- Analytic Pearson residuals (Lause, Berens & Kobak 2021) ------------------

# Budget dense work before materializing residuals. Include sparse working copies and
# temporary dense arrays (e.g. observed counts, means, variances and clipping buffers).
pl_residual_budget <- function(counts, rows, copies) {
  cells <- as.double(ncol(counts))                       # Avoid integer overflow on large captures.
  peak <- pl_sparse_mib(counts) + copies * 8 * rows * cells / 2^20
  if (peak > pl_memory_limit())                         # Refuse before as.matrix, outer or vst.
    stop(sprintf("Residual workspace needs about %.1f MiB, above the %.1f MiB limit. Use a smaller capture or reduce the requested residual matrix.",
                 peak, pl_memory_limit()))
}

# Ranking and projecting must use the same parameter domain. Positive infinity
# gives the Poisson limit for theta or disables clipping for the clip parameter.
pl_residual_parameters <- function(theta, clip, cells) {
  if (is.null(clip)) clip <- sqrt(cells)                 # Default to the square root of the retained cell count.
  if (!is.numeric(theta) || length(theta) != 1L || is.na(theta) || theta <= 0)
    stop("Choose a positive dispersion.")
  if (!is.numeric(clip) || length(clip) != 1L || is.na(clip) || clip <= 0)
    stop("Choose a positive clipping limit.")
  clip
}

# Residual variance per gene, computed in blocks of genes so memory stays bounded.
pl_pearson_variance <- function(counts, theta = 100, clip = NULL, block = 512L) {
  # Matrix sums accept sparse and dense counts without coercing an entire upload.
  n <- Matrix::colSums(counts)
  if (any(n <= 0)) stop("Every cell needs a positive total for Pearson residuals.")
  N <- sum(n)
  p <- Matrix::rowSums(counts) / N
  m <- ncol(counts)
  if (m < 2L) stop("Residual variance requires at least two cells.")
  clip <- pl_residual_parameters(theta, clip, m)
  block <- pl_integer(block, "Residual block size")
  # Each block is scored against the same whole-matrix total, including unselected genes.
  pl_residual_budget(counts, min(block, nrow(counts)), 6)
  out <- numeric(nrow(counts))
  for (start in seq.int(1L, nrow(counts), by = block)) {
    rows <- start:min(nrow(counts), start + block - 1L)
    rows <- rows[p[rows] > 0]                           # An absent gene is excluded from scoring, with rank sentinel 0.
    if (!length(rows)) next                             # Skip empty blocks rather than dividing by zero.
    y <- as.matrix(counts[rows, , drop = FALSE])
    mu <- pl_shared_mean(y, n, p[rows])
    r <- (y - mu) / sqrt(mu + mu^2 / theta)
    if (any(!is.finite(r))) stop("Undefined Pearson residuals while ranking genes.")
    r <- pmin(pmax(r, -clip), clip)
    out[rows] <- rowSums((r - rowMeans(r))^2) / (m - 1) # Stable sample variance across retained cells.
  }
  stats::setNames(out, rownames(counts))
}

pl_pearson_residuals <- function(counts, genes, theta = 100, clip = NULL) {
  n <- Matrix::colSums(counts)
  N <- sum(n)
  m <- ncol(counts)
  clip <- pl_residual_parameters(theta, clip, m)
  # Undefined residuals cannot be safely substituted with a zero deviation in PCA.
  if (any(n <= 0)) stop("Every cell needs a positive total for Pearson residuals.")
  pl_residual_budget(counts, length(genes), 6)
  p <- Matrix::rowSums(counts[genes, , drop = FALSE]) / N
  if (any(p == 0)) stop("Zero-total genes have undefined residuals. Exclude absent features explicitly.")
  y <- as.matrix(counts[genes, , drop = FALSE])
  mu <- pl_shared_mean(y, n, p)
  r <- (y - mu) / sqrt(mu + mu^2 / theta)
  if (any(!is.finite(r))) stop("Undefined Pearson residual. Check totals and dispersion.")
  r <- pmin(pmax(r, -clip), clip)
  dimnames(r) <- list(genes, colnames(counts))
  r
}

# ---- Representations for comparison -------------------------------------------

pl_top_ties <- function(score, n) {
  ok <- is.finite(score) & score > 1e-12
  if (!any(ok)) return(rep(FALSE, length(score)))
  s <- sort(score[ok], decreasing = TRUE)
  cut <- s[min(n, length(s))]
  ok & score >= cut - 1e-10 * max(1, abs(cut))
}

pl_scran_factors <- function(counts, min_size = 100L, seed = 42L) {
  for (p in c("scran", "scuttle", "SingleCellExperiment"))
    if (!requireNamespace(p, quietly = TRUE)) stop("scran pooling needs the R package ", p, ". Run tools/setup_annotation.R.")
  if (ncol(counts) < 2 * min_size)
    stop(sprintf("SingleCell Interactive requires at least %d cells for min.size = %d. This set has %d. Use the log target or a larger capture.",
                 2 * min_size, min_size, ncol(counts)))
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  cl <- pl_with_seed(seed, scran::quickCluster(sce, min.size = min_size))
  sizes <- seq.int(21L, 101L, by = 5L)                 # scuttle trims these requested sizes to each precluster.
  sce <- scran::computeSumFactors(sce, clusters = cl, sizes = sizes, positive = FALSE)
  sf <- BiocGenerics::sizeFactors(sce)
  bad <- sum(!is.finite(sf) | sf <= 0)
  if (bad) stop(sprintf("scran returned %d nonpositive or undefined size factors. Pooling is unstable here, so no layer was made. Check tiny or very sparse clusters.", bad))
  sf <- sf / mean(sf)                                  # Place both sets of factors at arithmetic mean one.
  totals <- Matrix::colSums(counts)                    # Use all measured genes for the library factors.
  ratio <- (totals / mean(totals)) / sf                # Pair the two factors within each cell first.
  medians <- tapply(ratio, cl, stats::median)           # Then take each precluster's median ratio.
  list(factors = stats::setNames(sf, colnames(counts)), clusters = stats::setNames(as.character(cl), colnames(counts)),
       median_ratio = medians, seed = seed, sizes = sizes, positive = FALSE,
       min_size = min_size, versions = c(scran = pl_pkg_version("scran"), scuttle = pl_pkg_version("scuttle")))
}

# Transform the retained counts or change the feature rule, without fitting a graph.
# Keep expression as genes x cells and choose PCA features only AFTER computing depths.
pl_trial_layer <- function(counts, base_genes, change, value, n_genes, target, theta, seed, frozen_sct = FALSE, include_genes = NULL) {
  genes <- base_genes                                  # Freeze IDs and their order unless changing the feature rule.
  requested <- pl_include_ids(include_genes, rownames(counts))
  # Keep the method, seed and feature rule together so a saved fit can be checked independently.
  info <- list(change = change, value = value, seed = seed, feature_rule = "frozen",
               solver = "log1p", versions = c(Matrix = pl_pkg_version("Matrix")))
  layer <- "log1p(count / total × target)"              # Selection and scaling trials keep the active log layer.
  values <- NULL                                       # Log trials are built once, after choosing the target.
  if (change == "target_median") {
    target <- stats::median(Matrix::colSums(counts))    # Recompute the median for this retained cohort only.
    info$detail <- paste("Median retained total =", format(target, big.mark = ","))
  } else if (change == "target_fixed") {
    target <- as.numeric(value)                        # The same target is also a repeatability control.
    info$detail <- paste("Fixed target =", format(target, big.mark = ","))
  } else if (change %in% c("freeman_tukey", "wagner")) {
    if (change == "wagner") {
      target <- stats::median(Matrix::colSums(counts))
      genes <- rownames(counts)  # pl_fit_layer records constant rows and checks the full memory budget.
      info$feature_rule <- "all_variable"
    }
    # Start with the same counts and target as the log reference, never the logged values.
    values <- pl_depth_layer(list(branch = counts, target = target), pl_freeman_tukey)$values
    layer <- "Freeman–Tukey · sqrt(x) + sqrt(x + 1) - 1, x = count / total × target"
    info$target <- target                               # Preserve the denominator scale for audit and replay.
    info$solver <- "pl_freeman_tukey"
    info$detail <- paste("Target", format(target, big.mark = ","), "· zero counts stay zero.")
  } else if (change == "scran") {
    sf <- pl_scran_factors(counts, seed = seed)         # Never substitute a library factor when pooling fails.
    if (!identical(names(sf$factors), colnames(counts)) || any(!is.finite(sf$factors) | sf$factors <= 0))
      stop("scran needs a positive, finite factor for every retained cell in order. No layer was made.")
    values <- counts                                   # Preserve the sparse pattern and the original count matrix.
    divisor <- rep.int(unname(sf$factors), diff(counts@p)) # Repeat a cell's factor for its stored entries.
    values@x <- log1p(counts@x / divisor)              # The pooled factors already have mean one.
    layer <- "log1p(count / scran pooled size factor)"
    info$scran <- sf                                   # Retain factor and precluster IDs for the paired control.
    info$solver <- "scran::computeSumFactors"           # Distinguish pooling from ordinary library scaling.
    info$versions <- sf$versions
  } else if (change == "pearson") {
    values <- pl_pearson_residuals(counts, genes, theta) # Keep the signed values, with full-library expectations.
    info$theta <- theta                                # This is the trial parameter, independent of the one-gene widget.
    info$solver <- "analytic Pearson"                  # No gene-specific regression was fitted.
    info$clip <- sqrt(ncol(counts))                     # Record the applied limit in residual units.
    layer <- sprintf("Analytic Pearson residuals, θ = %s, clipped at ±√%d", theta, ncol(counts))
  } else if (change == "pearson_genes") {
    v <- pl_pearson_variance(counts, theta = theta)     # Here residuals only rank genes.
    genes <- names(v)[pl_top_ties(v, n_genes)]         # Keep all genes tied at the positive threshold.
    info$theta <- theta
    info$clip <- sqrt(ncol(counts))
    info$pearson_variance <- v                          # Preserve the ranking separately from log expression.
    info$feature_rule <- "pearson_variance"             # Changing the ranking still uses log values for PCA.
    info$detail <- "Features ranked by Pearson residual variance. PCA uses log expression."
  } else if (change == "sct") {
    if (!requireNamespace("sctransform", quietly = TRUE)) stop("SCTransform needs the sctransform package.")
    detected <- Matrix::rowSums(counts > 0)
    eligible <- sum(detected >= 5L)                    # Match the explicit detection filter in the package call.
    if (frozen_sct && !all(base_genes %in% names(detected)[detected >= 5L]))
      stop("Some frozen genes lack modeled residuals. SCTransform requires five or more detections. Use Complete workflows to let the gene list change.")
    pl_residual_budget(counts, eligible, 3)             # Reserve residuals and temporary copies before vst.
    vst <- pl_with_seed(seed, sctransform::vst(counts, vst.flavor = "v2", min_cells = 5L,
                                               verbosity = 0, n_genes = min(2000L, nrow(counts))))
    rv <- stats::setNames(vst$gene_attr$residual_variance, rownames(vst$gene_attr))
    # The model sees the full library. In a controlled comparison copy only the requested scores to PCA.
    if (frozen_sct) {
      missing <- setdiff(base_genes,rownames(vst$y))
      if (length(missing)) stop(length(missing), " frozen genes lack modeled residuals. SCTransform requires five or more detections. Use Complete workflows to let the gene list change.")
    } else {
      # A manual choice can extend the fitted list only when the model returned real residuals.
      unavailable <- setdiff(requested, rownames(vst$y))
      if (length(unavailable)) stop("SCTransform has no fitted residuals for requested marker(s) ",
        paste(head(unavailable, 5L), collapse=", "),
        ". It needs at least five detections. Remove those requests or try a log method.")
      genes <- head(names(sort(rv, decreasing = TRUE)), n_genes)
      if (length(requested)) {
        info$marker_added <- setdiff(requested, genes)
        genes <- c(genes, info$marker_added)
      }
    }
    if (!all(genes %in% rownames(vst$y))) stop("SCT did not return residuals for every selected feature.")
    values <- vst$y[genes, colnames(counts), drop = FALSE]     # Realign the package output by both immutable axes.
    info$solver <- vst$arguments$method                  # The actual solver depends on the installed backend.
    info$clip <- vst$arguments$res_clip_range           # The direct vst call has its own clipping rule.
    info$min_variance <- vst$arguments$min_variance     # Keep the rule and its fitted numeric floor separate.
    info$set_min_var <- vst$arguments$set_min_var
    # Preserve the fitted coefficients needed to reconstruct each chosen gene's expectation.
    info$model_pars_fit <- vst$model_pars_fit[genes, , drop = FALSE]
    info$feature_rule <- if (frozen_sct) "frozen" else "sct_residual_variance"
    info$eligible_genes <- rownames(vst$y)             # Distinguish a detection filter from PCA selection.
    info$residual_variance <- rv                       # The actual package ranking precedes PCA scaling.
    info$arguments <- vst$arguments                    # Includes the resolved v2 model, detection filter and sample sizes.
    info$versions <- c(sctransform = pl_pkg_version("sctransform"), glmGamPoi = pl_pkg_version("glmGamPoi"))
    layer <- sprintf("sctransform::vst v2 residuals (%s)", info$solver)
    info$detail <- if (frozen_sct) "PCA keeps every original gene in order." else
      "This recipe also selects genes by fitted residual variance."
  } else if (change == "modelgenevar") {
    for (p in c("scran", "scuttle", "SingleCellExperiment")) {  # Check every dependency before fitting the trend.
      if (!requireNamespace(p, quietly = TRUE)) stop("This HVG method needs ", p, ".")
    }
    sce <- scuttle::logNormCounts(SingleCellExperiment::SingleCellExperiment(list(counts = counts)))
    dec <- scran::modelGeneVar(sce)                    # Use the package's own log layer to select features only.
    genes <- scran::getTopHVGs(dec, n = n_genes)       # Project these genes in the active target's log units.
    info$hvg <- data.frame(gene = rownames(dec), bio = dec$bio, total = dec$total, tech = dec$tech)
    info$versions <- c(scran = pl_pkg_version("scran"), scuttle = pl_pkg_version("scuttle"))
    info$feature_rule <- "modelGeneVar"                # The expression matrix still uses the active log target.
    info$detail <- "Features chosen by scran::modelGeneVar. PCA keeps the active log target."
  } else if (change == "n_genes") {
    dev <- pl_feature_scores(counts, Matrix::colSums(counts), value) # Rank valid counts, never transformed values.
    dev <- pl_include_ranked(dev, requested)
    genes <- dev$gene[dev$selected]                     # Ties can yield more than the requested feature count.
    info$feature_rule <- "deviance"                     # Return the actual ordered list separately from the rule.
    info$detail <- sprintf("Top %d positive count-deviance scores plus ties.", value)
  } else if (change != "center_only") {
    stop("Unknown comparison. Select a supported trial.")
  }
  # Selection previews keep user requests as an addition to the ordinary ranked set.
  if (length(requested) && change %in% c("modelgenevar","pearson_genes"))
    genes <- union(genes, requested)
  # Reuse production arithmetic, including validation of targets, sparse counts and zero depths.
  if (is.null(values)) {
    info$target <- target                               # Record the actual fixed or recomputed median depth.
    values <- pl_expression(list(branch = counts, target = target))$log
  }
  list(values = values, genes = genes, target = target, layer = layer, info = info)
}

# Compare one trial against the applied graph. Scores-only callers (offline scripts
# predating Phase 2A) can still build an explicitly detached reference.
# Shared preflight for the picker and the actual worker. Include sparse copies,
# graph, PCA scores/loadings and, for residuals, the dense retained layer.
pl_preview_mib <- function(counts, rows, fit_pcs, k, residuals = FALSE) {
  cells <- as.double(ncol(counts))
  dense <- if (residuals) 24 * cells * rows else 0
  extra <- dense + 160 * cells * k + 16 * (cells + rows) * fit_pcs
  pl_sparse_mib(counts) + extra / 2^20
}

# A draft identifies a target as well as a transform. Keep the ordinary sidebar
# and median paths unchanged, including when two targets have the same value.
pl_preview_spec <- function(draft) {
  switch(draft,
    log1k = list(method = "target_fixed", fixed = 1000),
    log10k = list(method = "target_fixed", fixed = 10000),
    FT10k = list(method = "freeman_tukey", fixed = 10000),
    list(method = draft))
}

pl_representation <- function(counts, baseline_scores, change, value = NULL, n_genes = 2000L,
                              npcs = ncol(baseline_scores), k = 15L, target = 10000, scale = TRUE,
                              theta = 100, seed = 42L, markers = character(), features = NULL,
                              baseline_graph = NULL, baseline_genes = NULL, keep_fit = FALSE,
                              include_genes = NULL, fixed_target = NULL) {
  if (!is.null(fixed_target)) {
    if (!isTRUE((change == "target_fixed" && fixed_target %in% c(1000,10000)) ||
                (change == "freeman_tukey" && fixed_target == 10000)))
      stop("Choose a supported fixed preview target.")
    if (change == "target_fixed") value <- fixed_target
    target <- fixed_target
  }
  ids <- colnames(counts)                               # Matrix columns define the meaning of neighbor indices.
  pl_check_ids(ids, "barcodes")
  pl_check_ids(rownames(counts), "feature IDs")
  if (!identical(ids, rownames(baseline_scores))) stop("PCA and counts need identical ordered cells.")
  if (!inherits(counts, "dgCMatrix")) counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  if (any(!is.finite(counts@x)) || any(counts@x < 0) || any(counts@x != floor(counts@x)))
    stop("Use a finite, nonnegative whole-count layer for a comparison.")
  totals <- Matrix::colSums(counts)                     # Freeze the denominator before selecting PCA features.
  if (any(totals <= 0)) stop("Exclude zero-total cells before comparing methods.")
  detached <- is.null(baseline_graph)                   # The Shiny path always supplies a committed graph.
  if (detached) {
    baseline_graph <- pl_graph(baseline_scores, min(npcs, ncol(baseline_scores)), k)
    if (is.null(baseline_genes)) {                      # Only legacy scripts lack the fitted feature list.
      dev <- pl_include_ranked(pl_feature_scores(counts, totals, n_genes), include_genes)
      baseline_genes <- dev$gene[dev$selected]
    }
  }
  pl_check_ids(baseline_genes, "fitted feature IDs")    # Do not intersect or sort an active feature list.
  if (!all(baseline_genes %in% rownames(counts))) stop("The fitted features are absent from this layer.")
  ref <- baseline_graph                                 # Do not reconstruct the reference neighbors from scores.
  used <- ref$settings$npcs                             # The graph may use fewer PCs than the PCA fit produced.
  if (!identical(ids, ref$ids) || used > ncol(baseline_scores) ||
      !identical(dim(ref$idx), c(length(ids), ref$k)) || ref$k != min(ref$requested, length(ids) - 1L))
    stop("The applied graph does not match the ordered cells or available PCA scores.")
  mode <- switch(change, wagner = , sct = "recipe", n_genes = , pearson_genes = , modelgenevar = "features",
                 npcs = "components", center_only = "scaling", "normalization")
  fit_pcs <- ncol(baseline_scores)                      # Freeze the effective PCA dimension for every refit.
  trial_scale <- if (change %in% c("center_only", "wagner")) FALSE else scale
  # A retained preview may cross a process boundary while the current analysis remains live.
  retain <- isTRUE(keep_fit) && mode %in% c("normalization", "recipe")
  if (retain) {
    rows <- switch(change, wagner = nrow(counts), sct = min(as.double(n_genes) + length(include_genes), nrow(counts)), length(baseline_genes))
    peak <- pl_preview_mib(counts, rows, fit_pcs, ref$k, change %in% c("pearson", "sct"))
    if (peak > pl_memory_limit()) stop(sprintf(
      "Retaining this preview needs about %.1f MiB, above the %.1f MiB limit. Fit fewer genes or cells.",
      peak, pl_memory_limit()))
  }
  # Both the trial and the scran control must use exactly the reference search and weighting rules.
  graph_for <- function(scores, pcs = used) {
    if (ncol(scores) < pcs) stop("Trial rank is below the graph PC count. Build a graph with fewer PCs.")
    g <- pl_graph(scores, pcs, ref$requested, if (change == "wagner") "euclidean" else ref$metric)
    if (!identical(ref$search, g$search) || ref$k != g$k) stop("Graph search settings differ. Rebuild the graph.")
    g
  }
  # Reject an accidental feature change when normalization or scaling is the only intervention.
  refit <- function(values, genes) {
    fit <- pl_fit_layer(values, genes, fit_pcs, trial_scale, seed)
    if (mode %in% c("normalization", "scaling") && !identical(fit$genes, baseline_genes))
      stop("A fitted gene became constant. A controlled comparison requires the same varying genes on both sides.")
    if (mode %in% c("normalization", "scaling") && ncol(fit$scores) != fit_pcs)
      stop("The trial lost fitted PC rank. Fit fewer components on both sides before comparing.")
    fit
  }
  warnings <- character()                               # Save actual package warnings for inspection in the UI.
  messages <- character()                               # Packages may announce solver changes through messages.
  if (change == "npcs") {
    trial_pcs <- pl_integer(value, "Trial PC count")    # Only the graph changes. Do not solve PCA a second time.
    trial <- graph_for(baseline_scores, trial_pcs)
    genes <- baseline_genes
    layer <- "Existing PCA scores"
    info <- list(change = change, value = value, detail = "Only the number of PCs used for neighbors changed.")
  } else {
    input <- withCallingHandlers(
      pl_trial_layer(counts, baseline_genes, change, value, n_genes, target, theta, seed,
                     include_genes = include_genes),
      warning = function(w) { warnings <<- unique(c(warnings, conditionMessage(w))) },
      message = function(m) { messages <<- unique(c(messages, conditionMessage(m))) })
    fit <- refit(input$values, input$genes)             # Run the same centering, SD, rank and solver checks as Explore.
    trial <- graph_for(fit$scores)                      # Always use the committed metric and effective PC subset.
    genes <- fit$genes                                  # Report the features actually used after removing constants.
    layer <- input$layer
    info <- input$info
    info$fixed_target <- fixed_target
    # Distinguish the requested fit rank from both the returned rank and graph subset.
    info$pca <- list(solver = fit$solver, dropped = fit$dropped, requested = fit_pcs,
                     fitted = ncol(fit$scores), seed = seed)
    target <- input$target
    if (change == "scran") {
      # Match factor centering before isolating the effect of pooling: n_i / mean(n) versus s_i.
      matched_target <- mean(totals)
      library_layer <- pl_expression(list(branch = counts, target = matched_target))$log
      matched_graph <- graph_for(refit(library_layer, baseline_genes)$scores)
      info$scran$matched <- c(list(target = matched_target, base_idx = matched_graph$idx),
                              pl_link_overlap(matched_graph, trial))
    }
  }
  info$warnings <- warnings                             # Preserve warnings even when the trial completes.
  info$messages <- messages                             # Keep backend notices separate from warnings.
  overlap <- pl_link_overlap(ref, trial)                # Count each directed pair once, independent of its rank.
  mt <- if (!is.null(features)) features$feature_id[startsWith(toupper(features$name), "MT-")] else character()
  ribo <- if (!is.null(features)) features$feature_id[grepl("^RP[SL][0-9]", features$name)] else character()
  # Preserve the exact inputs and fit only for adoption. Diagnostic comparisons stay compact.
  list(fit = if (retain) fit, values = if (retain) input$values,
       change = change, mode = mode, info = info, layer = layer, genes = genes, baseline_genes = baseline_genes,
       both = intersect(genes, baseline_genes), only_new = setdiff(genes, baseline_genes), only_base = setdiff(baseline_genes, genes),
       markers_in = intersect(markers, genes), markers_base = intersect(markers, baseline_genes),
       mt = c(new = length(intersect(genes, mt)), base = length(intersect(baseline_genes, mt))),
       ribo = c(new = length(intersect(genes, ribo)), base = length(intersect(baseline_genes, ribo))),
       shared = overlap$shared, links = overlap$links, k = trial$k, npcs = trial$settings$npcs, metric = trial$metric,
       base_idx = ref$idx, new_idx = trial$idx, ids = ids, scale = trial_scale, target = target,
       trial_graph = trial, detached = detached, seed = seed, base_npcs = used, fitted_pcs = fit_pcs,
       versions = c(ref$versions, irlba = pl_pkg_version("irlba"), info$versions))
}
