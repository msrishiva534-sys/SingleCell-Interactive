# Optional artifact review before final normalization: ambient RNA and doublets.
# Simulations are labeled as such. Package runs keep their raw outputs. Nothing
# changes the analysis until the user adopts a preview as a named child run.

# ---- Ambient RNA, the interactive tester ---------------------------------------

# Soup profile from droplets with total strictly inside a range (SoupX default 0-100).
pl_soup_profile <- function(background, range = c(0, 100)) {
  tot <- Matrix::colSums(background)
  keep <- tot > range[1] & tot < range[2]
  if (!any(keep)) stop("No background droplets fall inside this total-count range.")
  g <- Matrix::rowSums(background[, keep, drop = FALSE])
  list(share = g / sum(g), counts = g, droplets = sum(keep), total = sum(g), range = range, source = "matched empty droplets")
}

# Called cells only. A proxy built from the least-expressing cells, never shown
# as observed empty droplets.
pl_soup_proxy <- function(counts) {
  g <- Matrix::rowSums(counts)
  list(share = g / sum(g), counts = g, droplets = 0L, total = sum(g), range = NA,
       source = "called cells only (proxy: pooled cell profile, assumes every population contributes to the soup)")
}

# Contamination from a marker set the group should not express:
# rho = observed marker counts / (soup share of markers × group total).
pl_rho_from_markers <- function(counts, cells, markers, soup) {
  m <- intersect(markers, rownames(counts))
  if (!length(m)) stop("None of these markers are measured.")
  obs <- sum(counts[m, cells])
  tot <- sum(counts[, cells])
  s <- sum(soup$share[m])
  if (s == 0) return(list(rho = NA_real_, observed = obs, total = tot, soup_share = 0, markers = m,
                          note = "The markers are absent from the background, so they carry no information about contamination."))
  list(rho = obs / (s * tot), observed = obs, total = tot, soup_share = s, markers = m,
       note = if (obs / (s * tot) > 1) "Estimate above 1. These markers are probably expressed by the group itself." else "")
}

# Expected ambient counts per gene for each cell = rho × total × soup share.
# Subtract, floor at zero and never exceed the observed count.
pl_ambient_preview <- function(counts, soup, rho) {
  if (!is.finite(rho) || rho < 0 || rho >= 1) stop("Choose a contamination fraction from 0 to just below 1.")
  tot <- Matrix::colSums(counts)
  exp_cell <- rho * tot
  out <- counts
  tr <- methods::as(out, "TsparseMatrix")
  e <- soup$share[tr@i + 1L] * exp_cell[tr@j + 1L]
  tr@x <- pmax(0, tr@x - e)
  out <- methods::as(tr, "CsparseMatrix")
  dimnames(out) <- dimnames(counts)
  out
}

# Off-target drop and on-target retention (acceptance E01). Undefined at zero baseline.
pl_tradeoff <- function(before_on, after_on, before_off, after_off) {
  list(off_drop = if (before_off > 0) 1 - after_off / before_off else NA_real_,
       on_retained = if (before_on > 0) after_on / before_on else NA_real_)
}

# ---- Doublets, the two-barcode simulator ----------------------------------------

# A simulated doublet adds the counts of two observed barcodes (as scDblFinder does).
pl_simulate_doublet <- function(counts, a, b) {
  if (identical(a, b)) stop("Choose two different barcodes.")
  y <- counts[, a] + counts[, b]
  list(counts = y, parents = c(a, b), total = sum(y), parent_totals = c(sum(counts[, a]), sum(counts[, b])),
       detected = sum(y > 0), parent_detected = c(sum(counts[, a] > 0), sum(counts[, b] > 0)))
}

# Project a simulated profile into the frozen PCA without refitting it.
pl_project_profile <- function(y, fit, target) {
  g <- fit$genes
  v <- log1p(as.numeric(y[g]) * target / sum(y))
  z <- (v - fit$center[g]) / fit$scale[g]
  as.numeric(z %*% fit$loadings[g, , drop = FALSE])
}

# Doublet detector evaluation (acceptance E03). Without truth, report flags only.
pl_detector_eval <- function(pred, truth = NULL) {
  out <- list(flagged = sum(pred), rate = mean(pred))
  if (!is.null(truth)) {
    tp <- sum(pred & truth)
    out$precision <- if (sum(pred)) tp / sum(pred) else NA_real_
    out$recall <- if (sum(truth)) tp / sum(truth) else NA_real_
  }
  out
}

# 10x Genomics published multiplet rates for Chromium Single Cell 3' v3 and v3.1
# (user guides CG000183 Rev C and CG000204 Rev D). Valid only for that chemistry.
PL_10X_V3_RATES <- data.frame(
  recovered = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000),
  rate = c(0.004, 0.008, 0.016, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076))

pl_expected_multiplets <- function(cells, chemistry) {
  if (!chemistry %in% c("10x 3' v3", "10x 3' v3.1"))
    return(list(rate = NA_real_, note = "No matched vendor curve for this chemistry. Expected rate not shown."))
  r <- stats::approx(PL_10X_V3_RATES$recovered, PL_10X_V3_RATES$rate, cells, rule = 1)$y
  if (is.na(r)) return(list(rate = NA_real_, note = "Recovered cells are outside the published table (500 to 10,000)."))
  list(rate = r, expected = r * cells, note = "Linear interpolation of the 10x Genomics table for Chromium Single Cell 3' v3/v3.1 (CG000183 Rev C, CG000204 Rev D).")
}

# ---- Package backends (run in a separate R process) ------------------------------

pl_run_soupx <- function(counts, background, clusters, soup_range = c(0, 100), rho = NULL, seed = 42L) {
  # Pin the entire calculation, including SoupX's random rounding of fractional counts.
  seed <- pl_integer(seed, "SoupX seed", 0L)
  # Restore the session's previous random stream on success or error.
  pl_with_seed(seed, pl_soupx_fit(counts, background, clusters, soup_range, rho, seed))
}

# Keep the fitted matrix and the exact inputs to its integer rounding together.
pl_soupx_fit <- function(counts, background, clusters, soup_range, rho, seed) {
  if (!requireNamespace("SoupX", quietly = TRUE)) stop("SoupX is not installed. Run tools/setup_annotation.R.")
  if (is.null(background) || !ncol(background)) stop("SoupX needs matched empty droplets from the same capture. Cell-only input is not supported here.")
  if (!identical(rownames(background), rownames(counts))) stop("Background and cells must have the same genes in the same order.")
  tod <- cbind(counts, background)
  sc <- SoupX::SoupChannel(tod = tod, toc = counts, calcSoupProfile = FALSE)
  sc <- SoupX::estimateSoup(sc, soupRange = soup_range)
  sc <- SoupX::setClusters(sc, clusters[colnames(counts)])
  log <- utils::capture.output(type = "message", {
    sc <- if (is.null(rho)) SoupX::autoEstCont(sc, doPlot = FALSE) else SoupX::setContaminationFraction(sc, rho)
  })
  adj <- SoupX::adjustCounts(sc, roundToInt = TRUE)
  adj <- methods::as(adj, "CsparseMatrix")
  list(method = "SoupX", rho = unique(sc$metaData$rho), corrected = adj, log = log,
       soup = stats::setNames(sc$soupProfile$est, rownames(sc$soupProfile)),
       settings = list(soupRange = soup_range, clusters = "Leiden partition carried forward", rho = if (is.null(rho)) "autoEstCont" else rho,
                       adjust = "adjustCounts(roundToInt = TRUE)", seed = seed),
       versions = c(SoupX = pl_pkg_version("SoupX")))
}

# Estimate ambient RNA on the retained cells. Keep the original matrix separate.
pl_run_decontx <- function(counts, background, clusters, seed = 42L) {
  # Stop here if the requested estimator cannot run.
  if (!requireNamespace("decontX", quietly = TRUE)) stop("decontX is not installed. Run tools/setup_annotation.R.")
  # The same row number must refer to the same feature in both matrices.
  if (!is.null(background) && !identical(rownames(background), rownames(counts))) stop("Background and cells must share genes.")
  # Use the retained barcode order to align Leiden labels before fitting DecontX.
  res <- decontX::decontX(counts, background = background, z = clusters[colnames(counts)], seed = seed, verbose = FALSE)
  # Round the package estimates for downstream calculations that need whole counts.
  adj <- round(res$decontXcounts)
  # Keep a sparse column representation so memory use follows the number of stored entries.
  adj <- methods::as(adj, "CsparseMatrix")
  # Check both axes before attaching cell names to results. A matching shape alone
  # would allow one cell's estimated counts to be attributed to another cell.
  if (!identical(rownames(adj), rownames(counts)) || !identical(colnames(adj), colnames(counts)))
    # Reject an identity mismatch while the current run is still intact.
    stop("DecontX returned different feature or cell identifiers or order.")
  # Return one contamination estimate per barcode alongside the corrected matrix.
  list(method = "DecontX", contamination = stats::setNames(res$contamination, colnames(counts)), corrected = adj,
      # Record whether the model had a separate background sample.
       settings = list(background = if (is.null(background)) "none (cell-only model)" else "matched empty droplets",
      # Carry the clustering choice, random seed and rounding rule into the preview.
                       z = "Leiden partition carried forward", seed = seed, rounding = "round()"),
      # Record the installed package version to make later comparisons interpretable.
       versions = c(decontX = pl_pkg_version("decontX")))
}

# Score potential doublets in a single capture. Adoption is a separate decision.
pl_run_scdblfinder <- function(counts, capture, seed = 42L, dbr = NULL) {
  # Check both dependencies in turn so the error names the first missing package.
  for (p in c("scDblFinder", "SingleCellExperiment")) if (!requireNamespace(p, quietly = TRUE)) stop(p, " is not installed.")
  # Wrap the matrix in the Bioconductor object that pairs cell data with counts.
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  # Give every column the same capture identifier for this single-capture run.
  sce$capture <- capture
  # Ask the package for its scores and calls, restoring the previous random state afterwards.
  s <- pl_with_seed(seed, scDblFinder::scDblFinder(sce, samples = "capture", dbr = dbr, returnType = "sce", verbose = FALSE))
  # The code below labels rows by position, so the returned order has to match exactly.
  if (!identical(colnames(s), colnames(counts)))
    # Stop before a call can be assigned to the wrong barcode.
    stop("scDblFinder returned different cell identifiers or order.")
  # Read the per-cell metadata after verifying that the columns still line up.
  cd <- SummarizedExperiment::colData(s)
  # Keep numeric scores for inspection even when two cells get the same decision.
  list(method = "scDblFinder", score = stats::setNames(cd$scDblFinder.score, colnames(counts)),
      # Name each categorical prediction so the exclusion step can use exact barcodes.
       class = stats::setNames(as.character(cd$scDblFinder.class), colnames(counts)),
      # Preserve the decision boundary separately from the scores.
       threshold = S4Vectors::metadata(s)$scDblFinder.threshold,
      # Record the expected rate setting and seed. A rate assumption cannot identify doublets.
       settings = list(samples = "capture", dbr = if (is.null(dbr)) "package default" else dbr, seed = seed),
      # Record the worker's loaded dependencies. A fixed detector version alone does not identify a fit.
       dependencies = pl_detector_versions(),
      # Include the installed detector version with the result.
       versions = c(scDblFinder = pl_pkg_version("scDblFinder")))
}

# Read versions inside the worker where classification actually ran.
pl_detector_versions <- function() {
  # Restrict the record to analysis software, excluding paths and unrelated UI packages.
  used <- intersect(c("Matrix", "scuttle", "scran", "scater", "xgboost", "BiocNeighbors",
                      "BiocSingular", "igraph", "irlba", "BiocParallel"), loadedNamespaces())
  # Use the loaded namespaces so a later on-disk update cannot alter this snapshot.
  as.list(vapply(used, function(p) as.character(getNamespaceVersion(p)), character(1)))
}

# Validate the entire cohort before using the package's decisions to remove any columns.
pl_doublet_child <- function(parent, name, result, key) {
  ids <- parent$retained                         # Use the exact order submitted to the detector.
  if (!identical(names(result$class), ids) || !identical(names(result$score), ids) ||
      !all(result$class %in% c("singlet", "doublet")) || !all(is.finite(result$score)) ||
      length(result$threshold) != 1L || !is.finite(result$threshold))
    stop("Doublet calls, scores or threshold do not match the current capture.")
  # Preserve categorical calls directly. Reapplying a threshold may change tied predictions.
  child <- pl_child_run(parent$id, name, "scDblFinder removal", remove = ids[result$class == "doublet"],
    detail = list(settings = result$settings, threshold = unname(result$threshold),
                  versions = as.list(result$versions), dependencies = result$dependencies, preview = key))
  # Keep raw IDs out of JSON settings. Only the exporter decides whether to alias these IDs.
  child$doublet_calls <- data.frame(barcode = ids, score = unname(result$score),
                                    call = unname(result$class), row.names = NULL)
  child
}

# ---- Child runs ----------------------------------------------------------------

# Adopting a preview creates a child with its own count layer or cell mask.
# Everything downstream is recomputed from it; the parent stays unchanged.
pl_child_run <- function(parent, name, kind, counts = NULL, remove = character(), detail = list()) {
  if (!nzchar(trimws(pl_or(name, "")))) stop("Name the child run.")
  list(name = name, kind = kind, parent = parent, counts = counts, remove = remove, detail = detail,
       created = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

# Build the complete child before publishing any state. Keep the imported sparse
# matrix and the original QC reference. Correction tools only see retained cells.
# Construct a candidate analysis from a saved parent and a single artifact preview.
pl_artifact_run <- function(parent, child, labels) {
  # Reject a preview that names another parent before inspecting any values.
  if (!identical(child$parent, parent$id)) stop("This preview belongs to a different parent.")
  # An exclusion is a set of barcodes to leave out of the analysis.
  remove <- child$remove
  # A correction provides a replacement matrix for the retained cells.
  m <- child$counts
  # Equal absence flags mean both choices are missing or both were supplied.
  if (is.null(m) == (length(remove) == 0L)) stop("Choose one correction or a nonempty exclusion.")
  # R shares unchanged data until modified. The parent keeps its raw matrix and QC.
  r <- parent
  # Store the accepted detector evidence on this child only. Restoring the parent drops it.
  r$doublet_calls <- child$doublet_calls
  # Without a replacement matrix, the only valid operation is a change of membership.
  if (is.null(m)) {
    # Check for repeats, IDs outside the parent and removal of the entire cohort.
    if (anyDuplicated(remove) || !all(remove %in% parent$retained) || length(remove) >= length(parent$retained))
      # Reject the full request if any check fails, avoiding a partial exclusion.
      stop("Choose a valid subset of the current retained cells to exclude.")
    # Read all existing manual choices, including their reasons.
    old <- parent$settings$overrides
    # In this child alone, set aside older choices for the newly excluded barcodes.
    keep <- old[!old$barcode %in% remove, , drop = FALSE]
    # Append one explicit exclusion per barcode, preserving all unrelated decisions.
    r$settings$overrides <- rbind(keep, data.frame(barcode = remove, keep = FALSE,
      # Record the method as the reason so the review table explains the exclusion.
      reason = paste("Artifact review", child$kind, sep = " · ")))
    # Apply the decisions against the parent's QC flags without refitting thresholds.
    r$review <- review_cells(parent$flags, labels, r$settings$overrides)
    # Use the review table's original order for cells that remain.
    r$retained <- r$review$barcode[r$review$keep]
    # Select whole columns. A cell left out of the fit is different from a cell with zero counts.
    r$branch <- parent$branch[, r$retained, drop = FALSE]
    # Mark this branch as a change in membership for subsequent displays and exports.
    layer <- "exclusion"
  # A correction keeps membership fixed and changes the values used for analysis.
  } else {
    # Require sparse numeric counts and exact row and column names in parent order.
    if (!inherits(m, "dgCMatrix") || !identical(dimnames(m), dimnames(parent$branch)))
      # A partial or shuffled matrix cannot safely replace the active layer.
      stop("Correction must preserve every feature and retained cell in the original order.")
    # Inspect the stored entries. All implicit entries of this sparse matrix are zero.
    if (any(!is.finite(m@x)) || any(m@x < 0) || any(m@x != floor(m@x)))
      # Nonfinite, negative or fractional values cannot enter the whole-count model.
      stop("Corrected counts must be finite nonnegative whole numbers.")
    # Find any cell that lost every count. Its normalization denominator would be zero.
    empty <- colnames(m)[Matrix::colSums(m) == 0]
    # Report an affected ID instead of silently changing the cohort.
    if (length(empty)) stop("Correction left zero total counts for ", empty[1], ". Review the preview.")
    # Remove stored zeros from the sparse representation. All measured positions still exist.
    r$branch <- Matrix::drop0(m)
    # Flag these counts as estimated, even for cells whose values did not change.
    layer <- "corrected"
  }
  # Sum each retained column again so scaling uses exactly the active layer.
  r$totals <- Matrix::colSums(r$branch)
  # Keep the parent ID available to the run history.
  r$parent <- parent$id
  # Store the layer and method with the parent ID for the analysis and export.
  r$settings$artifact <- list(layer = layer, method = child$kind, parent = parent$id,
    # Preserve the preview's timestamp, settings and other supplied provenance.
    created = child$created, parameters = child$detail,
    # Use source fingerprints and ordered identifiers as part of the layer identity.
    fingerprint = pl_hash(layer, parent$settings$source_md5, dimnames(r$branch),
      # Column offsets, row indices and values identify the sparse contents, even if
      # two different matrices happen to have equal column totals.
                          r$branch@p, r$branch@i, r$branch@x))
  # A fixed target stays fixed. A median target follows the new retained totals.
  r$target <- scale_target(r$branch, r$settings$target_rule, r$settings$target_fixed)
  # Derive a short run label from the updated settings, including the layer fingerprint.
  r$id <- run_hash(r$settings)
  # Return the fully checked value to Explore, which controls publication and restoration.
  r
}
