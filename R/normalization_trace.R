# Reconstruct one entry without refitting a model or replacing the active analysis.
# An explicit info/values pair belongs to a preview. Omit both to read a committed fit.
pl_method_trace <- function(a, method, gene, barcode, info = NULL, values = NULL) {
  e <- a$expr                                              # Active counts can include an accepted correction.
  counts <- e$counts                                        # All retained gene rows contribute to depth.
  raw <- a$run$raw                                          # Imported observations never change during review.
  z <- list(available = FALSE, value = NA_real_, method = method, gene = gene, barcode = barcode)
  unavailable <- function(why) {
    z$value <- NA_real_                                    # Even a late failure must never return a plausible number.
    c(z, list(reason = why))
  }
  if (!isTRUE(method %in% pl_normalization_methods)) return(unavailable("Choose a normalization method."))
  if (!isTRUE(gene %in% rownames(counts)) || !isTRUE(barcode %in% colnames(counts)))
    return(unavailable("Choose a retained barcode and a measured gene."))
  if (!isTRUE(gene %in% rownames(raw)) || !isTRUE(barcode %in% colnames(raw)))
    return(unavailable("This observation is missing from the imported RNA layer."))
  if (is.null(info) && is.null(values) && identical(e$method, method)) {
    info <- a$normalization$info                            # Committed model parameters belong to this method alone.
    values <- e$values                                      # Check the reconstruction against the actual saved entry.
  }
  z$corrected <- identical(a$run$settings$artifact$layer, "corrected")
  z$observed <- as.numeric(raw[gene, barcode])              # Counts as they arrived in the original matrix.
  z$observed_n <- sum(raw[, barcode])                       # Keep the original denominator beside corrected depth.
  z$y <- as.numeric(counts[gene, barcode])                  # Actual input to the selected calculation.
  if (!identical(names(e$totals), colnames(counts))) return(unavailable("Depths are out of order. Refit this layer."))
  z$n <- unname(e$totals[[barcode]])                       # Use all measured RNA, regardless of feature selection.
  z$cells <- ncol(counts)
  z$features <- nrow(counts)
  z$gene_sum <- sum(counts[gene, ])                       # Read one sparse row across retained cells.
  z$total <- sum(e$totals)                                 # Grand total for the same retained count layer.
  if (!is.finite(z$n) || z$n <= 0 || !is.finite(z$total) || z$total <= 0)
    return(unavailable("Depth must be positive. Review zero-total cells before normalizing."))
  z$stored <- isTRUE(gene %in% rownames(values))           # Signed matrices may contain only PCA features.
  if (!is.null(values) && !identical(colnames(values), colnames(counts)))
    return(unavailable("This layer belongs to a different set or order of barcodes. Preview again."))

  if (method %in% pl_depth_methods) {
    # Order statistics show exactly which one or two observations determined the median.
    mid <- unique(c((z$cells + 1L) %/% 2L, z$cells %/% 2L + 1L))
    ranked <- sort(e$totals)                                # Preserve barcode names so users can identify those rows.
    z$middle <- ranked[mid]
    z$median <- mean(z$middle)
    z$fixed <- a$run$settings$target_fixed                  # Respect custom fixed targets, including non-default ones.
    # The square root changes only the curve. Use the active log target, even for a custom depth.
    z$target <- switch(method, target_fixed = z$fixed, target_median = z$median, freeman_tukey = e$target)
    if (method == "freeman_tukey" && !is.null(info$target) && !isTRUE(info$target == z$target))
      return(unavailable("The saved target differs from the active depth. Preview again."))
    if (length(z$target) != 1L || !is.finite(z$target) || z$target <= 0)
      return(unavailable("The selected target must be positive and finite."))
    z$share <- z$y / z$n                                    # Fraction of the cell's measured RNA assigned to this gene.
    z$scaled <- z$y * (z$target / z$n)                     # Match the multiplication order in pl_expression.
    z$log_value <- log1p(z$scaled)                          # Same observation and depth for both curves.
    z$value <- if (method == "freeman_tukey") pl_freeman_tukey(z$scaled) else z$log_value
  } else if (method == "scran") {
    factors <- info$scran$factors                            # Read actual fitted factors, never substitute depth.
    if (is.null(factors)) return(unavailable("Build a neighbor graph, then preview scran to estimate size factors."))
    if (!is.numeric(factors) || !identical(names(factors), colnames(counts)) ||
        any(!is.finite(factors) | factors <= 0) || abs(mean(factors) - 1) > 1e-10)
      return(unavailable("Every retained cell needs a matching positive, finite scran factor. Preview again."))
    z$factor <- unname(factors[[barcode]])                   # Match by barcode, never by an index from a different fit.
    z$library <- z$n / mean(e$totals)                       # Center both sets of divisors at arithmetic mean one.
    z$reference <- log1p(z$y / z$library)                    # This comparison isolates the change in divisor.
    z$value <- log1p(z$y / z$factor)
  } else {
    if (method == "pearson") {
      z$theta <- pl_or(info$theta, 100)                      # Matrix default. Independent of one-gene diagnostic edits.
      limit <- pl_or(info$clip, sqrt(z$cells))             # Saved clipping bound or the analytic calculation rule.
      # An illustrative entry uses the documented defaults. A recorded layer must supply its actual settings.
      if (!is.null(values) && (is.null(info$theta) || is.null(info$clip)))
        return(unavailable("The saved Pearson settings are incomplete. Preview again."))
      if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit <= 0)
        return(unavailable("The clipping limit must be positive."))
      z$bounds <- c(-limit, limit)
      z$share <- z$gene_sum / z$total                      # One gene fraction shared by all cells under the model.
      z$mu <- pl_shared_mean(z$y, z$n, z$share)             # Use the same arithmetic as Counts & models and PCA.
      if (z$mu == 0)
        return(unavailable("This gene has zero counts throughout. Its residual is undefined (0 / 0) and excluded from PCA."))
      z$floor <- 0                                          # No variance floor in the analytic method.
    } else {
      if (is.null(info$model_pars_fit))
        return(unavailable("Build a neighbor graph, then preview SCTransform v2 (SCT) to fit this count layer."))
      if (!gene %in% info$eligible_genes)
        return(unavailable("SCT returned no residual for this gene. Check the five-cell detection filter."))
      if (!gene %in% rownames(info$model_pars_fit) || !z$stored)
        return(unavailable("SCT evaluated this gene but its row was outside the saved feature set. Choose a selected gene."))
      # An unaffected entry could still match by accident if a missing bound or floor were ignored.
      if (!is.list(info$arguments) || !identical(info$solver, info$arguments$method))
        return(unavailable("SCT fitting arguments and the recorded solver must agree. Preview again."))
      if (!is.character(info$solver) || length(info$solver) != 1L || is.na(info$solver) || !nzchar(info$solver) ||
          !is.numeric(info$clip) || length(info$clip) != 2L || anyNA(info$clip) || info$clip[1] >= info$clip[2] ||
          !is.numeric(info$set_min_var) || length(info$set_min_var) != 1L ||
          !is.finite(info$set_min_var) || info$set_min_var < 0 ||
          !all(c("(Intercept)", "log_umi", "theta") %in% colnames(info$model_pars_fit)))
        return(unavailable("SCT parameters, variance floor, bounds or solver are incomplete. Preview again."))
      coefficients <- info$model_pars_fit[gene, ]          # Fitted coefficients are keyed by feature ID.
      z$intercept <- coefficients[["(Intercept)"]]
      z$slope <- coefficients[["log_umi"]]                 # The v2 covariate is log10 depth, with a natural-log link.
      z$theta <- coefficients[["theta"]]                   # An infinite theta is the Poisson limit.
      if (!is.finite(z$intercept) || !is.finite(z$slope))
        return(unavailable("SCT depth coefficients must be finite."))
      z$mu <- exp(z$intercept + z$slope * log10(z$n))
      z$floor <- info$set_min_var                            # The direct vst call resolves this floor from the data.
      z$bounds <- info$clip                                  # Read both bounds from the fitted package result.
      z$solver <- info$solver                                # Actual backend, including native fallback.
    }
    if (!is.numeric(z$theta) || length(z$theta) != 1L || is.na(z$theta) || z$theta <= 0)
      return(unavailable("Dispersion must be positive. Infinite dispersion gives the Poisson limit."))
    z$variance <- max(z$mu + z$mu^2 / z$theta, z$floor)    # Use the same variance as the saved transformation.
    if (!is.finite(z$variance) || z$variance <= 0) return(unavailable("The model variance is undefined."))
    z$residual <- (z$y - z$mu) / sqrt(z$variance)            # Signed distance from the expected count in SD units.
    z$value <- min(z$bounds[2], max(z$bounds[1], z$residual))
    z$clipped <- z$value != z$residual                       # Distinguish a changed value from one already at a bound.
  }
  if (!is.finite(z$value)) return(unavailable("The calculated value is not finite. Check the counts and parameters."))
  if (z$stored) {
    actual <- as.numeric(values[gene, barcode])              # A stale layer must not masquerade as this calculation.
    if (!is.finite(actual) || abs(actual - z$value) > 1e-8) {
      return(unavailable("The calculation differs from the saved input. Preview again before interpreting it."))
    }
    z$value <- actual                                        # Display the exact saved value after checking agreement.
  }
  z$available <- TRUE
  z
}
