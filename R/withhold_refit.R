# Strict refit on the already accepted count layer. Neither imported rows nor QC decisions are edited.
# Only the teaching example supplies multiple omitted IDs (the initial PPBP and PF4 exclusion).
pl_withhold_refit <- function(a, graph, partition, omit) {
  x <- a$expr$counts                                         # Use accepted corrections, never a signed or logged matrix.
  ids <- a$run$retained                                      # Fix the cohort before any new totals are computed.
  pl_check_ids(ids, "retained barcodes")
  pl_check_ids(rownames(x), "measured feature IDs")
  pl_check_ids(omit, "feature IDs to withhold")             # Reject duplicate IDs instead of subtracting a row twice.
  if (!all(omit %in% rownames(x))) stop("Choose a measured feature ID from this capture.")
  if (is.null(a$key) || !identical(graph$fit_key, a$key) || !identical(graph$ids, ids) ||
      !identical(colnames(x), ids) || !identical(rownames(a$fit$scores), ids))
    stop("The graph, PCA and accepted counts must refer to the same fitted cells in order.")
  if (!identical(partition$ids, ids) || !identical(names(partition$membership), ids) ||
      anyNA(partition$membership) || !identical(partition$objective, "modularity"))
    stop("Choose a completed Leiden partition for this graph and its retained cells.")
  if (!identical(partition$backend, paste("igraph", pl_pkg_version("igraph"), "cluster_leiden")))
    stop("The Leiden backend changed. Refit the reference partition before withholding.")
  method <- a$expr$method
  if (!isTRUE(method %in% c("target_fixed", "target_median", "pearson", "scran", "sct")))
    stop("Choose a supported normalization method before withholding.")
  prior <- a$normalization$info
  rule <- pl_or(prior$feature_rule, "deviance")               # The parent may have inherited its mask from SCT.
  if (!isTRUE(rule %in% c("deviance", "sct_residual_variance")))
    stop("The parent feature rule is unavailable for strict refitting. Choose a count-deviance or SCT fit.")
  # Budget the original sparse input, reduced sparse work buffers, scores and returned graph together.
  npc <- ncol(a$fit$scores)                                  # Preserve effective fitted PCs even when the graph uses fewer.
  cells <- as.double(length(ids))
  mib <- pl_sparse_mib(x) + cells * (24 * npc + 160 * graph$k) / 2^20
  if (mib > pl_memory_limit())
    stop(sprintf("Withholding needs about %.1f MiB. Use a compatible smaller fit or raise the memory limit.", mib))
  keep <- !rownames(x) %in% omit                             # Remove rows even when they never entered the old PCA.
  counts <- x[keep, , drop = FALSE]                          # No downstream solver can see the withheld values.
  totals <- Matrix::colSums(counts)                          # Include every remaining measured gene, not just PCA features.
  empty <- ids[totals <= 0]
  if (length(empty)) stop("Withholding leaves zero counts in ", length(empty), " retained cell(s): ",
    paste(head(empty, 8L), collapse = ", "), if (length(empty) > 8L) " and others",
    ". Choose another feature. No cells were removed.")
  if (nrow(counts) < npc) stop("Too few remaining genes for the fitted PC rank. Fit fewer PCs before comparing.")

  n <- a$settings$n                                         # Keep the requested feature budget, including all cutoff ties.
  seed <- a$fit$seed                                        # Reuse the applied seed rather than a draft UI value.
  theta <- prior$theta
  if (method == "pearson" && (is.null(theta) || !isTRUE(prior$clip == sqrt(cells))))
    stop("The saved Pearson settings cannot be reproduced. Refit using the standard clipping rule.")
  notes <- warnings <- character()
  # Use the same package calls as Normalize. Keep solver diagnostics available to the researcher.
  transform <- function(kind, genes) withCallingHandlers(
    pl_trial_layer(counts, genes, kind, a$expr$target, n, a$expr$target, theta, seed),
    warning = function(w) warnings <<- unique(c(warnings, conditionMessage(w))),
    message = function(m) notes <<- unique(c(notes, conditionMessage(m))))
  mask_solver <- NULL
  if (method == "sct" || rule == "sct_residual_variance") {
    # Refit the v2 ranking even if a later normalization inherited the parent SCT feature list.
    layer <- transform("sct", character())
    mask_solver <- layer$info$solver
    rule <- "sct_residual_variance"
    if (method != "sct") {
      genes <- layer$genes                                  # Keep only the newly selected IDs before the next fit.
      layer <- NULL                                         # Release the temporary residual layer before transforming.
      layer <- transform(method, genes)
    }
  } else {
    ranking <- pl_feature_scores(counts, totals, n)          # Re-estimate shares and binomial deviance on valid counts.
    layer <- transform(method, ranking$gene[ranking$selected])
  }
  if (!is.null(prior$solver) && !identical(prior$solver, layer$info$solver))
    stop("Normalization backend changed from ", prior$solver, " to ", layer$info$solver,
         ". Refit the parent in this environment before comparing.")
  fit <- pl_fit_layer(layer$values, layer$genes, npc, a$settings$scale, seed)
  if (ncol(fit$scores) != npc || graph$settings$npcs > npc)
    stop("The refit lost PCA rank. Use fewer fitted and graph PCs on both sides before comparing.")
  if (!is.null(a$fit$solver) && !identical(a$fit$solver, fit$solver))
    warnings <- c(warnings, paste("PCA solver changed from", a$fit$solver, "to", fit$solver))
  info <- layer$info[c("solver", "versions", "seed")]         # Avoid copying model matrices or dense residuals into history.
  info$feature_rule <- rule
  info$mask_solver <- mask_solver
  info$theta <- layer$info$theta
  info$clip <- layer$info$clip
  info$warnings <- warnings
  info$messages <- notes
  info$pca <- list(requested = npc, fitted = ncol(fit$scores), solver = fit$solver,
                   dropped = fit$dropped, seed = fit$seed)
  target <- if (method %in% c("target_fixed", "target_median")) layer$target
  layer <- NULL                                             # Free the transformed values before computing neighbors.

  key <- pl_hash("strict-withhold-v1", a$key, omit, fit$scores)
  s <- graph$settings                                       # Preserve applied PCs, requested k and distance rule.
  rebuilt <- pl_graph(fit$scores, s$npcs, s$k, s$metric, fit_key = key)
  if (!identical(rebuilt$search, graph$search) || rebuilt$k != graph$k || !identical(rebuilt$ids, ids))
    stop("The graph search, effective neighbor count or cell order changed. Rebuild the parent graph.")
  # The fuzzy graph enters Leiden. UMAP coordinates and camera state never enter this calculation.
  groups <- pl_leiden(rebuilt, partition$resolution, partition$seed, partition$n_iterations, partition$beta)
  list(totals = totals, target = target, genes = fit$genes, scores = fit$scores, graph = rebuilt,
       partition = groups, info = info, method = method, omitted = omit)
}
