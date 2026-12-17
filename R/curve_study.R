# One immutable panel, two nested orders. The endpoint already has Phase 3B controls.
pl_curve_plan <- function(a, genes, example, alternative, seed) {
  if (!is.character(alternative) || length(alternative) != 1L || !alternative %in% c("reverse", "shuffle"))
    stop("Choose reverse or shuffle as the second removal order.")
  n <- length(genes)                                          # Include every requested ID or refuse the scan.
  if (n > 42L) stop("Use at most 42 genes for a curve, or turn off the curve for a larger panel.")
  paths <- 2 * (n + 1)                                       # Both orders include step zero.
  series <- if (example) 4 else 2                             # Ward distances are limited to the small public example.
  cells <- as.double(length(a$run$retained))
  # Bound even the extreme case of a separate candidate cluster per cell. Allow for joining and export.
  mib <- pl_sparse_mib(a$expr$counts) + paths * series * (32768 + cells * 768) / 2^20
  if (mib > pl_memory_limit()) stop("Curve exceeds the memory budget. Use fewer genes or run the endpoint alone.")
  shuffle <- function() {
    kinds <- RNGkind()                                        # Keep the caller's random stream and generator choices.
    on.exit(if (!identical(RNGkind(), kinds)) do.call(RNGkind, as.list(kinds)))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    sample(genes, n, replace = FALSE)                         # Draw once, then take progressively longer prefixes.
  }
  other <- if (alternative == "reverse") rev(genes) else pl_with_seed(seed, shuffle())
  list(alternative = alternative, orders = setNames(list(genes, other), c("given", alternative)),
       shuffle_seed = if (alternative == "shuffle") seed, identical_orders = identical(genes, other))
}

# Select by Jaccard only. Two tied groups can have different numerators and denominators.
pl_curve_matches <- function(reference, trial, group) {
  m <- pl_withhold_matches(reference, trial, group)            # Include disjoint candidates and every tied best group.
  m$recovery <- m$shared / m$n_before                         # Fraction of the frozen members found together.
  m$purity <- m$shared / m$n_after                            # Fraction of this candidate drawn from the frozen group.
  m
}

# Refit each prefix from the accepted layer. Retain assignments and summaries, never a list of PCA fits.
pl_curve_scan <- function(a, graph, partition, initial, original, trial, group, plan, repeat_seed) {
  ids <- a$run$retained                                       # Preserve capture order, even when labels change.
  reference <- original$partition$membership
  members <- ids[reference[ids] == group]                     # Same reference cells for both seeds and both cuts.
  cuts <- if (length(initial)) unique(c(5L, length(unique(reference)))) else integer()
  models <- c(paste("Leiden", c(partition$seed, repeat_seed)), if (length(cuts)) paste("Ward", cuts))
  n <- length(plan$orders$given)
  size <- length(models) * (n + 1L) * length(plan$orders)
  cells <- matrix(NA_character_, length(ids), size, dimnames = list(ids, paste0("fit", seq_len(size))))
  rows <- vector("list", size)                                 # A key links all candidates to one assignment column.
  warnings <- list()                                          # Keep potentially identifying messages local.
  k <- 0L
  for (path in names(plan$orders)) {
    genes <- plan$orders[[path]]                              # Never let a new draft change the stored order.
    previous <- list()                                        # Adjacent changes must stay within a path and method.
    for (step in 0:n) {
      # Step zero and the full set are identical inputs in both orders. Use their actual saved results.
      fit <- if (!step) original else if (step == n) trial else tryCatch(
        pl_withhold_refit(a, graph, partition, c(initial, head(genes, step))),
        error = function(e) stop("Curve ", path, " step ", step, " (", genes[step], ") failed. ", conditionMessage(e)))
      links <- pl_link_changes(original$graph, fit$graph)     # Directed retention always uses the same denominator.
      alt <- pl_leiden(fit$graph, partition$resolution, repeat_seed, partition$n_iterations, partition$beta)
      groups <- list(fit$partition$membership, alt$membership)
      if (length(cuts)) {
        # Both cuts use one Euclidean Ward.D2 tree. Fix their sizes before the first omission.
        tree <- stats::hclust(stats::dist(fit$scores), method = "ward.D2")
        groups <- c(groups, lapply(cuts, function(cut) stats::cutree(tree, k = cut)))
      }
      if (length(fit$info$warnings)) warnings[[paste(path, step)]] <- fit$info$warnings
      for (j in seq_along(groups)) {
        m <- pl_curve_matches(reference, groups[[j]], group)
        labels <- as.character(groups[[j]][ids])              # Align assignments by barcode before storing them.
        k <- k + 1L
        cells[, k] <- labels
        best <- m$after[m$best]
        now <- if (length(best) == 1L) ids[labels == best]     # A tie cannot define a unique transition.
        prior <- previous[[models[j]]]
        unique_pair <- length(now) > 0L && length(prior) > 0L
        previous[models[j]] <- list(now)                     # Keep a missing value after a tie, never bridge across it.
        rows[[k]] <- data.frame(key = colnames(cells)[k], path = path, step = step,
          gene = if (step) genes[step] else NA_character_, model = models[j], groups = nrow(m),
          inside = sum(fit$totals[members]), outside = sum(fit$totals[!ids %in% members]),
          links = links$kept, links_in = sum(links$rows$kept[links$rows$barcode %in% members]),
          target = pl_or(fit$target, NA_real_), pca_genes = length(fit$genes),
          pca_solver = pl_or(fit$info$pca$solver, a$fit$solver), warnings = length(fit$info$warnings),
          entered = if (unique_pair) ifelse(m$best, length(setdiff(now, prior)), NA_integer_) else NA_integer_,
          exited = if (unique_pair) ifelse(m$best, length(setdiff(prior, now)), NA_integer_) else NA_integer_,
          m, row.names = NULL)
      }
    }
  }
  plan$ward_cuts <- cuts                                     # Record the fixed cuts and RNG settings beside the order.
  plan$repeat_seed <- repeat_seed
  plan$ward_method <- if (length(cuts)) "Euclidean PC scores / ward.D2"
  list(scores = do.call(rbind, rows), cells = cells, plan = plan, warnings = warnings)
}
