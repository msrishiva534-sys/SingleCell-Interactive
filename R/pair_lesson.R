# Inspect two cells on an existing graph and, optionally, its fitted UMAP. Nothing is refitted here.
pl_pair_lesson <- function(g, scores, a, b, u = NULL) {
  ids <- g$ids                                                # The original row order breaks equal-distance ties.
  pl_check_ids(ids, "graph barcodes")
  if (length(a) != 1L || length(b) != 1L || !is.character(a) || !is.character(b) ||
      !a %in% ids || !b %in% ids || a == b)
    stop("Choose two different barcodes from this graph.")
  i <- match(a, ids)
  j <- match(b, ids)

  # pl_pair aligns the scores by barcode, so a shuffled score table is safe only with unique, complete IDs.
  pl_check_ids(rownames(scores), "PCA barcodes")
  pcs <- pl_integer(g$settings$npcs, "Graph PCs")
  if (!setequal(rownames(scores), ids) || ncol(scores) < pcs)
    stop("Use the same cells and fitted PCs as the graph.")
  x <- as.matrix(scores[, seq_len(pcs), drop = FALSE])       # Only the applied PCs contribute to the distance.
  if (!is.numeric(x) || any(!is.finite(x))) stop("The graph PCs need finite numeric scores.")
  if (is.null(colnames(x))) colnames(x) <- paste0("PC", seq_len(pcs))
  if (g$metric == "cosine" && any(rowSums(x^2) == 0)) stop("Cosine distance needs nonzero PC vectors.")

  m <- pl_pair(g, x, a, b)                                   # Reuse the graph lesson's per-PC gaps, rank and weights.
  d <- g$dist[i, ]                                           # The saved list excludes self but keeps distinct duplicates.
  m$nearest <- min(d)                                        # A coincident neighbor may be closer than the fitted offset.
  m$weight_sum <- g$weight_sums[[a]]                         # Actual sum of outgoing weights before symmetrization.
  m$target_sum <- g$target_sum                               # uwot received k neighbors plus the self column.
  if (any(!is.finite(c(d, m$distance, m$rho, m$sigma, m$weight_sum, m$target_sum, m$graph))) ||
      any(d < 0) || m$rho < 0 || m$sigma <= 0 || m$weight_sum < 0 || m$target_sum <= 0)
    stop("Use a graph with finite distances, weights and positive local scales.")
  m$min_sum <- sum(d <= m$rho)                               # Each listed neighbor this close contributes one for any scale.
  m$kernel <- exp(-max(0, m$distance - m$rho) / m$sigma)    # Evaluate the formula even when b missed a's cutoff.
  m$reverse_in_list <- i %in% g$idx[j, ]                     # Reverse membership is decided by b's own neighbor list.
  if (!isTRUE(abs(m$directed - g$W[i, j]) <= 1e-8 && abs(m$union - m$graph) <= 1e-8))
    stop("These PC distances and directed weights disagree with the saved graph. Rebuild the graph.")
  if (is.null(u)) return(m)                                 # The graph explanation also works before a map exists.

  y <- u$coords                                              # Use all fitted map axes, independent of camera position.
  if (!identical(u$ids, ids) || !identical(rownames(y), ids))
    stop("Use a map with the same ordered barcodes as the graph.")
  if (!is.matrix(y) || !is.numeric(y) || any(!is.finite(y)) || !ncol(y) %in% 2:3 ||
      !isTRUE(u$dims == ncol(y)))
    stop("Use a fitted map with two or three finite coordinates per cell.")
  ab <- u$ab                                                 # uwot:::find_ab_params returns a and b in that order.
  if (!is.numeric(ab) || length(ab) != 2L || any(!is.finite(ab)) || any(ab <= 0) ||
      (!is.null(names(ab)) && !identical(names(ab), c("a", "b"))))
    stop("Use the positive curve parameters a and b from the fitted map.")
  cut <- u$prune_cut
  if (!is.numeric(cut) || length(cut) != 1L || !is.finite(cut) || cut < 0)
    stop("Use the layout pruning cutoff from the fitted map.")

  distance <- sqrt(rowSums(sweep(y, 2L, y[i, ], "-")^2))     # Euclidean distance on the map, even for a cosine graph.
  if (any(!is.finite(distance))) stop("Map distances exceed the finite numeric range.")
  distance[i] <- Inf                                         # Exclude only the source, preserving any coincident other cell.
  m$map_distance <- distance[[j]]
  m$map_rank <- match(j, order(distance, seq_along(ids)))    # Rank among all other cells, including those outside k.
  m$affinity <- 1 / (1 + ab[[1L]] * m$map_distance^(2 * ab[[2L]]))
  m$pruned <- m$graph > 0 && m$graph < cut                   # Only a positive edge can be dropped for layout optimization.
  m
}
