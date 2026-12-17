# Paired comparisons use biological IDs within one capture. The caller verifies capture and graph ownership.
# Work on directed neighbor lists. The symmetric Leiden weights cannot tell us who picked whom.
pl_link_changes <- function(before, after) {
  # Reserve row summaries, index maps, result lists and their temporary link buffers.
  n <- as.double(length(before$ids)) + length(after$ids)
  links <- as.double(length(before$idx)) + length(after$idx)
  if ((1024 * n + 64 * links) / 2^20 > pl_memory_limit())
    stop("Link comparison exceeds the memory limit. Compare smaller graphs or use fewer neighbors.")

  # A valid graph has one distinct set of other cells per row, even for tied distances.
  check <- function(g) {
    pl_check_ids(g$ids, "graph barcodes")
    idx <- g$idx
    if (!is.matrix(idx) || !is.numeric(idx) || nrow(idx) != length(g$ids) ||
        ncol(idx) != pl_integer(g$k, "Neighbor count") || ncol(idx) >= nrow(idx) ||
        any(!is.finite(idx)) || any(idx < 1 | idx > nrow(idx) | idx != floor(idx)))
      stop("Neighbor indices must point to valid graph rows.")
    # Check every source before excluding unmatched cells, so corruption cannot pass unnoticed.
    for (i in seq_len(nrow(idx))) {
      row <- idx[i, ]
      if (anyDuplicated(row) || i %in% row) stop("Neighbors must be distinct and exclude the source cell.")
    }
  }
  check(before)
  check(after)
  ids <- intersect(before$ids, after$ids)                       # Preserve the baseline order of shared sources.
  a <- match(ids, before$ids)                                   # Same barcode, possibly different row positions.
  b <- match(ids, after$ids)
  map_a <- match(before$ids, ids)                              # A missing destination belongs to the cohort change.
  map_b <- match(after$ids, ids)
  retained <- lost <- gained <- stats::setNames(vector("list", length(ids)), ids)
  # Intersect within each source. A → B and B → A are two different directed links.
  for (i in seq_along(ids)) {
    old <- map_a[before$idx[a[i], ]]
    new <- map_b[after$idx[b[i], ]]
    old <- old[!is.na(old)]                                   # Require both endpoints in both cohorts.
    new <- new[!is.na(new)]
    keep <- old %in% new                                       # Ignore neighbor rank, preserving order for display.
    retained[[i]] <- ids[old[keep]]
    lost[[i]] <- ids[old[!keep]]
    gained[[i]] <- ids[new[!new %in% old]]
  }
  kept <- lengths(retained)
  rows <- data.frame(barcode = ids, kept = kept, before = kept + lengths(lost),
                     after = kept + lengths(gained), row.names = NULL)
  # Divide totals only after counting all eligible links. Row denominators can differ after exclusions.
  list(rows = rows, kept = sum(kept), links = sum(rows$before), after_links = sum(rows$after),
       retained = retained, lost = lost, gained = gained,
       only_before = before$ids[is.na(map_a)], only_after = after$ids[is.na(map_b)])
}

# Compare named membership vectors on their shared cells. Show every nonempty intersection, including ties.
pl_group_changes <- function(before, after) {
  # A dense clusters-by-clusters table can be quadratic if each cell forms a singleton.
  n <- as.double(length(before)) + length(after)
  if (1024 * n / 2^20 > pl_memory_limit()) stop("Partition comparison exceeds the memory limit.")
  check <- function(m) {
    if (!length(m) || !is.atomic(m) || !is.null(dim(m))) stop("Choose a recorded partition with membership IDs.")
    pl_check_ids(names(m), "membership barcodes")
    if (anyNA(m) || any(!nzchar(trimws(as.character(m))))) stop("Every barcode needs a cluster membership.")
  }
  check(before)
  check(after)
  common <- intersect(names(before), names(after))
  a <- as.character(before[common])                           # Compare the same cell on both sides.
  b <- as.character(after[common])                            # Preserve text labels while dropping unused factor levels.
  left <- unique(a)
  right <- unique(b)
  i <- match(a, left)                                         # Independent group indices prevent name-based matching.
  j <- match(b, right)
  sizes_a <- tabulate(i, length(left))                        # Group sizes in the shared cohort only.
  sizes_b <- tabulate(j, length(right))

  # Sort paired integer indices. Each run of equal pairs describes one observed intersection.
  ord <- order(i, j, method = "radix")
  i <- i[ord]
  j <- j[ord]
  start <- if (length(ord)) which(c(TRUE, diff(i) != 0L | diff(j) != 0L)) else integer()
  shared <- diff(c(start, length(ord) + 1L))                  # Distance to the next start counts members.
  i <- i[start]
  j <- j[start]
  union_size <- sizes_a[i] + sizes_b[j] - shared             # Count common members once in each union.
  jac <- shared / union_size
  split <- tabulate(i, length(left))[i] > 1L                 # One reference group contributes to several trial groups.
  merge <- tabulate(j, length(right))[j] > 1L                # Several reference groups contribute to a trial group.
  ranked <- order(i, -jac, method = "radix")                  # Highest Jaccard value first within each reference group.
  top <- ranked[!duplicated(i[ranked])]
  best <- jac == jac[top][i]                                 # Mark every equally good match.
  tied <- best & tabulate(i[best], length(left))[i] > 1L
  pairs <- data.frame(before = left[i], after = right[j], n_before = sizes_a[i], n_after = sizes_b[j],
                      shared = shared, union = union_size, jaccard = jac, split = split, merge = merge,
                      best = best, tied = tied)

  # Hubert and Arabie (1985), doi.org/10.1007/BF01908075. Count unordered cell pairs in each group.
  together <- function(sizes) sum(choose(sizes, 2))
  count_a <- together(sizes_a)                               # Pairs grouped together in the reference.
  count_b <- together(sizes_b)                               # Pairs grouped together in the trial.
  possible <- choose(length(common), 2)
  ari <- NA_real_                                            # No agreement statistic if no pairs or no variation.
  if (possible > 0) {
    expected <- (count_a / possible) * count_b               # Expected shared pairs if labels permute at fixed sizes.
    range <- (count_a + count_b) / 2 - expected
    if (range > 0) ari <- (together(shared) - expected) / range
  }
  only_before <- setdiff(names(before), common)
  only_after <- setdiff(names(after), common)
  list(pairs = pairs, common = common, only_before = only_before, only_after = only_after, ari = ari,
       renaming_only = length(common) > 0 && !length(only_before) && !length(only_after) && !any(split | merge))
}

# Vary only the Leiden seed on the same weighted graph. One repeat illustrates sensitivity at this setting.
pl_seed_check <- function(graph, partition) {
  if (!is.list(partition) || !length(partition$membership) || !identical(partition$objective, "modularity"))
    stop("Choose a recorded Leiden modularity partition before repeating it.")
  pl_check_ids(graph$ids, "graph barcodes")
  pl_check_ids(names(partition$membership), "partition barcodes")
  if (!identical(graph$ids, partition$ids) || !setequal(graph$ids, names(partition$membership)))
    stop("The saved partition and graph must cover the same barcodes.")
  if (!identical(partition$backend, paste("igraph", pl_pkg_version("igraph"), "cluster_leiden")))
    stop("The recorded Leiden backend differs from the installed version. Refit before checking seed variation.")
  # Budget the graph conversion and membership comparison before invoking the production solver.
  if ((2048 * length(graph$ids) + 128 * as.double(Matrix::nnzero(graph$G))) / 2^20 > pl_memory_limit())
    stop("Repeating this partition exceeds the memory limit.")
  seed <- pl_integer(partition$seed, "Leiden seed", 0L)
  next_seed <- if (seed == .Machine$integer.max) 0L else seed + 1L
  other <- pl_leiden(graph, resolution = partition$resolution, seed = next_seed,
                     n_iterations = partition$n_iterations, beta = partition$beta)
  x <- pl_group_changes(partition$membership, other$membership)
  list(seed = seed, repeat_seed = next_seed, ari = x$ari, groups = length(unique(partition$membership)),
       repeat_groups = length(other$sizes))
}
