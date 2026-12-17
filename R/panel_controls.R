# Phase 3B. All controls are proposed on the same measured rows and frozen cohort as the target.
# A positive gene-cell pair counts once even if its measured count exceeds one.
pl_panel_controls <- function(counts, panel, members, strata = NULL, draws = 5L, seed = 42L, tolerance = 0.1) {
  genes <- rownames(counts)                                  # Stable IDs avoid collisions between repeated symbols.
  ids <- colnames(counts)
  pl_check_ids(genes, "measured feature IDs")
  pl_check_ids(ids, "retained barcodes")
  pl_check_ids(panel, "panel feature IDs")                    # Forbid double counting a row.
  pl_check_ids(members, "reference members")
  if (!all(panel %in% genes)) stop("Select only measured feature IDs for panel controls.")
  if (!all(members %in% ids)) stop("Reference members must be retained barcodes.")
  draws <- pl_integer(draws, "Control draws")
  if (draws > 100L) stop("Request at most 100 control draws per strategy.")
  seed <- pl_integer(seed, "Control seed", 0L)
  if (length(tolerance) != 1L || !is.numeric(tolerance) || !is.finite(tolerance) ||
      tolerance < 0 || tolerance > 1) stop("Choose a matching tolerance from 0 to 1.")
  target <- which(genes %in% panel)                          # Canonical row order makes a set independent of click order.
  pool <- which(!genes %in% panel)                           # Matched controls can never recycle a target gene.
  k <- length(target)

  # Keep overall, inside and outside counts even when independent labels are provided.
  inside <- ids %in% members
  groups <- list(all = seq_along(ids), inside = which(inside), outside = which(!inside))
  labels <- NULL
  if (!is.null(strata)) {
    pl_check_ids(names(strata), "stratum label barcodes")
    label <- as.character(strata[ids])                        # Align by barcode before crossing with membership.
    if (anyNA(label) || any(!nzchar(trimws(label)))) stop("Supply labels for every retained cell or omit stratification.")
    labels <- unique(label)                                   # Keep label text separate from exportable diagnostics.
    names(labels) <- paste("label", seq_along(labels))
    key <- paste(ifelse(inside, "inside", "outside"), names(labels)[match(label, labels)])
    groups <- c(groups, split(seq_along(ids), key))           # Each observed label × membership combination is checked.
  }
  # Reserve sparse buffers, two gene × metric tables, ranked neighbors and per-draw diagnostics.
  n <- as.double(nrow(counts))
  p <- 2 * length(groups)
  mib <- pl_sparse_mib(counts) + (n * (24 * p + 80) + 16 * as.double(k)^2 +
                                  draws * (64 * k + 512 * p)) / 2^20
  if (mib > pl_memory_limit()) stop("Panel matching exceeds the memory budget. Use fewer genes, labels or draws.")
  values <- if (inherits(counts, "dgCMatrix")) counts@x else counts
  if (any(!is.finite(values)) || any(values < 0) || any(values != floor(values)) || sum(values) >= 2^53)
    stop("Panel controls require finite nonnegative whole counts with an exactly representable total.")

  # Build one pair of profiles per scope without expanding the entire sparse capture to a dense matrix.
  profile <- matrix(0, nrow(counts), p)
  for (j in seq_along(groups)) {
    x <- counts[, groups[[j]], drop = FALSE]
    profile[, 2L * j - 1L] <- Matrix::rowSums(x)               # Removed counts at equal panel size measure abundance.
    profile[, 2L * j] <- Matrix::rowSums(x > 0)                # Same genes × cells denominator for both panels.
  }
  wanted <- colSums(profile[target, , drop = FALSE])
  possible <- length(pool) >= k                              # Without enough distinct genes there is no candidate.
  max_in <- if (possible) sum(head(sort(profile[pool, 3L], decreasing = TRUE), k))
  impossible <- possible && max_in < wanted[3L] * (1 - tolerance)
  if (possible) {
    # At most k−1 genes can be used already. Keep the k closest plus all ties at the boundary.
    logged <- log1p(profile)
    nearest <- matrix(0L, k, k)
    distances <- matrix(0, k, k)
    boundary <- vector("list", k)
    capacity <- n + as.double(k)^2                            # Limit extra cached IDs to the reserved memory.
    distance <- function(j) {
      # The same sum of squared log1p gaps is used for ranking and uncached cutoff ties.
      d <- numeric(length(pool))
      for (col in seq_len(p)) d <- d + (logged[pool, col] - logged[target[j], col])^2
      d
    }
    for (j in seq_along(target)) {
      d <- distance(j)
      take <- head(order(d, method = "radix"), k)
      nearest[, j] <- pool[take]
      distances[, j] <- d[take]
      tied <- pool[d == distances[k, j]]                      # Include candidates beyond the kth matrix row.
      if (length(tied) <= capacity) {
        boundary[[j]] <- tied
        capacity <- capacity - length(tied)                   # Recompute overflow ties only if actually needed.
      }
    }
  }

  # Replay the worksheet stream before drawing any matched proposals. Uniform panels sample all
  # measured rows without replacement within a panel and can overlap the target by chance.
  propose_panels <- function() {
    # Restore the caller's RNG kind inside pl_with_seed, before it reinstates (or clears) the seed.
    kind <- RNGkind()
    on.exit(if (!identical(RNGkind(), kind)) do.call(RNGkind, as.list(kind)))
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    random <- replicate(draws, sample(genes, k, replace = FALSE), simplify = FALSE)
    propose <- function() {
      if (!possible) return(character())
      chosen <- integer(k)
      # Randomize target order so the same gene need not win every competition for a close counterpart.
      for (j in sample.int(k)) {
        eligible <- which(!nearest[, j] %in% chosen)
        best <- distances[eligible[1L], j]
        if (best == distances[k, j]) {
          tied <- boundary[[j]]                              # The nearest available distance hits the cutoff.
          if (is.null(tied)) tied <- pool[distance(j) == best]
          choices <- tied[!tied %in% chosen]                 # Draw from the complete set of unused ties.
        } else {
          choices <- nearest[eligible[distances[eligible, j] == best], j]
        }
        chosen[j] <- choices[sample.int(length(choices), 1L)] # Avoid sample()'s special case for a single ID.
      }
      genes[chosen]                                          # Each gene appears at most once in this panel.
    }
    matched <- replicate(draws, propose(), simplify = FALSE)
    c(random, matched)
  }
  panels <- pl_with_seed(seed, propose_panels())
  strategy <- rep(c("random", "matched"), each = draws)
  names(panels) <- paste0(strategy, seq_len(draws))
  # Count repeated sets once per strategy irrespective of their drawing order.
  sets <- lapply(panels, function(x) sort.int(match(x, genes)))
  repeated <- c(duplicated(sets[seq_len(draws)]), duplicated(sets[draws + seq_len(draws)]))
  summary <- balance <- vector("list", length(panels))
  for (i in seq_along(panels)) {
    id <- names(panels)[i]
    available <- length(sets[[i]]) == k
    actual <- if (available) colSums(profile[sets[[i]], , drop = FALSE]) else rep(NA_real_, p)
    # Require every aggregate within its target-relative tolerance. When the target is zero only zero passes.
    delta <- abs(actual - wanted)
    within <- delta <= tolerance * wanted
    error <- delta / pmax(wanted, 1)                         # Zero targets report the absolute excess in count units.
    matched <- strategy[i] == "matched" && available && all(within)
    reason <- if (strategy[i] == "random") "Uniform size control only. Target overlap allowed." else
      if (!possible) "Impossible. Too few other measured genes for a disjoint panel." else
      if (impossible) "Impossible. Even the largest disjoint removal inside the group falls short." else
      if (!matched) "Outside tolerance. A greedy search cannot rule out other matches." else
      "Within tolerance on every checked panel total."
    # Anonymous scopes keep entered labels out of the balance table and status strings.
    balance[[i]] <- data.frame(id = id, scope = rep(names(groups), each = 2L),
      metric = rep(c("counts", "detected"), length(groups)), cells = rep(lengths(groups), each = 2L),
      target = wanted, actual = actual, error = error, within = within, row.names = NULL)
    # Report the numerator and denominator of each comparison, including failed proposals.
    summary[[i]] <- data.frame(id = id, strategy = strategy[i], matched = matched,
      repeated = available && repeated[i], overlap = sum(sets[[i]] %in% target),
      target_in = wanted[3L], removed_in = actual[3L], target_out = wanted[5L], removed_out = actual[5L],
      target_detected = wanted[2L], detected = actual[2L], target_total = wanted[1L], removed_total = actual[1L],
      max_in = if (possible) max_in else NA_real_, max_error = max(error), reason = reason)
  }
  list(summary = do.call(rbind, summary), panels = panels, balance = do.call(rbind, balance), labels = labels)
}
