# A descriptive, within-population regression on natural log input depth.
# X contains only the PCs used to build this graph. For cosine, project onto the unit sphere first.
pl_population_depth <- function(scores, graph, depth, strata, size) {
  fraction <- rep(NA_real_, length(size))                       # Missing or degenerate fits have no defined fraction.
  if (!any(size >= 3L)) return(fraction)                         # Two distinct depths fit any two points exactly.
  x <- scores[, seq_len(graph$settings$npcs), drop = FALSE]     # Ignore fitted PCs outside the graph.
  if (any(!is.finite(x))) stop("Graph scores must be finite.")
  if (identical(graph$settings$metric, "cosine")) {
    length_x <- sqrt(rowSums(x^2))                               # Repeat the unit-length convention in pl_knn.
    if (any(length_x == 0)) stop("Cosine scores need nonzero lengths.")
    x <- x / length_x
  }
  include <- which(!is.na(strata))                              # Require a source label for every requested field.
  index <- strata[include]                                      # Use the same cell order on both sides of the comparison.
  aggregate_rows <- function(y) rowsum(y, index, reorder = FALSE)
  center <- function(y) {
    # Shift by the first value in each stratum so repeated constants center to exactly zero.
    shifted <- y - y[match(index, index), , drop = FALSE]
    shifted - (aggregate_rows(shifted) / size)[index, , drop = FALSE]
  }
  d <- center(matrix(log(depth[include]), ncol = 1L))            # Centered log depths, one row per source.
  x <- center(x[include, , drop = FALSE])                       # Remove population and sample means separately.
  ss_d <- as.numeric(aggregate_rows(d^2))                       # Sum of squared deviations in log depth.
  ss_x <- as.numeric(aggregate_rows(rowSums(x^2)))               # Sum of squared PC deviations over all graph PCs.
  cross <- aggregate_rows(x * as.vector(d))                     # Dot product of log depth with each PC per stratum.
  valid <- size >= 3L & ss_d > 0 & ss_x > 0                     # Never claim zero association when undefined.
  # Sum squared fitted deviations, then divide by total squared deviations for each population.
  # Rotations and sign changes within this PC space leave both squared lengths invariant.
  fraction[valid] <- pmin(1, rowSums(cross[valid, , drop = FALSE]^2) / ss_d[valid] / ss_x[valid])
  fraction
}

# Compare a fixed set of observations across the same directed graph settings.
# Labels stay frozen. Target cells may come from any sample, as in the fitted graph.
pl_population_evidence <- function(before, after, gene, graph_before, graph_after, groups = NULL, samples = NULL) {
  ids <- before$run$retained                                    # Anchor the paired rows to the parent's barcode order.
  pl_check_ids(ids, "retained barcodes")
  n <- length(ids)
  if (!identical(before$source, after$source) || !identical(before$capture, after$capture) ||
      !identical(before$mask, after$mask) || !identical(ids, after$run$retained) ||
      !identical(before$expr$totals, after$expr$totals) || !identical(before$expr$counts, after$expr$counts))
    stop("Population comparisons require the same capture, cells and input counts.")
  depth <- before$expr$totals                                   # All measured RNA in the accepted input layer.
  if (!identical(names(depth), ids) || any(!is.finite(depth) | depth <= 0))
    stop("Input depths must be positive, finite and in retained barcode order.")
  validate <- function(a, g) {
    if (is.null(a$key) || !identical(a$key, g$fit_key) || !identical(ids, g$ids) ||
        !identical(ids, rownames(a$fit$scores)) || nrow(g$idx) != n || ncol(g$idx) != g$k ||
        g$settings$npcs > ncol(a$fit$scores))
      stop("Population evidence needs the matching graph, cell order and fitted scores.")
  }
  validate(before, graph_before)
  validate(after, graph_after)
  if (!identical(graph_before$settings, graph_after$settings) || graph_before$k != graph_after$k)
    stop("Use matching PCs, distance and neighbor counts before comparing populations.")
  # Allocate score and edge workspace only after checking the memory budget. Never densify the count matrix.
  mib <- as.double(n) * (512 + 96 * graph_before$settings$npcs + 32 * graph_before$k) / 2^20
  if (mib > pl_memory_limit()) stop("Population comparison exceeds the memory limit for these graphs.")

  align <- function(values, fallback) {
    if (is.null(values)) return(rep(fallback, n))                # An omitted field means no stratification on that axis.
    pl_check_ids(names(values), "metadata barcodes")
    x <- as.character(values[ids])                              # Missing rows stay unknown, never treated as their own label.
    x[!nzchar(trimws(x))] <- NA_character_
    x
  }
  group <- align(groups, "All cells")
  sample <- align(samples, "All samples")
  valid <- !is.na(group) & !is.na(sample)                       # Exclude incomplete source strata but retain all graph targets.
  # Encode observed pairs by integer indices. Concatenating labels could merge groups containing separators.
  pair <- match(group, unique(group)) + as.double(n) * (match(sample, unique(sample)) - 1)
  strata <- match(pair, unique(pair[valid]))                    # Consecutive IDs in first-observation order, NA if incomplete.
  first <- which(valid & !duplicated(strata))                   # Display each observed population × sample once.
  size <- tabulate(strata, nbins = length(first))
  total <- function(x) {
    if (!length(size)) return(integer())
    as.numeric(rowsum(as.numeric(x[valid]), strata[valid], reorder = FALSE))
  }

  raw <- before$run$raw                                         # Detection comes from imported counts even after correction.
  measured <- isTRUE(gene %in% rownames(raw))
  missing <- rep(NA_real_, length(size))                        # A missing gene cannot have a zero detection fraction.
  if (measured) {
    observed <- as.numeric(raw[gene, ids])                       # Materialize just one stable feature ID.
    if (any(!is.finite(observed) | observed < 0)) stop("Observed counts must be finite and nonnegative.")
    positive <- observed > 0
    detected <- total(positive)                                  # Number of sources with at least one observed count.
  } else detected <- missing

  summarize <- function(a, graph) {
    # The graph builder provides distinct, non-self targets per source. Preserve this direction and rank matrix.
    idx <- graph$idx
    same <- labelled <- marker <- missing
    if (!is.null(groups)) {
      targets <- matrix(group[idx], nrow = n)                   # Count labeled destinations only, including other samples.
      labelled <- total(rowSums(!is.na(targets)))
      same <- total(rowSums(targets == group, na.rm = TRUE))    # Number of directed links agreeing with the source label.
    }
    if (measured) {
      hits <- rowSums(matrix(positive[idx], nrow = n))           # Marker-positive neighbors of each source.
      marker <- total(positive * hits)                           # Count positive → positive directed links, one per source-target pair.
    }
    list(depth = pl_population_depth(a$fit$scores, graph, depth, strata, size),
         same = same, labelled = labelled, marker = marker)
  }
  left <- summarize(before, graph_before)
  right <- summarize(after, graph_after)
  # Return numerators and denominators, including zero denominators. Rates require a positive denominator.
  rows <- data.frame(group = group[first], sample = sample[first], cells = size, detected = detected,
                     depth_before = left$depth, depth_after = right$depth,
                     same_before = left$same, same_after = right$same,
                     labelled_before = left$labelled, labelled_after = right$labelled,
                     marker_before = left$marker, marker_after = right$marker,
                     marker_links = detected * graph_before$k)
  list(rows = rows, missing_groups = sum(is.na(group)), missing_samples = sum(is.na(sample)),
       measured = measured, in_before = isTRUE(gene %in% before$fit$genes), in_after = isTRUE(gene %in% after$fit$genes))
}
