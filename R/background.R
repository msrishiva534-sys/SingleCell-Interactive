# Ambient RNA: what fell into the bags from the floor?
#
# Biological question: "How much of this bag's RNA came from the surrounding fluid?"
# Two separate quantities (p.14-16):
#   1. the background PROFILE - which genes the loose RNA contains, pooled over
#      low-count droplets (SoupX estimateSoup default range (0, 100), endpoints excluded);
#   2. the contamination FRACTION - how much of a cell group's counts came from it,
#      inferred from a marker the group is assumed not to own.

soup_profile <- function(totals, gene_counts, range = c(0, 100)) {
  selected <- names(totals)[totals > range[1] & totals < range[2]]
  m <- as.matrix(gene_counts[, intersect(selected, colnames(gene_counts)), drop = FALSE])
  ids <- if ("feature_id" %in% names(gene_counts)) gene_counts$feature_id else rownames(gene_counts)
  gene_sums <- stats::setNames(rowSums(m), ids)
  pooled_total <- sum(totals[selected])
  # Pool before dividing so a droplet with more counts contributes more evidence.
  list(selected = selected, pooled_total = pooled_total, gene_sums = gene_sums,
       share = gene_sums / pooled_total)
}

estimate_contamination <- function(observed_marker, owned_marker, marker_share, group_total) {
  if (!is.finite(marker_share) || marker_share <= 0) {
    stop("A marker absent from the background cannot support this calculation (marker share is 0).")
  }
  attributed <- observed_marker - owned_marker
  background_total <- attributed / marker_share
  list(attributed = attributed, background_total = background_total,
       fraction = background_total / group_total)
}
