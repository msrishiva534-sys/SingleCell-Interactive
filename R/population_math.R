# The group is defined by observed cell IDs, never by the positions of points on a map.
# Keep enough identity to reject a selection after an upload, QC edit or count correction.
pl_group_source <- function(r) {
  pl_hash(r$settings$capture, r$retained, r$settings$artifact$fingerprint, r$settings$population)
}

# Check the entire request before selecting anything. Store IDs in original column order.
pl_cell_group <- function(r, ids, label, from, genes = character()) {
  if (!is.character(ids) || !length(ids) || anyNA(ids) || anyDuplicated(ids) || !all(ids %in% r$retained))
    stop("Select distinct cells that passed quality control in this analysis.")
  list(ids = r$retained[r$retained %in% ids], label = label, from = from,
       genes = unique(as.character(genes)), source = pl_group_source(r))
}

pl_check_group <- function(r, group) {
  if (!length(group$ids)) stop("Highlight cells on UMAP or a histogram first.")
  if (!identical(group$source, pl_group_source(r)) || anyDuplicated(group$ids) ||
      !all(group$ids %in% r$retained))
    stop("This group belongs to an earlier set of cells. Select it again in the current run.")
  group
}

# All study tools use the same barcode sets. A union includes each cell exactly once.
pl_scope_group <- function(r, scope, focus, saved) {
  if (identical(scope,"all")) return(NULL)
  take <- function(g) pl_check_group(r,g)
  if (identical(scope,"focus")) return(take(focus))
  if (!isTRUE(scope %in% c("a","b","both"))) stop("Choose which cells to include.")
  if (scope!="both") return(take(saved[[scope]]))
  pl_union_groups(r,take(saved$a),take(saved$b),"Saved A and B together")
}

pl_union_groups <- function(r, a, b, label) {
  a <- pl_check_group(r,a)
  b <- pl_check_group(r,b)
  pl_cell_group(r,union(a$ids,b$ids),label,"union",union(a$genes,b$genes))
}

# Two lists must be disjoint. Only an explicit choice of the rest uses the complement of A.
pl_group_comparison <- function(r, first, second = NULL) {
  a <- pl_check_group(r, first)$ids
  b <- if (is.null(second)) setdiff(r$retained, a) else pl_check_group(r, second)$ids
  if (!length(b)) stop("Group A contains every retained cell. Select a smaller group.")
  overlap <- length(intersect(a, b))
  if (overlap) stop(overlap, " cells are in both groups. Choose two groups that do not overlap.")
  excluded <- union(first$genes, second$genes)
  list(a = a, b = b, run = r$id, exclude = excluded,
       omitted = length(r$retained) - length(a) - length(b),
       key = paste0("de-set-", pl_hash(r$id, first, second)),
       origin = "Selected cells", question = paste(first$label, "versus",
         if (is.null(second)) "all other retained cells" else second$label))
}

# A detection always refers to a measured UMI, even when the display uses a corrected layer.
# Use the unique feature ID. Duplicate display names must not silently merge different rows.
pl_detection_groups <- function(r, gene, threshold) {
  if (!identical(r$settings$units, "umi") || identical(r$settings$correction, "yes"))
    stop("This comparison needs original UMI counts. Check the measurement and correction history in Open my data.")
  if (!isTRUE(gene %in% rownames(r$raw))) stop("Choose a measured gene by name or ID.")
  cutoff <- pl_integer(threshold, "Minimum original UMIs for group A")
  ids <- r$retained
  # Extract just one row of the sparse original matrix. Implicit zeros are observations too.
  y <- as.numeric(r$raw[gene, ids, drop = FALSE])
  if (any(!is.finite(y) | y < 0 | y != floor(y))) stop("Detection needs whole, nonnegative original counts.")
  a <- ids[y >= cutoff]
  b <- ids[y == 0]
  if (!length(a)) stop("No retained cells reach that count. Lower the minimum or choose another gene.")
  if (!length(b)) stop("Every retained cell has a count for this gene. Choose a gene with some zeros.")
  name <- r$features$name[match(gene,r$features$feature_id)]
  label <- if (!isTRUE(nzchar(name, keepNA=TRUE)) || identical(name,gene)) gene else paste0(name," (",gene,")")
  # Counts below a higher threshold do not become zeros. They stay visible as omitted observations.
  list(a = a, b = b, run = r$id, gate = gene, label = label, cutoff = cutoff, exclude = gene,
       omitted = length(ids) - length(a) - length(b), origin = "Original UMI detection",
       key = paste0("de-gene-", pl_hash(r$id,r$settings$capture,gene,cutoff,a,b)),
       question = paste0(label, " · A ≥ ", cutoff, " original UMI", if (cutoff > 1L) "s", " · B = 0"))
}

# Use the exact vector used to draw the bars. Displayed member lists may be shortened
# and a comma in a barcode cannot safely be decoded from comma-separated text.
pl_cell_bins <- function(values, breaks) {
  bins <- hist_bins(values, breaks)
  attr(bins, "measurements") <- values
  bins
}

pl_bin_ids <- function(bins, x) {
  bar <- bin_at(bins, x)
  if (is.null(bar)) return(character())
  v <- attr(bins, "measurements")
  # Match hist_bins exactly. Only the rightmost bar contains its upper limit.
  inside <- v >= bar$lower & (v < bar$upper | (bar$upper == max(bins$upper) & v <= bar$upper))
  names(v)[which(inside)]
}

pl_range_ids <- function(bins, lo, hi) {
  if (length(lo)!=1L || length(hi)!=1L || !all(is.finite(c(lo,hi)))) return(character())
  v <- attr(bins, "measurements")
  names(v)[which(v >= min(lo,hi) & v <= max(lo,hi))]
}

# A subset preserves the original matrix and its file coordinates. Limit all fitted
# inputs to the selected columns. Carry the original QC decisions without re-fitting cutoffs.
pl_subset_run <- function(r, group) {
  if (!is.null(r$settings$population)) stop("Return to the full analysis before making another subset.")
  ids <- pl_check_group(r, group)$ids
  if (length(ids) < 2L) stop("Highlight at least two retained cells to analyze a subset.")
  if (length(ids) >= length(r$retained)) stop("All retained cells are highlighted. Choose a smaller set.")
  z <- r
  # Keep the full set of sample-sheet IDs in memory, outside settings or public exports.
  z$source_candidates <- r$candidates
  z$parent <- r$id
  z$settings$population <- list(parent=r$id, size=length(ids), available=length(r$retained),
    method=group$from, genes=group$genes, membership=pl_hash(ids), qc="Original cutoffs and decisions")
  # Detector calls can cover a larger parent cohort. Export only the matching observations.
  if (!is.null(r$doublet_calls))
    z$doublet_calls <- r$doublet_calls[r$doublet_calls$barcode %in% ids,,drop=FALSE]
  z$settings$overrides <- r$settings$overrides[r$settings$overrides$barcode %in% ids,,drop=FALSE]
  for (name in c("metrics","review","flags")) {
    table <- r[[name]]
    rows <- match(ids,table$barcode)
    if (anyNA(rows)) stop("A selected barcode has no matching quality record.")
    z[[name]] <- table[rows,,drop=FALSE]
  }
  z$candidates <- z$retained <- ids
  z$branch <- r$branch[,ids,drop=FALSE]
  z$totals <- Matrix::colSums(z$branch)
  if (any(!is.finite(z$totals) | z$totals <= 0)) stop("Every selected cell needs a positive total.")
  z$target <- scale_target(z$branch,r$settings$target_rule,r$settings$target_fixed)
  z$id <- run_hash(z$settings)
  z
}
