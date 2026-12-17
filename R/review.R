# Review: turn flags into membership decisions.
#
# Biological question: "Which bags belong in the comparison?"
# A flag asks for review. A decision changes membership. A correction changes
# a number inside a retained bag. These stay separate (p.20). Excluded columns
# are dropped from the selection mask; their values are never zeroed.

review_cells <- function(flags, labels, overrides = NULL, exclude_flagged = TRUE) {
  lab <- labels[match(flags$barcode, labels$barcode), , drop = FALSE]
  known_doublet <- lab$known_doublet %in% TRUE
  known_empty <- lab$known_empty %in% TRUE
  reasons <- strsplit(ifelse(nzchar(flags$reasons), flags$reasons, ""), "; ", fixed = TRUE)
  reasons <- lapply(reasons, function(r) r[nzchar(r)])
  keep <- rep(TRUE, nrow(flags))
  if (exclude_flagged) keep[flags$flagged] <- FALSE
  unscorable <- grepl("unscorable", flags$reasons)
  keep[unscorable] <- FALSE
  for (r in which(known_doublet)) reasons[[r]] <- c(reasons[[r]], "known doublet label (constructed mixture)")
  for (r in which(known_empty)) reasons[[r]] <- c(reasons[[r]], "known empty label (background)")
  keep[known_doublet | known_empty] <- FALSE
  if (!is.null(overrides) && nrow(overrides)) {
    for (k in seq_len(nrow(overrides))) {
      r <- match(overrides$barcode[k], flags$barcode)
      if (is.na(r)) next
      keep[r] <- as.logical(overrides$keep[k])
      reasons[[r]] <- c(reasons[[r]], sprintf("override (%s): %s",
                                              if (keep[r]) "keep" else "exclude",
                                              overrides$reason[k]))
    }
  }
  data.frame(barcode = flags$barcode, keep = keep,
             reasons = vapply(reasons, paste, character(1), collapse = "; "),
             stringsAsFactors = FALSE)
}

# Candidate set: everything except bags carrying the known empty label.
candidate_ids <- function(counts, labels) {
  empty <- labels$barcode[labels$known_empty %in% TRUE]
  setdiff(colnames(counts), empty)
}

# Real data carries no known classroom labels; every label is FALSE.
blank_labels <- function(barcodes) {
  data.frame(barcode = barcodes, known_empty = FALSE, known_doublet = FALSE,
             known_simulated_loss = FALSE, stringsAsFactors = FALSE)
}

# Candidates for an unfiltered matrix come from upstream cell calls (p.6, p.28).
called_labels <- function(barcodes, called) {
  missing <- setdiff(called, barcodes)
  if (length(missing)) {
    import_error("called barcodes", sprintf("%d called barcode(s) are not columns of the matrix.", length(missing)),
                 sprintf("'%s' is not in barcodes.tsv.", missing[1]))
  }
  lab <- blank_labels(barcodes)
  lab$known_empty <- !barcodes %in% called
  lab
}
