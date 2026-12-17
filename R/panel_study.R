# Frozen, post hoc ranking from the public worksheet. tests/panel-replay.R independently reconstructs it.
# Only the guided small PBMC lesson uses this list. User panels always supply exact feature IDs.
pl_platelet_panel <- function() {
  c("GP9", "GNG11", "CLU", "SDPR", "CD9", "SPARC", "HIST1H2AC",
    "CA2", "ITGA2B", "TUBB1", "NGFRAP1", "TMEM40", "NRGN", "PGRMC1",
    "TREML1", "PTCRA", "MYL9", "RUFY1", "NCOA4", "TPM4", "ACRBP",
    "ODC1", "TSC22D1", "PARVB", "FERMT3", "IFITM2", "TYROBP", "LGALS1",
    "GPX1", "S100A11", "CCL5", "HLA-DPA1", "NFKBIA", "ANXA2", "HLA-DRB1",
    "CTSS", "YWHAB", "SSR2", "EIF4A2", "EIF3G", "LTB", "HLA-DPB1")
}

# Package one bounded comparison for the existing local worker. Never forward the upload or Shiny session.
pl_panel_args <- function(a, graph, partition, panel, group, example = FALSE,
                          draws = 5L, seed = 42L, tolerance = 0.1, strata = NULL, curve = NULL) {
  if (length(panel) < 2L) stop("Choose at least two feature IDs or use the single-gene button.")
  pl_check_ids(panel, "panel feature IDs")
  if (!all(panel %in% rownames(a$expr$counts))) stop("Choose only measured feature IDs in this capture.")
  if (example && !identical(panel, head(pl_platelet_panel(), length(panel))))
    stop("The guided comparison needs a prefix of the ranked public panel.")
  draws <- pl_integer(draws, "Control draws")
  if (draws > 100L) stop("Choose at most 100 draws per strategy.")
  seed <- pl_integer(seed, "Control seed", 0L)
  if (length(tolerance) != 1L || !is.numeric(tolerance) || !is.finite(tolerance) || tolerance < 0 || tolerance > 1)
    stop("Choose a matching tolerance from 0 to 100 percent.")
  # Reserve the two sparse candidate slices and control ID lists before copying them into a worker.
  if (pl_sparse_mib(a$expr$counts) + 128 * as.double(length(panel)) * draws / 2^20 > pl_memory_limit())
    stop("Panel exceeds the memory budget. Reduce the panel or control draws.")
  if (!is.null(strata)) {
    pl_check_ids(names(strata), "cell-type label barcodes")
    strata <- strata[a$run$retained]                          # Ignore only barcodes excluded in the parent.
    if (anyNA(strata) || any(!nzchar(trimws(strata)))) stop("Provide group labels for every retained barcode.")
  }
  design <- list(draws = draws, seed = seed, tolerance = tolerance, strata = strata)
  # Ordinary endpoints incur no scan. Validate and budget a requested scan before spawning the worker.
  if (!is.null(curve)) design$curve <- pl_curve_plan(a, panel, example, curve, seed)
  pl_withhold_args(a, graph, partition, panel, group, example, design)
}

# Aggregate one prespecified set of genes as a single category against its complement.
# This pooled score describes the set. The actual PCA feature selector still uses individual rows.
pl_panel_counts <- function(a, genes, totals, members) {
  ids <- a$run$retained
  observed <- as.numeric(Matrix::colSums(a$run$raw[genes, ids, drop = FALSE]))
  if (any(!is.finite(observed))) stop("An imported panel observation is unavailable.")
  y <- as.numeric(Matrix::colSums(a$expr$counts[genes, ids, drop = FALSE]))
  n <- pl_depths(a$expr$counts, totals)                        # Depth after any lesson mask, before panel removal.
  share <- sum(y) / sum(n)
  data.frame(barcode = ids, member = ids %in% members, observed = observed, input = y,
             before = n, after = n - y, expected = n * share, deviance = pl_binomial(y, n, share))
}

# Trace each contributing row. Count detections for each gene, including those with no positive cells.
pl_panel_profile <- function(a, genes, members) {
  x <- a$expr$counts[genes, a$run$retained, drop = FALSE]
  raw <- a$run$raw[genes, a$run$retained, drop = FALSE]
  inside <- colnames(x) %in% members
  total <- function(m, keep) unname(Matrix::rowSums(m[, keep, drop = FALSE]))
  data.frame(gene = genes, input_in = total(x, inside), input_out = total(x, !inside),
             detected_in = total(x > 0, inside), detected_out = total(x > 0, !inside),
             observed_in = total(raw, inside), observed_out = total(raw, !inside),
             observed_hits_in = total(raw > 0, inside), observed_hits_out = total(raw > 0, !inside))
}

# Run one eligible control at a time. Reuse the original analysis choices, not the trial's fitted values.
pl_panel_compare <- function(a, graph, partition, initial, genes, members, group, original, tree, design) {
  matrix <- a$expr$counts
  if (length(initial)) matrix <- matrix[!rownames(matrix) %in% initial, , drop = FALSE]
  # Control proposals must be drawn from the reference (228 rows for the teaching example).
  controls <- pl_panel_controls(matrix, genes, members, design$strata, design$draws, design$seed, design$tolerance)
  s <- controls$summary
  s$status <- "unmatched"                                      # Only an actual completed refit earns a score.
  s$jaccard <- s$ward <- s$links_kept <- s$target_after <- s$warnings <- NA_real_
  errors <- list()
  # Keep only scalars after each refit. Never accumulate a graph or a score matrix for every draw.
  evaluate <- function(omit) {
    fit <- pl_withhold_refit(a, graph, partition, c(initial, omit))
    common <- pl_withhold_matches(original$partition$membership, fit$partition$membership, group)
    link <- pl_link_changes(original$graph, fit$graph)
    w <- if (length(initial)) max(pl_withhold_matches(tree, pl_withhold_ward(fit$scores),
                                                      tree[[members[1]]])$jaccard) else NA_real_
    list(jaccard = max(common$jaccard), ward = w, links_kept = link$kept,
         target_after = pl_or(fit$target, NA_real_), warnings = length(fit$info$warnings))
  }
  for (i in seq_len(nrow(s))) {
    if (s$strategy[i] == "matched" && !s$matched[i]) next     # Preserve failed balance diagnostics, never replace them.
    key <- s$id[i]
    result <- tryCatch(evaluate(controls$panels[[key]]), error = identity)
    if (inherits(result, "error")) {
      s$status[i] <- "failed"
      errors[[key]] <- conditionMessage(result)                # Details may identify a barcode. Keep them local.
      next
    }
    s$status[i] <- "ok"
    for (column in names(result)) s[[column]][i] <- result[[column]]
  }
  controls$summary <- s
  controls$errors <- errors
  controls
}
