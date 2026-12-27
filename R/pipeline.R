# One "run" = one set of decisions applied to the same immutable raw counts.
# Changing the candidate set refits QC; reviewing flags keeps the reference fixed;
# changing the target refreshes only scaled and logged values (p.29).

default_settings <- function() {
  list(top_k = 5,
       nmads = c(total = 5, genes = 5, topk = 5, mt = 3),
       mt_pct_min = 8,
       overrides = data.frame(barcode = character(0), keep = logical(0), reason = character(0)),
       amy_example = FALSE,
       target_rule = "fixed",
       target_fixed = 60,
       # p.6 demonstration only: "call a bag a cell if it has at least this many counts".
       min_candidate_total = 0)
}

run_pipeline <- function(data, settings = default_settings(), run_id = NULL, parent_id = NULL) {
  s <- default_settings()
  s[names(settings)] <- settings
  cand <- candidate_ids(data$counts, data$labels)
  if (s$min_candidate_total > 0) {
    tot <- Matrix::colSums(data$counts)
    cand <- cand[tot[cand] >= s$min_candidate_total]
  }
  cand_counts <- if (identical(cand, colnames(data$counts))) data$counts else
    data$counts[, cand, drop = FALSE]
  metrics <- qc_metrics(cand_counts, data$features$is_mt, top_k = s$top_k)
  rm(cand_counts)
  limits <- qc_limits(metrics, s$nmads)
  flags <- qc_flags(metrics, limits, s$mt_pct_min)
  review <- review_cells(flags, data$labels, s$overrides)
  retained <- review$barcode[review$keep]
  # The scripted Amy illustration needs Amy in the retained set.
  s$amy_applied <- isTRUE(s$amy_example) && "Amy" %in% retained
  branch <- make_branch(data$counts, retained, amy_example = s$amy_applied)
  target <- scale_target(branch, s$target_rule, s$target_fixed)
  # Normalized values are computed per gene on request (trace_gene), not for the
  # whole matrix, so large datasets stay fast (p.29).
  list(id = if (is.null(run_id)) run_hash(s) else run_id, parent = parent_id,
       settings = s, raw = data$counts, format = data$format, features = data$features, candidates = cand,
       # Source row numbers are needed only for the transposed pancreatic CSV. Keep them out of exported settings.
       baron_rows = data$baron_rows,
       # A selected batch omits columns. Preserve original TSV positions outside the exported settings.
       pdc_columns = data$pdc_columns,
       metrics = metrics, limits = limits, flags = flags, review = review,
       retained = retained, branch = branch, target = target,
       totals = Matrix::colSums(branch))
}

run_hash <- function(settings) {
  txt <- jsonlite::toJSON(settings, auto_unbox = TRUE, digits = NA)
  # Short, stable label derived from the settings (not a security hash).
  bytes <- utf8ToInt(as.character(txt))
  h <- 0
  for (b in bytes) h <- (h * 31 + b) %% 2147483647
  sprintf("run-%08x", as.integer(h))
}

# Keep original and derived numbers side by side for one gene.
run_trace <- function(run, gene) {
  tr <- trace_gene(run$branch, gene, run$target)
  tr$observed <- as.numeric(run$raw[gene, run$retained])
  tr$observed_total <- as.numeric(Matrix::colSums(run$raw[, run$retained, drop = FALSE]))
  tr[, c("barcode", "observed", "observed_total", "input", "total", "multiplier", "scaled", "logged")]
}

export_run <- function(run, dir, gene = "G01", include_ids = TRUE,
                       source_path = file.path("data", "classroom", "counts.csv")) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  hash_file <- function(p) if (!is.null(run$settings$source_md5)) run$settings$source_md5 else if (is.character(p) && file.exists(p)) unname(tools::md5sum(p)) else NA
  alias <- function(ids) if (include_ids || !length(ids)) ids else paste0("bag", match(ids, union(run$candidates,colnames(run$raw))))
  if (!include_ids && nrow(run$settings$overrides)) {
    run$settings$overrides$barcode <- alias(run$settings$overrides$barcode)
    run$settings$overrides$reason <- "withheld"
    run$review$reasons[grepl("override", run$review$reasons)] <- "manual review"
  }
  params <- list(run_id = run$id, parent_run = run$parent, settings = run$settings,
                 target_value = run$target,
                 versions = list(R = R.version.string,
                                 Matrix = as.character(utils::packageVersion("Matrix"))),
                 exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                 source_md5 = hash_file(source_path))
  jsonlite::write_json(params, file.path(dir, "parameters.json"), auto_unbox = TRUE,
                       pretty = TRUE, digits = NA)
  anon <- function(df) {
    df$barcode <- alias(df$barcode)
    df
  }
  utils::write.csv(anon(merge(run$flags, run$review, by = "barcode", suffixes = c("_qc", "_review"))),
                   file.path(dir, "decisions.csv"), row.names = FALSE)
  if (!is.null(run$settings$population)) {
    # The limits came from the full cohort. Do not claim that subset cells alone set them,
    # or include the IDs of people or cells outside this export.
    run$limits$ref_ids <- "See original QC reference"
  } else if (!include_ids) {
    # Assign aliases before subsetting so absent values never renumber the remaining barcodes.
    ids <- alias(run$metrics$barcode)
    run$limits$ref_ids <- vapply(run$limits$column, function(column)
      paste(ids[qc_reference(run$metrics, column)], collapse = ","), character(1))
  }
  utils::write.csv(run$limits, file.path(dir, "qc_limits.csv"), row.names = FALSE)
  utils::write.csv(anon(run$metrics), file.path(dir, "qc_metrics.csv"), row.names = FALSE)
  # Preserve every detector decision, even for barcodes subsequently excluded from this child.
  if (!is.null(run$doublet_calls))
    # Reuse the QC aliases unless the researcher explicitly enabled identifier export.
    utils::write.csv(anon(run$doublet_calls), file.path(dir, "doublet_calls.csv"), row.names = FALSE)
  tr <- run_trace(run, gene)
  utils::write.csv(anon(tr), file.path(dir, sprintf("trace_%s.csv", gsub("[^A-Za-z0-9_.-]", "_", gene))), row.names = FALSE)
  run$retained <- alias(run$retained)
  writeLines(methods_summary(run), file.path(dir, "methods.txt"))
  invisible(dir)
}

methods_summary <- function(run) {
  s <- run$settings
  lim <- run$limits
  g <- function(m, col) signif(lim[lim$metric == m, col], 7)
  c(sprintf("Run %s%s", run$id, if (!is.null(run$parent)) sprintf(" (parent %s)", run$parent) else ""),
    if (!is.null(s$population)) sprintf("Subset of %d from %d retained cells. QC cutoffs came from the parent.",s$population$size,s$population$available)
    else sprintf("Candidates: %d barcodes after setting aside known-empty bags.", length(run$candidates)),
    # Report each applied rule separately. Rounded endpoints are descriptive only.
    "QC uses original counts and unscaled MADs about each median. Exact bounds pass. Zero MAD prompts review of departures.",
    sprintf("ln(1+total) outside median +/- %g MADs [%g, %g].", g("total","nmads"), g("total","lower"), g("total","upper")),
    sprintf("ln(1+genes) outside median +/- %g MADs [%g, %g].", g("genes","nmads"), g("genes","lower"), g("genes","upper")),
    sprintf("Top-%d share (%%) outside median +/- %g MADs [%g, %g].",
            s$top_k, g("topk","nmads"), g("topk","lower"), g("topk","upper")),
    if (g("mt", "n_ref") == 0) "Mitochondrial QC unavailable. No measurable MT log odds."
    else sprintf("Mitochondrial rule: ln[(M+1)/(N+1)] above median + %g MADs (%g) AND raw MT share above %g%%.",
                 g("mt", "nmads"), g("mt", "upper"), s$mt_pct_min),
    sprintf("Retained %d barcodes: %s.", length(run$retained), paste(run$retained, collapse = ", ")),
    # Identify which layer produced the exported values and keep the classroom example separate.
    if (!is.null(s$artifact)) sprintf("Artifact review · %s (%s). QC uses imported counts. Analysis uses the child layer.",
                                      s$artifact$method, s$artifact$layer)
    else sprintf("Amy background illustration: %s.", if (s$amy_example) "on (G01 and G03 each reduced by 1)" else "off"),
    sprintf("Normalization: count / bag total x %g (%s target), then natural log1p.",
            run$target, s$target_rule),
    "Values after scaling are relative shares, not observed molecule counts.")
}
