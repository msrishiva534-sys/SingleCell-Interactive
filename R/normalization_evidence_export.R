# Preserve the directed comparison as rows, never as ambiguous comma-separated ID strings.
pl_export_evidence <- function(out, x, alias, ids) {
  path <- function(suffix) file.path(out, paste0("normalization_evidence", suffix))
  csv <- function(rows, suffix) utils::write.csv(rows, path(suffix), row.names = FALSE, na = "")
  links <- x$links
  # Stream one status at a time to bound the number of simultaneous copies of the directed graph.
  for (kind in c("retained", "lost", "gained")) {
    targets <- links[[kind]]
    first <- kind == "retained"                               # Always write a header, even with no shared links.
    n <- lengths(targets)
    if (!sum(n) && !first) next
    edges <- data.frame(barcode = rep(alias(names(targets)), n),
                        neighbor = alias(as.character(unlist(targets, use.names = FALSE))),
                        status = rep(kind, sum(n)))
    utils::write.table(edges, path(".csv"), sep = ",", row.names = FALSE, col.names = first,
                       append = !first, qmethod = "double")
  }
  cells <- links$rows
  labels <- function(p) if (is.null(p)) rep(NA_character_, nrow(cells)) else unname(p$membership[cells$barcode])
  cells$parent_cluster <- labels(x$p0)                         # These are generated Leiden names, local to each graph.
  cells$trial_cluster <- labels(x$p1)
  # Map each stratum once across all retained cells, including partially labeled rows.
  protect <- function(v, all, prefix, supplied) {
    if (ids || !supplied) return(unname(v))
    key <- match(v, unique(all[!is.na(all)]))
    ifelse(is.na(key), NA_character_, paste0(prefix, key))
  }
  group <- function(v) protect(v, x$labels, "group", x$external)
  sample_id <- function(v) protect(v, x$samples, "sample", !is.null(x$samples))
  cells$group <- if (is.null(x$labels)) "All cells" else group(x$labels[cells$barcode])
  cells$sample <- if (is.null(x$samples)) "All samples" else sample_id(x$samples[cells$barcode])
  cells$detected <- as.numeric(x$before$run$raw[x$gene, cells$barcode]) > 0
  cells$barcode <- alias(cells$barcode)
  csv(cells, "_cells.csv")
  if (!is.null(x$groups)) csv(x$groups$pairs, "_groups.csv")
  if (!is.null(x$pop$rows)) {
    rows <- x$pop$rows
    # User-supplied group and sample strings can themselves identify a person. Keep counts and replace names.
    if (nrow(rows)) {
      rows$group <- group(rows$group)
      rows$sample <- sample_id(rows$sample)
    }
    csv(rows, "_populations.csv")
  }
  partition <- function(p) if (!is.null(p)) p[c("resolution","seed","objective","n_iterations","beta","backend")]
  fit <- function(a) list(id = a$id, method = a$expr$method, features = length(a$fit$genes),
    target = if (a$expr$method %in% c("target_fixed","target_median")) a$expr$target,
    solver = a$normalization$info$solver, pca = a$fit$solver, seed = a$fit$seed, scaled = a$settings$scale)
  meta <- list(before = fit(x$before), after = fit(x$after), graph = x$new$settings, k = x$new$k,
    shared_features = length(intersect(x$before$fit$genes, x$after$fit$genes)),
    gene = x$gene, barcode = alias(x$barcode), specimen = x$specimen, assay = x$source,
    retained = links$kept, directed_links = links$links, ari = x$groups$ari,
    before_partition = partition(x$p0), after_partition = partition(x$p1),
    reconstructed_parent = x$reconstructed, same_partition_settings = x$same_settings,
    repeat_before = x$repeat_check$before, repeat_after = x$repeat_check$after,
    grouping = if (x$external) "supplied" else if (is.null(x$p0)) "all cells" else "parent Leiden",
    samples_supplied = !is.null(x$samples), labels_rejected = !is.null(x$problem),
    population_available = NROW(x$pop$rows) > 0L, missing_groups = x$pop$missing_groups,
    missing_samples = x$pop$missing_samples,
    definition = c("Depth is the within-group fraction of graph PC variance explained by log input depth.",
      "Detection uses imported counts. Marker links connect two detected cells. Same-group denominators require a known target label.",
      "Samples stratify sources. Targets can come from any sample. No feature was held out for validation."))
  jsonlite::write_json(meta, path(".json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null", null = "null")
}
