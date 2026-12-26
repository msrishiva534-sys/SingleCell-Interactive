# Export for the tabs after PCA. The default aliases every barcode, including
# graph edge endpoints, with the same candidate-order aliases as the rest of the
# ZIP, and leaves out review reasons and reviewer names. Aliasing is not anonymization.

pl_export_next <- function(dir, run, phase, ids = FALSE) {
  alias <- function(v) if (ids || !length(v)) v else paste0("bag", match(v, union(run$candidates, colnames(run$raw))))
  out <- file.path(dir, "after_pca")
  dir.create(out, showWarnings = FALSE)
  write <- function(df, name) utils::write.csv(df, file.path(out, name), row.names = FALSE)
  meta <- list(identity = if (ids) "real barcodes" else "candidate-order aliases", files = character())
  # Link every downstream file to the fit that supplied its scores. Hide user-entered run names by default.
  active <- if (is.function(phase$active)) shiny::isolate(phase$active())
  z <- active$normalization
  if (!is.null(active$fit)) {
    meta$normalization <- list(fit = active$id, method = pl_or(z$method, active$expr$method),
                               name = if (ids && !is.null(z)) z$name else active$id)
  }
  g <- tryCatch(shiny::isolate(phase$graph$graph()), error = function(e) NULL)
  if (!is.null(g)) {
    # The same barcode order can occur under a different normalization. Check the fit key too.
    if (!is.null(z) && (!identical(g$fit_key, active$key) || !identical(g$ids, run$retained)))
      stop("The graph belongs to a different fit or cohort. Rebuild it before export.")
    e <- pl_graph_edges(g)
    e$barcode <- alias(e$barcode); e$neighbor <- alias(e$neighbor)
    write(e, "graph_edges.csv")
    # Fingerprint the ordered links and fuzzy weights without copying raw barcodes into metadata.
    meta$graph <- list(settings = g$settings, k = g$k, search = g$search, versions = as.list(g$versions),
                       verification_hash = pl_hash(g$idx, g$dist, g$W, g$G))
    for (d in 2:3) {
      u <- tryCatch(shiny::isolate(if (d == 2) phase$graph$map2() else phase$graph$map3()), error = function(e) NULL)
      if (!is.null(u)) {
        write(data.frame(barcode = alias(rownames(u$coords)), u$coords, local_overlap = u$shared[rownames(u$coords)] / u$k, row.names = NULL),
              sprintf("umap_%dd.csv", d))
        meta[[sprintf("umap_%dd", d)]] <- u$settings
      }
    }
  }
  parts <- tryCatch(shiny::isolate(phase$graph$current_parts()), error = function(e) list())
  if (length(parts)) {
    cols <- lapply(names(parts), function(k) phase$registry$get(k))
    cols <- Filter(Negate(is.null), cols)
    if (length(cols)) {
      ids0 <- names(cols[[1]]$membership)
      df <- data.frame(barcode = alias(ids0))
      for (p in cols) df[[sprintf("leiden_res%s_seed%s", p$resolution, p$seed)]] <- p$membership[ids0]
      write(df, "clusters.csv")
      # Preserve the actual Leiden optimization settings for every saved partition.
      meta$clusters <- lapply(cols, function(p) list(resolution = p$resolution, seed = p$seed, objective = p$objective,
                                                    n_iterations = p$n_iterations, beta = p$beta, backend = p$backend, quality = p$quality))
    }
  }
  a <- phase$annot
  fr <- tryCatch(shiny::isolate(a$frozen()), error = function(e) NULL)
  # A saved label table is safe to join only for this capture and these barcodes in order.
  if (!is.null(fr) && identical(fr$capture, run$settings$capture) &&
      identical(fr$cells$barcode, run$retained)) {
    j <- shiny::isolate(a$joined()); rs <- shiny::isolate(a$runs())
    side <- data.frame(capture = fr$cells$capture, barcode = alias(fr$cells$barcode))
    runs_meta <- list()
    for (k in names(j)) {
      res <- phase$registry$get(k); lab <- rs[[k]]$label
      side[[paste(lab, "label")]] <- ifelse(j[[k]]$state == "called", j[[k]]$label, j[[k]]$state)
      side[[paste(lab, "raw label")]] <- res$raw$label[match(fr$cells$barcode, res$raw$barcode)]
      side[[paste(lab, "top score")]] <- res$raw$best[match(fr$cells$barcode, res$raw$barcode)]
      raw <- res$raw; raw$barcode <- alias(raw$barcode)
      write(raw, sprintf("annotation_%s_raw.csv", gsub("[^A-Za-z0-9]+", "_", lab)))
      cm <- shiny::isolate(a$coarse_map(k))
      write(data.frame(raw_label = names(cm), coarse_label = unname(cm)), sprintf("annotation_%s_mapping.csv", gsub("[^A-Za-z0-9]+", "_", lab)))
      runs_meta[[lab]] <- list(method = res$method, reference = res$ref, settings = res$settings, call = res$call, versions = as.list(res$versions),
                               sha256 = as.list(res$sha256), matched_genes = res$matched, reference_genes = res$model_genes, measured_genes = res$measured)
    }
    rv <- shiny::isolate(a$review())
    side$reviewed_label <- rv$label; side$review_status <- rv$status; side$cell_state <- rv$state
    if (ids) { side$review_reason <- rv$reason; side$reviewer <- rv$reviewer; side$review_time <- rv$time }
    write(side, "cell_types_side_by_side.csv")
    h <- shiny::isolate(a$history())
    if (length(h)) writeLines(vapply(h, function(x) if (ids) x$summary else sub(" · reason: .*$", " · reason withheld", x$summary), ""),
                              file.path(out, "review_history.txt"))
    meta$annotation <- runs_meta
  }
  # Write the comparison only when it still belongs to this downloaded graph.
  if (is.function(phase$evidence)) {
    pair <- shiny::isolate(phase$evidence())
    if (!is.null(pair)) {
      if (!identical(pair$after$key, active$key) || !identical(pair$new$idx, g$idx))
        stop("Normalization evidence no longer matches this fit. Refresh the comparison.")
      pl_export_evidence(out, pair, alias, ids)
    }
  }
  # A withholding study can share barcodes with another fit. Check it before writing the study files.
  if (is.function(phase$withhold)) {                            # Older sessions may have no study module.
    study <- shiny::isolate(phase$withhold())                  # Ask once for the currently applicable result.
    if (!is.null(study)) {                                     # No result is the normal case before a study.
      if (is.null(active$fit) || is.null(active$key) || !identical(study$fit_key, active$key) ||
          !identical(study$capture, active$capture) || !identical(study$ids, run$retained) ||
          !identical(g$fit_key, active$key) || !identical(g$ids, study$ids) ||
          !identical(study$recipe$graph, g$settings))
        stop("The withholding study no longer matches this fit, cohort or graph. Refresh the study before export.")
      pl_export_withhold(out, study, alias, ids)                    # Use the same candidate-order aliases as the ZIP.
    }
  }
  meta$files <- list.files(out)
  meta$note <- c("Labels are model outputs or your reviewed decisions. Agreement between methods is not accuracy.",
                 "Aliased IDs, gene names and expression-derived values can still identify a sample. Treat this archive as sensitive.")
  jsonlite::write_json(meta, file.path(out, "after_pca.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  invisible(out)
}

# Save the sensitivity calculation with a fixed set of columns. Never serialize the job, warnings or user notes.
pl_export_withhold <- function(out, x, alias, private = FALSE) {
  if (!private && length(x$recipe$markers_before)) {
    # The public summary needs counts of requests. Only the private replay keeps the requested names.
    x$recipe$n_markers_before <- length(x$recipe$markers_before)
    x$recipe$n_markers_after <- length(x$recipe$markers_after)
    x$recipe$markers_before <- x$recipe$markers_after <- NULL
  }
  ids <- x$ids                                                 # Both fits must use exactly these cells, in order.
  pl_check_ids(ids, "withholding barcodes")                    # Reject duplicates before joining any observations.
  if (!identical(x$counts$barcode, ids) || !identical(rownames(x$coordinates), ids) ||
      !identical(names(x$reference), ids) || !identical(names(x$trial), ids))
    stop("Withholding observations, coordinates and memberships must use the same ordered cells.")
  codes <- alias(ids)                                          # Map once to keep the cells and edges consistent.
  pl_check_ids(codes, "exported withholding barcodes")         # A collision would join different cells in the ZIP.
  path <- function(file) file.path(out, paste0("withhold", file))
  csv <- function(df, file) utils::write.csv(df, path(file), row.names = FALSE, na = "") # Never include row names.

  # Preserve both the imported observation and the accepted input, which may contain an estimated correction.
  cells <- x$counts[c("barcode", "member", "observed", "input", "before", "after", "expected", "deviance")]
  cells$barcode <- codes                                       # Replace the only identifying column in this table.
  cells$reference_cluster <- unname(x$reference)               # Generated Leiden IDs are local to the reference.
  cells$trial_cluster <- unname(x$trial)                       # Trial cluster numbers need not match reference IDs.
  cells$PC1 <- x$coordinates[, 1L]                             # Keep the reference projection fixed across masks.
  if (ncol(x$coordinates) >= 2L) cells$PC2 <- x$coordinates[, 2L]  # A one-PC fit has no second axis.
  if (isTRUE(x$example)) {
    # Preserve both first-step subtractions so the initial depth can be checked from the ZIP.
    cells[c("full", "PPBP", "PF4")] <- x$counts[c("full", "PPBP", "PF4")]
    if (is.null(x$panel)) cells$GNG11 <- unname(x$retained_gene[ids])                # The numerator stays fixed as the depth changes.
  }
  if (!is.null(x$panel)) {
    # Keep the proposed gene sets even when balance fails. Never impute an unsupported Jaccard score.
    controls <- x$panel$controls
    csv(x$panel$profile, "_panel.csv")
    csv(controls$summary, "_controls.csv")
    csv(controls$balance, "_balance.csv")                     # Scopes contain opaque label numbers only.
    sets <- controls$panels
    genes <- data.frame(id = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE))
    csv(genes, "_control_genes.csv")
    if (x$example) csv(x$panel$ward, "_ward.csv")             # Ward is a historical cross-check on the lesson.
    if (length(x$panel$label_index)) cells$control_label <- x$panel$label_index
  }
  if (!is.null(x$curve)) {
    # One assignment column per fitted partition. Reuse the same aliases as the counts and directed links.
    assignments <- x$curve$cells
    if (!identical(rownames(assignments), ids) || !identical(colnames(assignments), unique(x$curve$scores$key)))
      stop("Curve cells or fitted partitions are out of order.")
    csv(x$curve$scores, "_curve.csv")                         # All candidate overlaps, with a key into the cell table.
    csv(data.frame(barcode = codes, assignments, check.names = FALSE), "_curve_cells.csv")
  }
  csv(cells, "_cells.csv")                                     # One row per retained cell, including zero counts.

  # Process one status at a time to avoid making a second complete copy of both graphs.
  for (status in c("retained", "lost", "gained")) {
    targets <- x$links[[status]]                              # Each source has a list of directed neighbors.
    if (!identical(names(targets), ids)) stop("Withholding link sources no longer match the cohort.")
    to <- match(unlist(targets, use.names = FALSE), ids)       # Map neighbors by their stable barcode, ignoring rank.
    if (anyNA(to)) stop("A withholding neighbor is outside the retained cohort.")
    first <- status == "retained"                              # Write a header even with no links in common.
    if (!first && !length(to)) next                            # Skip empty append blocks when no links changed.
    edges <- data.frame(barcode = rep(codes, lengths(targets)), # Repeat each source once per outgoing link.
                        neighbor = codes[to],                  # Apply the same privacy choice to the destination.
                        status = rep(status, length(to)))      # Distinguish lost and gained links even at equal k.
    utils::write.table(edges, path("_links.csv"), sep = ",", row.names = FALSE,
                       col.names = first, append = !first, qmethod = "double")
  }

  # Include zero-overlap competitors and ties so a best match never hides a split or merger.
  fields <- c("before", "after", "n_before", "n_after", "shared", "union", "jaccard", "split", "merge", "best", "tied")
  csv(x$matches[fields], "_clusters.csv")                      # Export the actual denominators of the Jaccard scores.
  # Only the generated capture hash is eligible. Never substitute a sample label or file name.
  capture <- if (isTRUE(grepl("^Capture-[0-9a-f]{8}$", x$capture))) unname(x$capture)
  meta <- list(capture = capture, example = x$example, gene = unname(x$gene), omitted = unname(x$omitted),
               group = unname(x$group), recipe = x$recipe,     # The reproducible settings omit names and warnings.
               retained = x$links$kept, directed_links = x$links$links,
               ward = as.list(x$ward),                        # Preserve the labels of the teaching comparisons.
               repeat_ari = as.list(x$repeat_ari))            # Keep seed checks separate from cluster recovery.
  jsonlite::write_json(meta, path(".json"), pretty = TRUE, auto_unbox = TRUE,
                       digits = NA, na = "null", null = "null") # Missing diagnostics stay distinct from zero.
}
