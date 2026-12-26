# Thinning acts on original integer counts. Each observed molecule survives independently.
pl_thin_counts <- function(counts, retention, seed) {
  if (!inherits(counts, "dgCMatrix") || any(!is.finite(counts@x) | counts@x < 0 | counts@x != floor(counts@x)))
    stop("Use sparse, whole, nonnegative UMI counts for sampling.")
  if (length(retention) != 1L || !is.finite(retention) || retention <= 0 || retention > 1)
    stop("Retention must be positive and at most one.")
  if (retention == 1) return(counts)
  # Drawing once for each stored count is equivalent to flipping a coin for each of its UMIs.
  counts@x <- pl_with_seed(pl_integer(seed, "Sampling seed", 0),
    as.numeric(stats::rbinom(length(counts@x), counts@x, retention)))
  Matrix::drop0(counts)
}

# Strip bulky intermediates and withhold annotation and verification labels from the worker.
pl_thin_spec <- function(a, graph, partition, labels, gene, mode, methods) {
  if (!mode %in% c("fixed", "qc")) stop("Choose fixed cells or repeat QC.")
  if (!length(methods) || !all(methods %in% c("active", pl_normalization_methods)))
    stop("Select at least one supported workflow.")
  r <- a$run
  if (!identical(tolower(r$settings$units), "umi") || isTRUE(r$settings$amy_applied) ||
      !is.null(r$settings$artifact) || identical(r$settings$correction, "yes")) stop("Return to the original UMI run before sampling.")
  if (!gene %in% rownames(r$raw)) stop("Choose a measured gene to track detection.")
  if (is.null(a$fit) || !identical(graph$fit_key, a$key) || !identical(graph$ids, r$retained) ||
      !identical(partition$ids, graph$ids) || !identical(names(partition$membership), graph$ids))
    stop("Build neighbors and Leiden clusters for the active analysis.")
  if (mode == "qc" && !all(r$candidates %in% labels$barcode))
    stop("Repeat QC requires the original candidate labels. Reload the source or choose fixed cells.")
  if (pl_sparse_mib(r$raw) > pl_memory_limit()) stop("This input exceeds the memory budget for resampling.")
  # Draw on identical candidate columns in both modes. Upstream cell calls remain fixed.
  data <- list(counts = r$raw[, r$candidates, drop = FALSE], labels = labels, features = r$features)
  active <- list(key = a$key, settings = a$settings, versions = a$versions,
    run = r[c("settings","candidates","retained")], fit = list(seed = a$fit$seed, solver = a$fit$solver,
      scores = matrix(numeric(), nrow = 0, ncol = ncol(a$fit$scores))),
    expr = a$expr[c("method", "target")],
    normalization = list(info = a$normalization$info[c("solver","theta","clip","feature_rule")]))
  # When a combined workflow is active the same transform alone may use a different gene rule.
  methods <- unique(unname(methods))
  if ("active" %in% methods && identical(pl_or(active$normalization$info$feature_rule, "deviance"), "deviance"))
    methods <- setdiff(methods, a$expr$method)
  list(a = active, data = data, graph = graph[c("ids","idx","k","settings","search","versions")],
       partition = partition[c("membership","resolution","seed","n_iterations","beta")],
       gene = gene, mode = mode, methods = methods,
       provisional = !identical(r$settings$correction, "no"))
}

# Reprocess from the observed matrix, preserving PCA dimensions, graph settings and Leiden seed.
pl_thin_refit <- function(spec, counts, method) {
  a <- spec$a
  if (method != "active") {
    a$expr$method <- method
    a$expr$target <- if (method == "target_fixed") a$run$settings$target_fixed else a$expr$target
    a$normalization$info <- list(feature_rule = "deviance", theta = 100, clip = sqrt(length(a$run$retained)))
  }
  if (ncol(counts) <= spec$graph$k) stop("Too few cells to preserve the original neighbor count.")
  if (any(Matrix::colSums(counts) == 0)) stop("A retained cell has zero counts. Fixed cells cannot be dropped silently.")
  fit <- pl_analysis_refit(a, spec$graph, spec$partition, counts)
  # Keep integer neighbor indices and their exact ordered IDs, never a second copy of expression.
  list(graph = fit$graph[c("ids", "idx", "k")], partition = fit$partition["membership"],
       info = fit$info, genes = fit$genes, target = fit$target, method = fit$method)
}

# A descriptive marker is enriched in the pooled RNA of one frozen group versus all others.
# Only original barcodes with a known group can enter this check, even if repeat QC adds cells.
pl_thin_markers <- function(counts, frozen, top = 10L) {
  groups <- unique(as.character(frozen))
  membership <- match(as.character(frozen[colnames(counts)]), groups)
  known <- which(!is.na(membership))
  # Pool once using a sparse cell-to-group indicator. Lost groups get zero columns.
  indicator <- Matrix::sparseMatrix(i = known, j = membership[known], x = rep(1, length(known)),
                                    dims = c(ncol(counts), length(groups)))
  pooled <- counts %*% indicator
  total <- Matrix::rowSums(pooled)
  depth <- sum(total)
  ids <- rownames(counts)
  stats::setNames(lapply(seq_along(groups), function(i) {
    inside <- as.numeric(pooled[, i])
    n <- sum(inside)
    if (n == 0 || n == depth) return(NULL)       # No group or no comparison population.
    # Multiply the share difference by the same positive denominator n * (depth - n) for every gene.
    excess <- inside * depth - total * n
    positive <- which(excess > 0)
    rank <- order(-excess[positive], ids[positive], method = "radix")
    ids[positive[head(rank, top)]]
  }), groups)
}

pl_thin_marker_recovery <- function(before, after) {
  do.call(rbind, lapply(names(before), function(group) {
    old <- before[[group]]
    new <- after[[group]]
    shared <- if (length(old) && !is.null(new)) length(intersect(old, new)) else NA_integer_
    data.frame(original = group, markers_before = length(old), markers_kept = shared,
      baseline_rank = paste(old, collapse = " · "), trial_rank = paste(new, collapse = " · "))
  }))
}

# Unthinned control once, each requested loss level repeated with independently recorded seeds.
pl_thin_study <- function(spec, levels, seeds) {
  if (length(seeds) < 2 || anyDuplicated(seeds) || any(!is.finite(seeds) | seeds != floor(seeds) |
      seeds < 1 | seeds > .Machine$integer.max)) stop("Use at least two different positive whole-number seeds.")
  levels <- unique(c(1, levels))
  if (!all(is.finite(levels) & levels > 0 & levels <= 1)) stop("Invalid sampling probability.")
  plan <- rbind(data.frame(retention = 1, seed = 0L), expand.grid(retention = levels[-1], seed = seeds))
  runs <- nrow(plan) * length(spec$methods)
  # Reserve graph and table histories before computing anything expensive.
  workspace <- pl_sparse_mib(spec$data$counts) + runs * (as.double(ncol(spec$data$counts)) *
    (180 + 8 * spec$graph$k) + 16 * nrow(spec$data$counts)) / 2^20
  if (workspace > pl_memory_limit()) stop("The sampling history exceeds the memory budget. Choose fewer repeats, methods or levels.")
  reference <- list(active = spec[c("graph", "partition")])
  history <- trials <- list()
  ids <- spec$a$run$retained
  y <- spec$data$counts[spec$gene, ids]
  reference$active$markers <- pl_thin_markers(spec$data$counts, spec$partition$membership)
  for (i in seq_len(nrow(plan))) {
    # Sharing this sparse draw is essential. Different methods see the exact same molecules.
    keep <- plan$retention[i]
    draw <- pl_thin_counts(spec$data$counts, keep, plan$seed[i])
    fingerprint <- pl_hash(draw)
    empty <- colnames(draw)[Matrix::colSums(draw) == 0]
    selection <- tryCatch({
      if (spec$mode == "fixed") ids else {
        data <- spec$data
        data$counts <- draw
        run_pipeline(data, spec$a$run$settings)$retained
      }
    }, error = identity)
    for (method in spec$methods) {
      start <- proc.time()[["elapsed"]]
      warn <- character()
      j <- length(history) + 1L
      method_name <- if (method == "active") paste("current", spec$a$expr$method) else method
      record <- data.frame(trial = j, mode = spec$mode, method = method_name,
        retention = keep, seed = plan$seed[i], matrix_id = fingerprint, zeros = length(empty),
        target = NA_real_, feature_rule = "", genes = NA_integer_, solver = "",
        retained = NA_integer_, lost = NA_integer_, gained = NA_integer_, links = NA_integer_,
        eligible = NA_integer_, ari = NA_real_, marker_kept = NA_integer_, marker_before = sum(y > 0),
        provisional = spec$provisional, markers_before = NA_integer_, markers_kept = NA_integer_,
        groups_unassessed = NA_integer_, status = "failed", notes = "", seconds = NA_real_)
      result <- tryCatch(withCallingHandlers({
        if (inherits(selection, "error")) stop(selection)
        record$retained <- length(selection)
        record$lost <- length(setdiff(ids, selection))
        record$gained <- length(setdiff(selection, ids))
        positive <- selection[draw[spec$gene, selection] > 0]
        record$marker_kept <- sum(ids[y > 0] %in% positive)
        if (keep != 1 && is.null(reference[[method]])) stop("This method's 100% control failed.")
        observed <- draw[, selection, drop = FALSE]
        fit <- pl_thin_refit(spec, observed, method)
        if (keep == 1 && method != "active") {
          reference[[method]] <- fit
          reference[[method]]$markers <- pl_thin_markers(observed, fit$partition$membership)
        }
        base <- reference[[method]]
        # Compare raw RNA counts within the SAME frozen groups. Refitted clusters never choose this ranking.
        after <- if (keep == 1 && identical(selection, base$graph$ids)) base$markers else
          pl_thin_markers(observed, base$partition$membership)
        markers <- pl_thin_marker_recovery(base$markers, after)
        comparable <- !is.na(markers$markers_kept)
        record$groups_unassessed <- sum(!comparable)
        if (any(comparable)) {
          record$markers_before <- sum(markers$markers_before[comparable])
          record$markers_kept <- sum(markers$markers_kept[comparable])
        }
        changes <- pl_link_changes(base$graph, fit$graph)
        groups <- pl_group_changes(base$partition$membership, fit$partition$membership)
        record$target <- pl_or(fit$target, NA_real_)
        record$feature_rule <- fit$info$feature_rule
        record$genes <- length(fit$genes)
        record$solver <- fit$info$solver
        record$links <- changes$kept
        record$eligible <- changes$links
        record$ari <- groups$ari
        record$status <- "ok"
        c(fit, list(links = changes$rows, groups = groups$pairs, markers = markers, empty = empty, positive = positive))
      }, warning = function(w) {
        warn <<- unique(c(warn, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }), error = function(e) list(error = conditionMessage(e), empty = empty))
      record$notes <- paste(c(result$error, warn, result$info$warnings), collapse = " · ")
      record$seconds <- proc.time()[["elapsed"]] - start
      history[[j]] <- record
      trials[[j]] <- result
    }
  }
  list(summary = do.call(rbind, history), trials = trials, reference = reference, gene = spec$gene, positive = ids[y > 0])
}

# Keep a positional record in the private export. A row index refers to the candidate list
# captured once per attempt. A missing group means the barcode did not enter that fit.
pl_thin_private_trials <- function(result, candidates) {
  tab <- result$summary
  encode <- function(groups) as.character(jsonlite::toJSON(unname(as.character(groups[candidates])),na="null"))
  tab$baseline_groups <- tab$trial_groups <- tab$trial_parameters <- NA_character_
  for (i in seq_len(nrow(tab))) {
    # Include the actual original partition, even if the 100% refit selected different groups.
    if (tab$retention[i]==1) {
      method <- if (startsWith(tab$method[i],"current ")) "active" else tab$method[i]
      base <- result$reference[[method]]$partition$membership
      if (length(base)) tab$baseline_groups[i] <- encode(base)
    }
    fit <- result$trials[[i]]
    if (is.null(fit$partition)) next
    tab$trial_groups[i] <- encode(fit$partition$membership)
    # Hash the ordered fitted gene IDs. Never retain a second matrix, graph or model object.
    info <- fit$info[intersect(names(fit$info),c("solver","feature_rule","mask_solver","theta","clip","seed","pca"))]
    info$pca$n_dropped <- length(info$pca$dropped)
    info$pca$dropped <- NULL
    info$genes_id <- pl_hash(fit$genes)
    tab$trial_parameters[i] <- as.character(jsonlite::toJSON(info,auto_unbox=TRUE,na="null",digits=NA))
  }
  tab
}

# Labels are consulted only after fitting. Missing endpoints never count as disagreements.
pl_thin_evidence <- function(graph, labels, protein = FALSE) {
  x <- labels[graph$ids]
  if (is.null(x)) x <- rep(NA_character_, length(graph$ids))
  if (protein) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & !is.finite(y))) stop("Use a numeric protein measurement for each measured cell.")
    x <- y
  }
  neighbors <- matrix(x[graph$idx], nrow = length(x))
  usable <- !is.na(x) & !is.na(neighbors)
  n <- sum(usable)
  # A numerical assay is evaluated by absolute differences, never by exact equality.
  d <- if (protein) abs(neighbors - x) else neighbors == x
  list(known = sum(!is.na(x)), links = n, agreement = if (n) mean(d[usable]) else NA_real_)
}


# Recreate the exact draw from the original candidates, before restricting to shared cells.
pl_thin_draw <- function(counts, retention, seed, matrix_id) {
  draw <- pl_thin_counts(counts, retention, seed)
  if (!identical(pl_hash(draw), matrix_id))
    stop("These counts no longer match the saved draw. Run the sampling experiment again.")
  draw
}

# Align classifier results by cell ID. Pruned calls are uncertain, even if both are missing.
pl_thin_compare_calls <- function(old, new, ids) {
  get_calls <- function(tab) {
    if (anyDuplicated(tab$barcode) || !setequal(tab$barcode, ids))
      stop("A cell type run changed the list of barcodes. No calls were compared.")
    out <- as.character(tab$pruned[match(ids, tab$barcode)])
    out[!nzchar(trimws(out))] <- NA_character_
    out
  }
  before <- get_calls(old)
  after <- get_calls(new)
  data.frame(barcode=ids, before_call=before, after_call=after, changed=before != after)
}

# Run on demand in the annotation worker. Both sides use the same cells, symbols and atlas.
pl_thin_classify <- function(counts, features, ids, retention, seed, matrix_id, ref_id, ref_path) {
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% colnames(counts)))
    stop("There are no comparable cells for this trial. Check retention and quality control.")
  if (pl_sparse_mib(counts) * 3 > pl_memory_limit())
    stop("The paired annotation would exceed the memory budget. Try a smaller capture.")
  draw <- pl_thin_draw(counts, retention, seed, matrix_id)
  run_one <- function(mat) {
    sl <- pl_symbol_layer(mat[, ids, drop=FALSE], features)
    if (any(Matrix::colSums(sl$counts) == 0)) stop("A cell has no usable counts after matching symbols.")
    out <- pl_run_singler(sl$counts, ids, ref_id, ref_path)
    list(raw=out$raw, hash=unname(out$sha256), matched=out$matched,
         duplicates=length(sl$dropped_ids), versions=out$versions)
  }
  old <- run_one(counts)
  new <- if (retention == 1) old else run_one(draw)
  if (!identical(old$hash, new$hash)) stop("The annotation reference changed during this comparison.")
  rows <- pl_thin_compare_calls(old$raw, new$raw, ids)
  list(rows=rows, changed=sum(rows$changed, na.rm=TRUE), paired=sum(!is.na(rows$changed)),
       uncertain=sum(is.na(rows$changed)), hash=old$hash, matched=old$matched,
       dropped=old$duplicates, versions=old$versions)
}

# A frozen-label vote is a sensitivity probe. Ties and absent labels stay unassigned.
pl_thin_vote <- function(graph, labels) {
  if (is.null(labels)) return(NULL)
  x <- labels[graph$ids]
  x[!nzchar(trimws(x)) | x %in% c("Missing", "Unknown", "Unreviewed", "Rejected", "Unresolved")] <- NA_character_
  votes <- vapply(seq_along(graph$ids), function(i) {
    tab <- table(x[graph$idx[i, ]])
    if (!length(tab) || sum(tab == max(tab)) != 1L) NA_character_ else names(which.max(tab))
  }, character(1))
  stats::setNames(votes, graph$ids)
}
