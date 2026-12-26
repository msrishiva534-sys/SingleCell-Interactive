# Preserve every competitor including zero intersections and tied best matches.
pl_withhold_matches <- function(old, new, group) {
  full <- pl_group_changes(old, new)                         # Sparse intersections keyed by barcode.
  if (length(full$only_before) || length(full$only_after)) stop("The retained cohorts differ.")
  pairs <- full$pairs
  if (length(group) != 1L || !group %in% pairs$before) stop("Select one reference group.")
  hit <- pairs[pairs$before == group, , drop = FALSE]         # Keep positive overlaps irrespective of labels.
  zero <- pairs[!duplicated(pairs$after) & !pairs$after %in% hit$after, , drop = FALSE]
  if (nrow(zero)) {
    # A disjoint group still has a size and merger status, but no shared members.
    zero$before <- as.character(group)
    zero$n_before <- hit$n_before[1]
    zero$split <- hit$split[1]                                # Splitting describes the reference group.
    zero$shared <- 0L
    zero$union <- zero$n_before + zero$n_after
    zero$jaccard <- 0
    zero$best <- zero$tied <- FALSE
  }
  all <- rbind(hit, zero)                                     # Sort for reading, never to break a tie.
  all[order(-all$jaccard, all$after), , drop = FALSE]
}

# Show the candidate in the reference before hiding it. Keep imported observations separate.
pl_withhold_counts <- function(a, gene, total, members) {
  ids <- colnames(a$expr$counts)
  raw <- a$run$raw
  if (length(gene) != 1L || !gene %in% rownames(raw) || !all(ids %in% colnames(raw)))
    stop("The imported gene or a retained barcode is unavailable.")
  observed <- as.numeric(raw[gene, ids])                      # Align raw columns after any exclusions.
  if (any(!is.finite(observed))) stop("An imported count is unavailable.")
  d <- pl_deviance_terms(list(counts = a$expr$counts, totals = total), gene)
  data.frame(barcode = ids, member = ids %in% members, observed = observed, input = d$count,
             before = d$total, after = d$total - d$count, expected = d$expected, deviance = d$contribution)
}

# Send the accepted matrix plus the candidate's imported and marker rows and applied model.
pl_withhold_args <- function(a, graph, partition, gene, group, example, design = NULL) {
  if (example && is.null(design)) gene <- "GP9"                                  # Only the single-gene lesson forces GP9.
  if (!length(gene) || !all(gene %in% rownames(a$expr$counts))) stop("Choose a measured gene ID.")
  ids <- a$run$retained
  slim <- a[c("key", "capture", "settings")]
  slim$fit <- a$fit[c("scores", "genes", "seed", "solver")]
  slim$normalization <- list(info = a$normalization$info[c("solver", "theta", "clip", "feature_rule", "warnings")])
  slim$expr <- a$expr[c("counts", "method", "target")]
  if (is.null(design)) slim$expr$log <- a$expr$log[gene, ids, drop = FALSE]          # Marker ranks use nonnegative log expression.
  slim$run <- list(retained = ids, raw = a$run$raw[gene, ids, drop = FALSE],
                   # A median target changes when a withheld gene changes the library totals.
                   settings = list(target_rule = a$run$settings$target_rule,
                                   artifact = list(layer = a$run$settings$artifact$layer)))
  list(a = slim, graph = graph, partition = partition, gene = gene, group = group, example = example, design = design)
}

# Replicate the lesson's five-group Ward cut on Euclidean distances in the 30-PC fit.
pl_withhold_ward <- function(scores) {
  stats::cutree(stats::hclust(stats::dist(scores), method = "ward.D2"), k = 5L)
}

pl_withhold_study <- function(a, graph, partition, gene, group, example, design = NULL) {
  panel <- !is.null(design)                                  # A panel is removed jointly in one refit.
  ids <- a$run$retained
  x <- a$expr$counts
  method <- a$expr$method
  corrected <- identical(a$run$settings$artifact$layer, "corrected")
  # Ordinary trials start from the active analysis, including any accepted correction.
  original <- list(graph = graph, partition = partition, scores = a$fit$scores, genes = a$fit$genes,
                   info = list(warnings = a$normalization$info$warnings),  # Preserve any warning at step zero locally.
                   totals = Matrix::colSums(x), target = if (method %in% pl_depth_methods) a$expr$target)
  initial <- character()
  ward <- NULL
  if (example) {
    # Require compatible settings. Never change the active model to make the example fit.
    if (!isTRUE((panel || gene == "GP9") && !corrected && nrow(x) == 230L && ncol(x) == 80L &&
                identical(pl_or(a$normalization$info$feature_rule, "deviance"), "deviance") &&
                method == "target_fixed" && a$expr$target == 10000 && a$settings$n >= 230 &&
                a$settings$scale && ncol(a$fit$scores) == 30 && graph$settings$npcs == 30 &&
                graph$k == 15 && graph$metric == "euclidean" && partition$resolution == 1 &&
                partition$seed == 42 && partition$n_iterations == 2 && partition$beta == 0.01))
      stop("Use all 80 original small PBMC cells, fixed 10,000, all 230 genes, 30 scaled PCs, ",
           "30 graph PCs, Euclidean k = 15, Leiden resolution 1 and seed 42.")
    initial <- c("PPBP", "PF4")
    original <- pl_withhold_refit(a, graph, partition, initial)
    anchor <- "ATCATCTGACACCA"                               # A named observation independent of cluster labels.
    group <- original$partition$membership[[anchor]]
    tree <- pl_withhold_ward(original$scores)
    ward_ids <- names(tree)[tree == tree[[anchor]]]           # Freeze the Ward IDs before GP9 leaves the matrix.
  }
  old <- original$partition$membership
  if (length(group) != 1L || !group %in% old) stop("Select a group in the active Leiden result.")
  members <- names(old)[old == group]                         # Freeze the original Leiden group.
  if (example && !setequal(members, ward_ids))
    stop("Ward and Leiden disagree on the starting cells here. Use a single-gene trial to inspect this fit.")
  if (!panel && length(gene) != 1L) stop("Withhold exactly one candidate gene ID.")
  trial <- pl_withhold_refit(a, graph, partition, c(initial, gene))
  new <- trial$partition$membership
  matches <- pl_withhold_matches(old, new, group)             # Compare memberships, never arbitrary cluster numbers.
  links <- pl_link_changes(original$graph, trial$graph)        # Keep every lost, retained and gained destination.
  tab <- if (panel) pl_panel_counts(a, gene, original$totals, members) else
    pl_withhold_counts(a, gene, original$totals, members)
  stopifnot(identical(ids, tab$barcode), all(tab$after == trial$totals[ids]))
  if (example) {
    # Trace the initial mask back to the full panel using measured rows from the bundled example.
    tab$full <- as.numeric(Matrix::colSums(x))
    tab$PPBP <- as.numeric(x["PPBP", ids])
    tab$PF4 <- as.numeric(x["PF4", ids])
    stopifnot(all(tab$full - tab$PPBP - tab$PF4 == tab$before))
    # Score each Ward solution against the same 228-gene membership.
    score <- function(scores) max(pl_withhold_matches(tree, pl_withhold_ward(scores), tree[[anchor]])$jaccard)
    ward <- c(full = score(a$fit$scores), reference = 1, trial = score(trial$scores))
  }
  # AUC counts cross-group wins, giving tied expression half credit.
  # For a panel the marker is its pooled share. Never add log values together.
  expression <- if (example || panel) log1p((tab$input / tab$before) * a$expr$target) else as.numeric(a$expr$log[gene, ids])
  n <- length(members)
  pairs <- as.double(n) * (length(ids) - n)
  wins <- sum(rank(expression, ties.method = "average")[tab$member]) - n * (n + 1) / 2
  # Repeat Leiden on each unchanged graph to separate seed variation from removal.
  first <- pl_seed_check(original$graph, original$partition)
  second <- pl_seed_check(trial$graph, trial$partition)
  info <- trial$info
  # Named vectors become anonymous JSON arrays. Retain a key for each fitted package version.
  info$versions <- as.list(info$versions)
  if (info$feature_rule == "sct_residual_variance") {
    # Switching away from SCT can leave the feature ranking dependent on both of these packages.
    for (package in c("sctransform", "glmGamPoi")) info$versions[[package]] <- pl_pkg_version(package)
  }
  # Package messages can contain private IDs. Only export method settings and computed summaries.
  recipe <- list(parent = a$key, method = method, corrected = corrected, target_before = original$target,
    target_after = trial$target, requested_features = a$settings$n, scale = a$settings$scale,
    marker_log_target = a$expr$target, pca_package = list(irlba = pl_pkg_version("irlba")),
    genes_before = unname(original$genes), genes_after = unname(trial$genes),
    graph = graph$settings, effective_k = graph$k, search = graph$search, versions = as.list(graph$versions),
    leiden = partition[c("resolution", "seed", "objective", "n_iterations", "beta", "backend")],
    repeat_seed = first$repeat_seed, wins = wins, pairs = pairs, warning_count = length(info$warnings),
    model = info[intersect(names(info), c("solver", "versions", "seed", "feature_rule", "mask_solver", "theta", "clip", "pca"))])
  if (length(a$settings$include_genes)) {
    # Preserve even requested IDs that passed the cutoff on their own. Their rank can change on refit.
    recipe$markers_before <- setdiff(a$settings$include_genes, initial)
    recipe$markers_after <- setdiff(recipe$markers_before, gene)
  }
  joint <- NULL
  if (panel) {
    # Save reproducible settings, keeping external label text out of the recipe.
    recipe$panel <- list(draws = design$draws, seed = design$seed, tolerance = design$tolerance,
      stratified = !is.null(design$strata), selection = if (example) "post hoc centroid ranking" else "user selection",
      rng = "Mersenne-Twister / Inversion / Rejection", matching = "greedy log1p counts and detection v1")
    joint <- list(ids = gene, profile = pl_panel_profile(a, gene, members),
      ward = if (example) pl_withhold_matches(tree, pl_withhold_ward(trial$scores), tree[[anchor]]),
      controls = pl_panel_compare(a, graph, partition, initial, gene, members, group, original,
                                  if (example) tree, design))
    # Numeric codes reproduce strata in the export without copying user-provided label text.
    if (length(design$strata)) joint$label_index <- match(design$strata[ids], joint$controls$labels)
  }
  # Complete every requested prefix before publishing a new result to the session.
  curve <- NULL
  if (!is.null(design$curve)) {
    curve <- pl_curve_scan(a, graph, partition, initial, original, trial, group, design$curve, first$repeat_seed)
    recipe$curve <- curve$plan                               # Only the plan enters JSON, never barcode-bearing messages.
  }
  list(curve = curve, panel = joint, fit_key = a$key, capture = a$capture, ids = ids, example = example, gene = gene, group = group,
       omitted = trial$omitted, members = members, before = original$totals, after = trial$totals,
       reference = old, trial = new, coordinates = original$scores[, seq_len(min(2L, ncol(original$scores))), drop = FALSE],
       matches = matches, links = links, counts = tab, ward = ward, recipe = recipe,
       repeat_ari = c(reference = first$ari, trial = second$ari), warnings = info$warnings, messages = info$messages,
       # Show how an unchanged count acquires a different logged value in the lesson.
       retained_gene = if (example && !panel) stats::setNames(as.numeric(x["GNG11", ids]), ids))
}
