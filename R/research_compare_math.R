# A study never adopts a fit. The database of attempts is owned by this session.
# Freeze numeric objects, not the reactive controls that can change between jobs.
pl_study_base <- function(a, graph, partition, gene, meta = NULL, labels = list()) {
  if (is.null(a$fit)) stop("Click Run through PCA above.")
  if (is.null(graph)) stop("Open Neighbors and click Build neighbor graph.")
  if (is.null(partition$membership)) stop("Run Leiden in Clusters or choose Build graph, maps and clusters in Neighbors.")
  ids <- a$run$retained
  if (!identical(a$key, graph$fit_key) || !identical(ids, graph$ids) ||
      !identical(ids, names(partition$membership)) || !identical(ids, rownames(a$fit$scores)) ||
      !identical(ids, colnames(a$expr$counts))) stop("Rebuild the graph and Leiden on the current cells.")
  if (!isTRUE(gene %in% rownames(a$expr$counts))) stop("Select a gene before freezing.")
  if (!is.null(meta)) {
    if (anyDuplicated(meta$barcode) || any(!meta$barcode %in% colnames(a$run$raw)) ||
        any(meta$capture != a$capture)) stop("Review the sample sheet for this capture.")
    meta <- meta[intersect(c("capture", "barcode", "cell_type", "donor", "condition", "batch", "sample"), names(meta))]
  }
  if (length(labels) && (is.null(names(labels)) || anyDuplicated(names(labels)) ||
      any(!nzchar(names(labels))))) stop("Use distinct names for the label sources before freezing.")
  if (any(vapply(labels, function(x) is.null(names(x)) || anyDuplicated(names(x)) > 0, logical(1))))
    stop("Check that every annotation identifies its cells uniquely.")
  # Retain features and provenance, but never duplicate a large result inside a list of trials.
  key <- pl_hash(a$key, graph$settings, graph$idx, partition, gene, meta, labels)
  list(a = a, graph = graph, part = partition, gene = gene, meta = meta, labels = labels, key = key)
}

pl_study_settings <- function(base) {
  a <- base$a
  list(capture = a$capture, source = a$source, study = base$key, fit = a$key, gene = base$gene,
       RNA = a$expr$method, workflow = a$normalization$method, target = a$expr$target,
       run = a$run$id, parent = a$run$parent, feature_count = length(a$fit$genes),
       QC = a$run$settings, PCA = a$settings, actual_PCs = ncol(a$fit$scores),
       path = a$normalization$path, graph = base$graph$settings,
       clustering = base$part[c("resolution","seed","n_iterations","beta","objective","backend")],
       versions = c(a$versions, base$graph$versions, a$normalization$versions))
}

# Do not call a constant expression vector uncorrelated. It has no defined rank correlation.
pl_study_rho <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || length(unique(x[ok])) < 2L || length(unique(y[ok])) < 2L) return(NA_real_)
  stats::cor(x[ok], y[ok], method = "spearman")
}

# Group on labels that were frozen BEFORE the experiment. Never pass these labels to the solver.
pl_study_depth <- function(scores, graph, totals, expression, baseline, meta) {
  ids <- graph$ids
  score <- scores[, seq_len(graph$settings$npcs), drop = FALSE]
  factors <- list(all = rep("All cells", length(ids)), population = unname(baseline[ids]))
  for (field in intersect(names(meta), c("cell_type","donor","batch","sample","condition")))
    factors[[field]] <- as.character(meta[[field]][match(ids, meta$barcode)])
  # Return an inspectable PC-by-PC rank statistic and an orientation-independent fraction.
  # Strata use first-appearance order, like rowsum(..., reorder = FALSE) in pl_population_depth.
  by_field <- lapply(names(factors), function(field) {
    labels <- factors[[field]]
    labels[!nzchar(trimws(labels))] <- NA_character_
    if (all(is.na(labels))) return(NULL)
    groups <- unique(labels[!is.na(labels)])
    index <- match(labels, groups)
    size <- tabulate(index, nbins = length(groups))
    fraction <- pl_population_depth(score, graph, totals, index, size)
    available <- which(size >= 3L)
    if (!length(available)) return(NULL)
    # Do not materialize millions of tiny data frames for a mistaken barcode-as-donor sheet.
    if (length(available) * ncol(score) > 100000L) stop("Too many metadata strata. Check sample and donor IDs.")
    members <- split(seq_along(ids), index)
    do.call(rbind, lapply(available, function(j) {
      at <- members[[as.character(j)]]
      depth <- log(totals[at])
      data.frame(field = field, group = groups[j], n = size[j], pc = colnames(score),
        rho = vapply(seq_len(ncol(score)), function(k) pl_study_rho(depth, score[at, k]), numeric(1)),
        gene_rho = pl_study_rho(depth, expression[at]), space = fraction[j])
    }))
  })
  do.call(rbind, by_field)
}

# A within-donor slope can miss a shift in the average between donors. Measure that shift separately.
# Input rows already match the frozen metadata by barcode. Scores cover precisely the graph PCs.
pl_study_between <- function(cells, graph) {
  fields <- intersect(c("donor", "batch"), names(cells))
  if (!length(fields)) return(NULL)
  pcs <- paste0("PC", seq_len(graph$settings$npcs))
  scores <- as.matrix(cells[pcs])
  # Apply the cosine geometry only to the whole-space measure, as for pl_population_depth.
  space <- scores
  if (identical(graph$settings$metric, "cosine")) {
    lengths <- sqrt(rowSums(scores^2))
    if (any(lengths == 0)) stop("Cosine scores need nonzero lengths.")
    space <- scores / lengths
  }
  do.call(rbind, lapply(fields, function(field) {
    label <- as.character(cells[[field]])
    known <- !is.na(label) & nzchar(trimws(label))
    # Group sums of centered values give the numerator without constructing a cell-by-cell matrix.
    parts <- function(x, measure) {
      x <- as.matrix(x)
      keep <- known & rowSums(!is.finite(x)) == 0L
      n <- sum(keep)
      index <- match(label[keep], unique(label[keep]))
      sizes <- tabulate(index)
      groups <- length(sizes)
      between <- total <- rep(NA_real_, ncol(x))
      if (n) {
        v <- x[keep, , drop = FALSE]
        v <- sweep(v, 2L, v[1, ], "-")               # Constant columns must give exact zero spread.
        v <- sweep(v, 2L, colMeans(v), "-")
        between <- colSums(rowsum(v, index, reorder = FALSE)^2 / sizes)
        total <- colSums(v^2)
      }
      # Combine sums before dividing so a weak PC does not count as much as a strong one.
      if (length(measure) == 1L) {
        between <- sum(between)
        total <- sum(total)
      }
      why <- if (!n) "No labeled measurements" else if (groups < 2L) "Only one group" else
        if (groups == n) "One cell per group" else ifelse(total == 0, "No variation", "")
      data.frame(field = field, measure = measure, measured = n, missing = nrow(cells) - n,
                 groups = groups, smallest = if (groups) min(sizes) else NA_integer_,
                 between = between, total = total,
                 share = if (groups >= 2L && groups < n) ifelse(total > 0, pmin(1, between / total), NA_real_) else NA_real_,
                 reason = why, row.names = NULL)
    }
    rbind(parts(log(cells$total), "Log total"), parts(cells$expression, "Selected gene"),
          parts(space, "Graph PCs"), parts(scores, pcs))
  }))
}

# All numerical routes arrive at this small common description of a fit.
pl_study_view <- function(base) {
  a <- base$a
  values <- pl_input_values(a$expr)
  list(fit = a$fit, graph = base$graph, part = base$part, totals = a$expr$totals,
       target = if (a$expr$method %in% pl_depth_methods) a$expr$target else NA_real_,
       method = a$expr$method, scale = a$settings$scale,
       rule = pl_or(a$normalization$info$feature_rule, "deviance"),
       expression = if (base$gene %in% rownames(values)) as.numeric(values[base$gene, ]),
       info = a$normalization$info)
}

pl_study_alternative <- function(base, mode, choice, parameter = NULL, current = NULL) {
  a <- base$a
  g <- base$graph
  p <- base$part
  view <- pl_study_view(base)
  x <- a$expr$counts
  genes <- a$fit$genes
  values <- pl_input_values(a$expr)
  seed <- a$fit$seed
  npc <- ncol(a$fit$scores)
  n <- a$settings$n
  requested <- a$settings$include_genes
  settings <- g$settings
  resolution <- p$resolution
  same_basis <- FALSE
  # Test one previously adopted analysis against another, even if the cell set changed.
  if (mode == "step") {
    if (choice == "snapshot") {
      if (is.null(current) || !identical(a$source, current$a$source) ||
          !identical(a$capture, current$a$capture)) stop("Choose a fit from the same capture.")
      current$gene <- base$gene
      return(pl_study_view(current))
    }
    if (choice == "withhold_counts") {
      changed <- pl_withhold_refit(a, g, p, base$gene)
      return(list(fit = list(scores = changed$scores, genes = changed$genes, seed = seed,
                             weights = changed$weights, dropped = changed$info$pca$dropped,
                             solver = changed$info$pca$solver),
        graph = changed$graph, part = changed$partition, totals = changed$totals,
        target = pl_or(changed$target, NA_real_), method = changed$method, scale = a$settings$scale,
        rule = paste(changed$info$feature_rule, "without", base$gene, "including in totals"), info = changed$info))
    }
    if (choice == "include_pca") {
      if (base$gene %in% genes) stop("This gene is already in PCA.")
      if (!base$gene %in% rownames(values)) stop("This layer has no fitted value for that gene. Inspect the raw counts.")
      genes <- union(genes, pl_include_ids(base$gene, rownames(values)))
      view$rule <- paste("Add",base$gene,"only to PCA. Totals unchanged.")
    } else if (choice == "withhold_pca") {
      if (!base$gene %in% genes) stop("This gene was already outside PCA. Choose a fitted gene and freeze again.")
      genes <- setdiff(genes, base$gene)
      view$rule <- paste("Omit", base$gene, "only from PCA. Totals unchanged.")
    } else if (choice == "features") {
      rank <- pl_feature_scores(x, a$expr$totals, pl_integer(parameter, "Feature count"))
      rank <- pl_include_ranked(rank,requested)
      genes <- rank$gene[rank$selected]
      if (!all(genes %in% rownames(values))) stop("The active layer lacks those genes. Use a log fit first.")
      view$rule <- "Count deviance with ties"
    } else {
      same_basis <- TRUE
      if (choice == "dimensions") {
        settings$npcs <- pl_integer(parameter, "Graph PC count")
        if (settings$npcs > npc) stop("Fit more PCs before using that many in the graph.")
      } else if (choice == "neighbors") {
        settings$k <- pl_integer(parameter, "Neighbor count")
        if (settings$k >= ncol(x)) stop("Choose fewer neighbors than retained cells.")
      } else if (choice == "metric") {
        settings$metric <- match.arg(parameter, c("euclidean","cosine"))
      } else if (choice == "resolution") resolution <- as.numeric(parameter)
      else if (choice == "annotation") {
        if (!setequal(g$ids, current$graph$ids))
          stop("Compare labels for the same retained cells. First use a current-run comparison to inspect changes to the cohort.")
        return(view)
      }
      else stop("Select a supported sensitivity experiment.")
    }
  } else {
    if (!mode %in% c("controlled", "workflow")) stop("Choose controlled or complete workflows.")
    if (choice == "wagner" && mode != "workflow") stop("The all-gene preset changes several steps. Choose complete workflows.")
    if (choice != "repeat") {
      if (!choice %in% pl_preview_methods) stop("Choose a supported normalization.")
      full <- mode == "workflow"
      if (full) {
        # Public recipes specify their masks explicitly. A complete workflow may change the gene list.
        if (choice == "pearson") {
          v <- pl_pearson_variance(x)
          genes <- names(v)[pl_top_ties(v, n)]
          # A zero variance here means no fitted signal or no counts. Keep the request in the reference.
          if (length(requested)) genes <- union(genes,requested[v[requested] > 0])
        } else if (choice %in% c(pl_log_methods, "freeman_tukey")) {
          ranks <- pl_feature_scores(x, a$expr$totals, n)
          ranks <- pl_include_ranked(ranks,requested)
          genes <- ranks$gene[ranks$selected]
        }
        view$scale <- !choice %in% c("sct", "pearson", "wagner")
        if (choice == "wagner") settings$metric <- "euclidean"
      }
      # Use the same package fit in both modes. Controlled PCA requires every frozen ID, in order.
      layer <- pl_trial_layer(x, genes, choice, a$run$settings$target_fixed, n,
                              a$expr$target, 100, seed, frozen_sct = !full && choice == "sct",
                              include_genes = requested)
      values <- layer$values
      if (full) {
        genes <- layer$genes
        if (choice == "scran") {
          # Model log2 counts divided by the same estimated factors used in this workflow.
          model <- scran::modelGeneVar(values / log(2))
          genes <- scran::getTopHVGs(model, n = n)
          if (length(requested)) genes <- union(genes,requested)
        }
        view$rule <- switch(choice, pearson = "Pearson residual variance", sct = "SCT v2 residual variance",
          wagner = "all_variable", scran = "modelGeneVar on pooled-factor log counts", "deviance")
      } else view$rule <- "Frozen gene IDs in original order"
      if (!all(genes %in% rownames(values)))
        stop("The method cannot provide every frozen gene. Inspect eligibility or use complete workflows.")
      view$target <- if (choice %in% c(pl_depth_methods, "wagner")) layer$target else NA_real_
      view$method <- choice
      view$info <- layer$info
    }
  }
  fit <- if (same_basis) a$fit else pl_fit_layer(values, genes, npc, view$scale, seed)
  marker_only <- mode == "step" && choice %in% c("include_pca","withhold_pca")
  if (marker_only && (!identical(fit$genes,genes) || ncol(fit$scores) != npc))
    stop("The marker comparison lost a varying feature or PC. Review that gene and the fitted rank.")
  if (mode == "controlled" && (!identical(fit$genes, a$fit$genes) || ncol(fit$scores) != npc))
    stop("The selected transformation lost a gene or principal component. Use complete workflows or revise the baseline.")
  if (ncol(fit$scores) < settings$npcs) stop("This fit lost PC rank. Use fewer components in the baseline graph.")
  graph <- if (same_basis && identical(g$settings, settings)) g else
    pl_graph(fit$scores, settings$npcs, settings$k, settings$metric)
  if ((mode == "controlled" || marker_only) && (!identical(g$ids,graph$ids) ||
      !identical(g$settings, graph$settings) || !identical(g$search, graph$search)))
    stop("The graph search changed. Controlled comparison stopped.")
  view$fit <- fit
  view$graph <- graph
  view$part <- pl_leiden(graph, resolution, p$seed, p$n_iterations, p$beta)
  view$expression <- if (base$gene %in% rownames(values)) as.numeric(values[base$gene, ])
  view
}

# Track quantities for every cell, including cells lost from a changed QC mask.
pl_study_rows <- function(view, base) {
  g <- view$graph
  scores <- view$fit$scores[, seq_len(g$settings$npcs), drop = FALSE]
  ids <- g$ids
  stopifnot(identical(ids, rownames(scores)), identical(ids, names(view$part$membership)))
  if (!is.null(names(view$totals)) && !identical(ids, names(view$totals)))
    stop("Cell totals no longer align with this graph.")
  expr <- pl_or(view$expression, rep(NA_real_, length(ids)))
  z <- data.frame(barcode = ids, total = as.numeric(view$totals),
    expression = expr, cluster = as.character(view$part$membership),
    population = unname(base$part$membership[ids]), scores, row.names = NULL)
  for (field in setdiff(names(base$meta), c("barcode","capture")))
    z[[field]] <- base$meta[[field]][match(ids,base$meta$barcode)]
  depth <- pl_study_depth(scores, g, view$totals, expr, base$part$membership, base$meta)
  list(cells = z, depth = depth, between = pl_study_between(z, g))
}

pl_study_compare <- function(base, view, mode, choice, parameter, current) {
  a <- base$a
  g <- view$graph
  ids <- union(base$graph$ids, g$ids)
  links <- pl_link_changes(base$graph, g)
  groups <- pl_group_changes(base$part$membership, view$part$membership)
  if (!length(groups$common)) stop("There are no shared cells to compare. Review your QC settings.")
  data <- pl_study_rows(view, base)
  cells <- data.frame(barcode = ids, before = unname(base$part$membership[ids]),
                      after = unname(view$part$membership[ids]), row.names = NULL)
  cells$kept <- links$rows$kept[match(ids, links$rows$barcode)]
  cells$eligible <- links$rows$before[match(ids, links$rows$barcode)]
  # Keep sample labels separate from graph construction, including for a new QC mask.
  for (field in setdiff(names(base$meta), c("barcode","capture")))
    cells[[field]] <- base$meta[[field]][match(ids, base$meta$barcode)]
  strata <- c("before", intersect(c("cell_type","sample","donor","batch","condition"), names(cells)))
  population <- do.call(rbind, lapply(strata, function(field) {
    x <- cells[[field]]
    ok <- !is.na(x) & nzchar(x)
    if (!any(ok)) return(NULL)
    sums <- rowsum(cbind(before = +!is.na(cells$before), after = +!is.na(cells$after),
      common = +(!is.na(cells$before) & !is.na(cells$after)), kept = cells$kept,
      eligible = cells$eligible)[ok, , drop = FALSE], x[ok], na.rm = TRUE, reorder = FALSE)
    data.frame(field = field, population = rownames(sums), sums,
      retained_fraction = ifelse(sums[,"eligible"] > 0, sums[,"kept"] / sums[,"eligible"], NA_real_),
      row.names = NULL)
  }))
  # Stable IDs and changes in squared loadings identify genes worth investigating, without causal attribution.
  genes <- union(view$fit$genes, rownames(a$expr$counts))
  weight <- function(fit, pcs) {
    if (!is.null(fit$weights)) return(unname(fit$weights[genes]))
    if (is.null(fit$loadings)) return(rep(NA_real_, length(genes)))
    unname(rowSums(fit$loadings[, seq_len(pcs), drop = FALSE]^2)[genes])
  }
  features <- data.frame(gene = genes, baseline = genes %in% a$fit$genes, trial = genes %in% view$fit$genes,
    constant = genes %in% view$fit$dropped, old_weight = weight(a$fit, base$graph$settings$npcs),
    new_weight = weight(view$fit, g$settings$npcs))
  # Requests are distinct from fitted genes. A snapshot can intentionally edit its marker list.
  before_ids <- a$settings$include_genes
  after_ids <- if (choice=="snapshot") current$a$settings$include_genes else before_ids
  if (choice %in% c("withhold_counts","withhold_pca")) after_ids <- setdiff(after_ids,base$gene)
  if (length(before_ids) || length(after_ids)) {
    features$requested_before <- genes %in% before_ids
    features$requested_after <- genes %in% after_ids
  }
  # A label comparison is meaningful only when BOTH caller names were explicitly selected.
  annotations <- NULL
  if (choice == "annotation") {
    if (length(parameter) != 2L || !parameter[1] %in% names(base$labels) ||
        !parameter[2] %in% names(current$labels)) stop("Select two saved label sources in Cell typing.")
    annotations <- data.frame(barcode = ids, before = unname(base$labels[[parameter[1]]][ids]),
                              after = unname(current$labels[[parameter[2]]][ids]))
    # The annotation screen displays some unresolved states as words. These are not cell types.
    called <- function(x) !is.na(x) & !tolower(trimws(x)) %in%
      c("", "missing", "unknown", "unresolved", "rejected", "unreviewed")
    paired <- called(annotations$before) & called(annotations$after)
    annotations$changed <- ifelse(paired, annotations$before != annotations$after, NA)
    if (!any(paired)) stop("No shared cells have two resolved labels. Check the calls in Cell typing.")
  }
  summary <- data.frame(method = choice, mode = mode, target = view$target,
    rule = view$rule, cells = nrow(data$cells), common_cells = length(groups$common),
    features = sum(features$trial), shared_genes = sum(features$baseline & features$trial),
    union_genes = sum(features$baseline | features$trial), scaled = view$scale, pcs = g$settings$npcs,
    k = g$k, metric = g$metric, resolution = view$part$resolution, PCA_seed = view$fit$seed,
    Leiden_seed = view$part$seed, depth = if (NROW(data$depth)) data$depth$space[1] else NA_real_,
    kept = links$kept, eligible = links$links, gained = links$after_links - links$kept,
    lost_cells = length(links$only_before), new_cells = length(links$only_after),
    lost_groups = sum(population$field=="before" & population$common==0L), ari = groups$ari,
    splits = length(unique(groups$pairs$before[groups$pairs$split])),
    merges = length(unique(groups$pairs$after[groups$pairs$merge])),
    boundary_ties = length(g$boundary_ties),
    label_changes = if (is.null(annotations)) NA_integer_ else sum(annotations$changed, na.rm = TRUE),
    undecided = if (is.null(annotations)) NA_integer_ else sum(is.na(annotations$changed)))
  params <- list(expression = view$method, parameter = parameter, fitted_PCs = ncol(view$fit$scores),
    graph = g$settings, search = g$search, solver = view$fit$solver, gene = base$gene,
    model = c(list(feature_rule = view$rule),
      view$info[intersect(names(view$info),c("theta","clip","versions","solver","seed","min_variance"))]),
    normalization = if (choice == "snapshot") pl_study_settings(current),
    cluster = view$part[c("resolution","seed","n_iterations","beta","objective","backend")])
  if (choice %in% c("include_pca","withhold_pca")) {
    params$schema <- "marker-preview-1"
    params$mode <- "features only"
    params$baseline <- base$key
    params$mask <- a$mask
    params$features <- view$fit$genes
    params$target_rule <- a$run$settings$target_rule
    params$target <- view$target
    params$scale <- view$scale
    params$seed <- view$fit$seed
  }
  list(summary = summary, parameters = params, cells = data$cells, depth = data$depth, between = data$between, membership = cells,
       links = links, groups = groups$pairs, populations = population, features = features,
       annotations = annotations, factors = view$info$scran$factors, idx = g$idx)
}


# Compare only completed runs from a single frozen design. Keep the other attempts in the ledger.
pl_study_across <- function(history, reference, mode) {
  if (!mode %in% c("controlled","workflow")) return(NULL)
  family <- which(vapply(history, function(row) identical(row$mode,mode) && row$reference == reference, logical(1)))
  status <- vapply(history[family], function(row) row$status, "")
  use <- family[status=="Complete"]
  if (length(use)<2L) return(NULL)
  first <- history[[use[1]]]$result
  ids <- first$cells$barcode
  genes <- first$features$gene
  # A grouping is a set of members, not a cluster number. Each original group must map to one
  # and only one new group, with no outside members, for that group's composition to be unchanged.
  mismatch <- function(a,b) {
    unique_pairs <- unique(data.frame(a=a,b=b))
    split <- unique_pairs$a[duplicated(unique_pairs$a)]
    merge <- unique_pairs$b[duplicated(unique_pairs$b)]
    a %in% split | b %in% merge
  }
  neighbor <- group <- integer(length(ids))
  low <- high <- selected <- numeric(length(genes))
  # Only one trial at a time. We never build a cell-by-cell or gene-by-trial distance matrix.
  for (i in use) {
    z <- history[[i]]$result
    if (!identical(ids,z$cells$barcode) || !setequal(genes,z$features$gene))
      stop("Separate runs with different barcodes or measured features before comparing methods.")
    if (i!=use[1]) {
      neighbor <- neighbor + vapply(seq_along(ids),function(j)
        !setequal(first$idx[j,],z$idx[j,]),logical(1))
      group <- group + mismatch(first$cells$cluster,z$cells$cluster)
    }
    f <- z$features[match(genes,z$features$gene),,drop=FALSE]
    # A gene outside the PCA has no loading in that run. Do not treat it as a zero count.
    weight <- ifelse(f$trial,f$new_weight,0)
    selected <- selected + f$trial
    if (i==use[1]) low <- high <- weight
    low <- pmin(low,weight)
    high <- pmax(high,weight)
  }
  cells <- data.frame(barcode=ids, baseline_group=first$membership$before,
                      neighbors_differ=neighbor>0, groups_differ=group>0,
                      changed_neighbors_vs_first=neighbor, changed_groups_vs_first=group)
  groups <- rowsum(cbind(cells=rep(1L,length(ids)), different=+(neighbor>0), regrouped=+(group>0)),
                   cells$baseline_group, reorder=FALSE)
  pops <- data.frame(baseline_group=rownames(groups),groups, fraction=groups[,"different"]/groups[,"cells"],
                     row.names=NULL)
  g <- data.frame(gene=genes, fits_using_gene=selected, smallest_weight=low,
                  largest_weight=high, weight_range=high-low)
  g <- g[order(-g$weight_range,g$gene,method="radix"),,drop=FALSE]
  list(attempts=use, failed=sum(status=="Failed"), omitted=sum(status!="Complete"),
       cells=cells, populations=pops, features=g,
       choices=unique(vapply(history[use],function(row) row$choice,"")))
}

# Called once per researcher-selected configuration in a private, cancellable R process.
pl_study_run <- function(base, mode, choice, parameter = NULL, current = NULL) {
  start <- proc.time()[["elapsed"]]
  notes <- messages <- character()
  result <- withCallingHandlers({
    if (choice %in% c("snapshot","annotation") && (!identical(base$a$source, current$a$source) ||
        !identical(base$a$capture, current$a$capture))) stop("A different capture cannot be compared by barcode.")
    view <- pl_study_alternative(base, mode, choice, parameter, current)
    pl_study_compare(base, view, mode, choice, parameter, current)
  }, warning = function(w) {
    notes <<- unique(c(notes,conditionMessage(w)))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    messages <<- unique(c(messages,conditionMessage(m)))
    invokeRestart("muffleMessage")
  })
  result$summary$seconds <- proc.time()[["elapsed"]] - start
  result$warnings <- unique(c(notes,view$info$warnings))
  result$messages <- unique(c(messages,view$info$messages))
  result
}

# Each observation has a numerical countercheck. There is no pass mark for biological truth.
pl_study_interpret <- function(result, base) {
  s <- result$summary
  percent <- function(n,d) if (!d) "undefined" else sprintf("%.1f%%",100*n/d)
  changes <- result$membership
  n <- sum(changes$kept < changes$eligible, na.rm = TRUE)
  mechanism <- switch(s$method,
    "repeat" = "A fresh fit tests whether this representation is reproducible with the same settings.",
    scran = "If a few genes dominate the total, pooling can give other genes a different weight. Inspect the factor table.",
    pearson = "Counts from deeply sampled cells may stand out more once the expected scatter is taken into account.",
    sct = "A gene-specific estimate of scatter can change which cells look unusual.",
    wagner = "Including more genes and changing their weights can move cells, even with the same square-root formula.",
    freeman_tukey = "Square roots and logarithms compress large counts differently.",
    withhold_counts = "Removing a gene also changes totals, scaling and the feature ranking.",
    withhold_pca = "The omitted gene still contributes to cell totals, but has no direct weight in PCA.",
    resolution = "Resolution changes how the same connections are partitioned into groups.",
    snapshot = "The changed cohort, count source or run settings may all contribute. Inspect the two saved configurations.",
    annotation = "Different reference populations or marker definitions can change the names a cell receives.",
    target_fixed = , target_median = "The target changes the size of a count relative to the one added before taking logs.",
    "Changing how similar cells are identified can change which groups stay together.")
  stable <- s$eligible > 0 && s$kept == s$eligible && s$kept == result$links$after_links &&
    !s$splits && !s$merges &&
    !length(result$links$only_before) && !length(result$links$only_after)
  labels <- s$method == "annotation"
  list(Observation = if (labels) sprintf("%d label differences among %d paired calls. %d cells had a missing or undecided call.", s$label_changes,
      sum(!is.na(result$annotations$changed)), s$undecided) else
      sprintf("%s of comparable neighbor links stayed. %d cells lost at least one such neighbor. %d links were gained. %d cells left the analysis and %d entered.",
              percent(s$kept,s$eligible), n, s$gained, s$lost_cells, s$new_cells),
    "Possible explanation" = mechanism,
    "Another explanation" = if (labels) "Two systems may use different names for the same population."
      else if (s$mode == "workflow") "Several steps changed. A shift in gene selection can look like an effect of normalization."
      else "Noise, unequal capture or ties at the edge of a neighborhood can affect the result.",
    "Supporting evidence" = if (labels) "Inspect matched and changed labels by barcode. Missing calls are shown separately."
      else sprintf("%d of %d genes used by either fit are shared. %d cells remain in both fits.", s$shared_genes,s$union_genes,s$common_cells),
    "What challenges that explanation" = if (labels) "Matching calls from related reference atlases are not independent confirmation."
      else if (stable) "No link or membership change was detected. That weakens the case for a change in grouping."
      else sprintf("Check for conflicting signals. %d baseline groups split and %d trial groups contain cells from several groups. %d cells had a distance tie at the cutoff.",s$splits,s$merges,s$boundary_ties),
    "Next check" = if (labels) "Check held-out markers, protein measurements or a different donor."
      else "Inspect cells that lost neighbors, then repeat with one change and compare within the same cell type and donor.",
    "Still uncertain" = "Agreement measures stability here. It cannot identify a correct cell type or prove that depth is technical.")
}
