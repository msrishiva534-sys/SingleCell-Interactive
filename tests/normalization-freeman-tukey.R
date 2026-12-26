# From the project root run Rscript --vanilla tests/normalization-freeman-tukey.R.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
method <- "freeman_tukey"
failures <- character()
check <- function(name, code) {
  # Report the chooser, arithmetic, trace and downstream paths independently.
  tryCatch({ force(code); cat("PASS", name, "\n") }, error = function(e) {
    failures <<- c(failures, name)
    cat("FAIL", name, conditionMessage(e), "\n")
  })
}

# Use the real 80-cell panel, including genes outside the PCA mask in each denominator.
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
id <- pl_identity(panel)
model <- list(n = 100L, npc = 10L, scale = TRUE, seed = 42L)
run <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000, input_mode = "filtered",
  called_md5 = NA_character_, units = "UMI", correction = "none", mt_prefix = "MT-", capture = id$capture))
snap <- pl_snapshot(run, id, model, pl_versions())
a <- c(snap, pl_compute(pl_payload(snap)))
counts <- as.matrix(panel$counts)
cell <- colnames(counts)[24L]
stopifnot(counts["LYZ", cell] == 49, sum(counts[, cell]) == 231, a$expr$method == "target_fixed")

# Use direct dense arithmetic as an independent reference for the sparse implementation.
expected <- function(y, target) {
  x <- sweep(y, 2L, colSums(y), "/") * target
  sqrt(x) + sqrt(x + 1) - 1
}
layer <- function(y, target) pl_trial_layer(y, a$fit$genes, method, NULL, model$n, target, 100, model$seed)
check("Normalize offers a separate square-root choice while the initial fit stays logged", {
  menu <- as.character(pl_normalization_ui(NS("explore")))
  stopifnot(grepl(method, menu, fixed = TRUE), grepl("target_fixed", menu, fixed = TRUE),
            identical(a$expr$log, a$expr$values), !is.null(pl_method_guide(method)))
})
check("all 18,400 entries match the formula at fixed, median and custom depths", {
  for (target in c(10000, median(colSums(counts)), 725.5)) {
    z <- layer(a$expr$counts, target)
    scaled <- sweep(counts, 2, colSums(counts), "/") * target
    unshifted <- sqrt(scaled) + sqrt(scaled + 1)
    centered <- function(y) y - rowMeans(y)
    stopifnot(max(abs(centered(as.matrix(z$values)) - centered(unshifted))) < 1e-10,
              identical(z$genes, a$fit$genes), isTRUE(z$info$target == target), isTRUE(z$info$solver != "log1p"),
              inherits(z$values, "dgCMatrix"), identical(dimnames(z$values), dimnames(counts)),
              max(abs(as.matrix(z$values) - expected(counts, target))) < 1e-11,
              all(z$values[counts == 0] == 0))
  }
  stopifnot(all(as.matrix(a$expr$counts) == counts))
})
check("cell 24 shows 49 LYZ counts, the same target and the saved transformed value", {
  tr <- pl_method_trace(a, method, "LYZ", cell)
  stopifnot(tr$available, tr$observed == 49, tr$n == 231, isTRUE(tr$target == 10000),
            abs(tr$value - expected(counts, 10000)["LYZ", cell]) < 1e-11)
  # Synthetic corrected layer tests a zero-count gene and a different denominator.
  corrected <- a
  corrected$run$settings$artifact <- list(layer = "corrected")
  corrected$run$branch["LYZ", ] <- 0
  corrected$expr <- pl_expression(corrected$run)
  v <- layer(corrected$expr$counts, 10000)
  zero <- pl_method_trace(corrected, method, "LYZ", cell, v$info, v$values)
  stopifnot(zero$available, zero$stored, zero$corrected, zero$observed == 49,
            zero$n == 182, zero$value == 0, all(v$values["LYZ", ] == 0))
  v$values["LYZ", cell] <- 5
  stopifnot(!pl_method_trace(corrected, method, "LYZ", cell, v$info, v$values)$available)
})
check("invalid depths and targets are rejected before fitting", {
  empty <- a$expr$counts
  empty[, cell] <- 0
  error <- function(x) tryCatch({force(x); ""}, error = conditionMessage)
  stopifnot(grepl("zero-total", error(layer(empty, 10000))),
            grepl("target", error(layer(a$expr$counts, 0))),
            grepl("target", error(layer(a$expr$counts, Inf))))
})
check("preview, PCA, neighbors, replay and withholding use the square-root values", {
  g <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
  trial <- pl_representation(a$expr$counts, a$fit$scores, method, n_genes = model$n,
    target = run$target, baseline_graph = g, baseline_genes = a$fit$genes, keep_fit = TRUE)
  b <- pl_adopt_preview(a, g, trial, "Square root")
  stopifnot(identical(b$expr$log, a$expr$log), identical(b$fit$genes, a$fit$genes),
            identical(b$expr$values, trial$values), identical(b$run$raw, a$run$raw),
            grepl("Freeman", pl_input_label(b$expr)))
  # A method label alone can hide a fall-through to another method's equation.
  equation <- as.character(pl_input_trace(b, "LYZ", cell))
  stopifnot(grepl("√(x + 1)", equation, fixed = TRUE), !grepl("NaN|residual|variance", equation, ignore.case = TRUE))
  # Compare PC distances, which are unchanged by arbitrary component sign flips.
  ref <- prcomp(t(expected(counts, run$target)[b$fit$genes, ]), scale. = TRUE, rank. = model$npc)
  stopifnot(max(abs(dist(ref$x) - dist(b$fit$scores))) < 1e-6)
  graph <- pl_graph(b$fit$scores, 5L, 5L, "cosine", fit_key = b$key)
  stopifnot(identical(trial$new_idx, graph$idx), identical(trial$trial_graph$W, graph$W))
  out <- tempfile("ft-export-")
  dir.create(out)
  pl_export(out, b$run, b, NULL, b, list(), "Fitted", TRUE, "LYZ", cell, list())
  saved <- pl_read_recipe(file.path(out, "recipe.json"), run, snap)$normalization
  meta <- jsonlite::read_json(file.path(out, "analysis.json"))$normalization
  stopifnot(identical(saved$method, method), isTRUE(saved$target == run$target), identical(meta$method, method),
            isTRUE(meta$target == run$target), identical(meta$target_rule, "fixed"), isTRUE(grepl("sqrt", meta$layer)))
  reduced <- pl_withhold_refit(b, graph, pl_leiden(graph), "GP9")
  stopifnot(identical(reduced$method, method), isTRUE(reduced$target == run$target), !"GP9" %in% reduced$genes)
})
# Serialize both graph rules. Replay starts from cosine, but the preset itself always uses Euclidean.
check("Wagner export describes the adopted settings and can rebuild from the original graph", {
  source_graph <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
  adopt <- function(parent, graph) {
    trial <- pl_representation(parent$expr$counts, parent$fit$scores, "wagner", n_genes = model$n,
      target = parent$expr$target, baseline_graph = graph, baseline_genes = parent$fit$genes, keep_fit = TRUE)
    pl_adopt_preview(parent, graph, trial, "Median square root")
  }
  preset <- adopt(a, source_graph)
  path <- tempfile("preset-export-")
  dir.create(path)
  pl_export(path, preset$run, preset, NULL, preset, list(), "Fitted", TRUE, "LYZ", cell, list())
  meta <- jsonlite::read_json(file.path(path, "analysis.json"), simplifyVector = TRUE)$normalization
  replay <- pl_read_recipe(file.path(path, "recipe.json"), run, snap)
  step <- replay$normalization$path[[1]]
  stopifnot(identical(meta$graph_settings$metric, "euclidean"), identical(meta$target_rule, "median"),
    isTRUE(meta$target == 180), !meta$scale, identical(meta$feature_rule, "all_variable"),
    identical(meta$genes, preset$fit$genes), identical(step$graph_settings, source_graph$settings),
    identical(step$adopted_graph_settings, meta$graph_settings), identical(step$target, meta$target),
    identical(replay$model, model), identical(replay$r$settings$target_rule, "fixed"))
  # Recreate the graph from the loaded controls, then compare identities and the fitted input hash.
  baseline <- do.call(pl_graph, c(list(scores = a$fit$scores, fit_key = a$key), step$graph_settings))
  rebuilt <- adopt(a, baseline)
  graph <- function(fit) do.call(pl_graph, c(list(scores = fit$fit$scores), meta$graph_settings))
  stopifnot(identical(pl_normalization_hash(rebuilt), replay$normalization$verification_hash),
    identical(graph(rebuilt)$idx, graph(preset)$idx), identical(rebuilt$fit$genes, preset$fit$genes))
  # Historical files lack the second graph. It is fixed by the preset, never by an editable metric.
  recipe <- file.path(path, "recipe.json")
  old <- jsonlite::read_json(recipe)
  old$normalization$path$step_1$adopted_graph_settings <- NULL
  jsonlite::write_json(old, recipe, auto_unbox = TRUE, digits = NA, null = "null")
  legacy <- pl_read_recipe(recipe, run, snap)
  stopifnot(identical(legacy$normalization$adopted_graph_settings, meta$graph_settings))
  old$normalization$path$step_1$adopted_graph_settings <- source_graph$settings
  jsonlite::write_json(old, recipe, auto_unbox = TRUE, digits = NA, null = "null")
  stopifnot(inherits(try(pl_read_recipe(recipe, run, snap), silent = TRUE), "try-error"))
  unlink(path, recursive = TRUE)
})
check("the all-gene preset stops at its memory limit without changing its parent", {
  graph <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
  before <- pl_hash(a, graph)
  previous <- options(pencil.phase.max_mib = 0.0001)
  message <- tryCatch(pl_representation(a$expr$counts, a$fit$scores, "wagner", baseline_graph = graph,
    baseline_genes = a$fit$genes, keep_fit = TRUE), error = conditionMessage, finally = options(previous))
  stopifnot(is.character(message), grepl("MiB", message), identical(pl_hash(a, graph), before))
})
# A deliberately tiny matrix has two repeated profiles and just one independent direction.
check("zero rows, tied distances and limited rank remain explicit after Freeman-Tukey", {
  tiny <- Matrix::Matrix(rbind(A = c(2,2,2,1,1,1), B = c(1,1,1,2,2,2), Zero = rep(0,6)), sparse = TRUE)
  colnames(tiny) <- paste0("cell", seq_len(ncol(tiny)))
  layer <- pl_trial_layer(tiny, "A", "wagner", NULL, 1L, 10000, 100, 42L)
  fit <- pl_fit_layer(layer$values, layer$genes, 3L, FALSE, 42L)
  near <- pl_knn(fit$scores, 1L)
  stopifnot(identical(fit$dropped, "Zero"), identical(fit$genes, c("A", "B")),
            ncol(fit$scores) == 1L, length(near$boundary_ties) == 6L, near$idx[1L,1L] == 2L)
})
# A fixed target and the panel median can have the same value but respond differently to gene removal.
at_180 <- function(rule) {
  r <- run_pipeline(panel, list(top_k = 20L, target_fixed = 180, target_rule = rule, capture = id$capture))
  s <- pl_snapshot(r, id, model, pl_versions())
  parent <- c(s, pl_compute(pl_payload(s)))
  g <- pl_graph(parent$fit$scores, 5L, 5L, "cosine", fit_key = parent$key)
  trial <- pl_representation(parent$expr$counts, parent$fit$scores, method, n_genes = model$n,
    target = r$target, baseline_graph = g, baseline_genes = parent$fit$genes, keep_fit = TRUE)
  pl_adopt_preview(parent, g, trial, rule)
}
fixed <- at_180("fixed")
typical <- at_180("median")
check("verification distinguishes a fixed 180 from a median of 180", {
  stopifnot(identical(fixed$expr$values, typical$expr$values),
            !identical(pl_normalization_hash(fixed), pl_normalization_hash(typical)))
})
check("the withholding worker keeps a fixed target but recomputes the median after removing LYZ", {
  reduced <- counts[rownames(counts) != "LYZ", ]
  stopifnot(median(colSums(reduced)) == 177.5)
  for (fit in list(fixed, typical)) {
    g <- pl_graph(fit$fit$scores, 5L, 5L, "cosine", fit_key = fit$key)
    p <- pl_leiden(g)
    # Use the same reduced payload as the Shiny worker, including the original target policy.
    args <- pl_withhold_args(fit, g, p, "LYZ", p$membership[[cell]], FALSE)
    result <- pl_withhold_refit(args$a, g, p, "LYZ")
    depth <- if (fit$run$settings$target_rule == "median") median(colSums(reduced)) else 180
    stopifnot(isTRUE(result$target == depth))
    # Independently reconstruct all between-cell distances with the new denominators.
    values <- expected(reduced, depth)[result$genes, ]
    scores <- prcomp(t(values), scale. = TRUE, rank. = model$npc)$x
    stopifnot(max(abs(dist(scores) - dist(result$scores))) < 1e-6)
  }
})
if (length(failures)) stop(length(failures), " Freeman-Tukey checks failed.")
