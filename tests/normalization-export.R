# Run Rscript --vanilla tests/normalization-export.R from the app root.
# Test a real signed fit independently of the controller's button state.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
# Collect export discrepancies independently so each missing guarantee is visible.
failures <- character()
check <- function(label, expr) {
  # Let the remaining assertions run even when an expected file is missing.
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}

# Use all measured RNA counts in the public panel and identify each real barcode.
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
panel$labels <- blank_labels(panel$barcodes)
source_id <- pl_identity(panel)                        # Same identity as an Explore import.
model <- list(n = 100L, npc = 10L, scale = TRUE, seed = 42L)
# Supply all declarations required by the ordinary private replay checks.
r <- run_pipeline(panel, list(top_k = 20L, target_fixed = 10000, input_mode = "filtered",
                              called_md5 = NA_character_, units = "UMI", correction = "none",
                              mt_prefix = "MT-", capture = source_id$capture))
s <- pl_snapshot(r, source_id, model, pl_versions())  # Original log run and controls.
a <- c(s, pl_compute(pl_payload(s)))                  # Make a genuine count-deviance fit.
b <- "ATGCCAGAACGACT"                                 # Cell with zero detected CD79A.
g <- "CD79A"                                          # Its signed residual must be negative.
stopifnot(g %in% a$fit$genes, a$expr$log[g, b] == 0)
# Simulate adoption only at the controller boundary. Fit to the actual signed values.
trial <- pl_trial_layer(r$branch, a$fit$genes, "pearson", NULL, model$n, r$target, 100, 42L)
a$expr$values <- trial$values
a$expr$method <- "pearson"                                # Label the active numerical input.
a$fit <- pl_fit_layer(trial$values, trial$genes, model$npc, model$scale, model$seed)
a$key <- pl_hash(s$key, "pearson", trial$values)      # Give the child a distinct identity.
a$id <- paste0("fit-", substr(a$key, 1L, 10L))
graph <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
# Deliberately put a barcode and sensitive text in every free-text channel.
secret <- paste("Private-note-canary", b)
trial$info$warnings <- secret
trial$info$detail <- secret
trial$info$feature_rule <- "deviance"
a$normalization <- list(name = secret, method = "pearson", info = trial$info,
                        graph_settings = graph$settings, versions = graph$versions,
                        layer = trial$layer, parent_key = s$key, parent_settings = s$settings,
                        parent_target = c(r$settings[c("target_fixed", "target_rule")], list(target = r$target)))
# Use ephemeral output directories, one per privacy choice.
export <- function(fit, private = FALSE, graph_result = graph, gene = g, cell = b) {
  folder <- tempfile("normalization-export-")
  dir.create(folder, mode = "0700")
  # Hand the exporter the same committed fit for its snapshot and its active result.
  pl_export(folder, fit$run, fit, NULL, fit, list(), "Fitted", private, gene, cell, list())
  # Exercise the downstream metadata writer with the same graph and active fit.
  phase <- list(active = function() fit, graph = list(graph = function() graph_result))
  pl_export_next(folder, fit$run, phase, private)
  folder
}
# Read named records with jsonlite to match the app's replay reader.
read_meta <- function(dir, file = "analysis.json") jsonlite::read_json(file.path(dir, file), simplifyVector = TRUE)
public <- export(a)
private <- export(a, TRUE)
info <- read_meta(public)
check("adopted method, parent, graph, input, settings and ordered fit genes are reproducible", {
  m <- info$normalization
  stopifnot(identical(m$method, "pearson"), identical(m$parent_key, s$key),
            identical(m$graph_settings, graph$settings), m$theta == 100,
            abs(m$clip - sqrt(80)) < 1e-12, identical(m$genes, a$fit$genes),
            identical(m$source_layer, "observed"), identical(m$source, s$source),
            is.character(m$count_hash), is.character(m$verification_hash), m$warning_count == 1L)
})
check("actual PCA input is distinct from the zero log teaching value", {
  trace <- info$normalization$trace
  stopifnot(identical(trace$gene, g), trace$input < 0, trace$log == 0,
            abs(trace$input - trial$values[g, b]) < 1e-12,
            !any(grepl("PCA uses logged values", info$assumptions, fixed = TRUE)))
})
check("downstream metadata belongs to the adopted graph", {
  next_meta <- read_meta(public, "after_pca/after_pca.json")
  stopifnot(identical(next_meta$normalization$method, "pearson"),
            identical(next_meta$normalization$fit, a$id))
})
check("aliased archive excludes original IDs, free text and private recipes", {
  files <- list.files(public, recursive = TRUE, full.names = TRUE)
  text <- unlist(lapply(files, readLines, warn = FALSE))
  stopifnot(!file.exists(file.path(public, "recipe.json")),
            !any(grepl("Private-note-canary", text, fixed = TRUE)),
            !any(vapply(r$retained, function(id) any(grepl(id, text, fixed = TRUE)), logical(1))))
})
check("private replay distinguishes verified baseline from pending adopted fit", {
  m <- read_meta(private)$normalization
  x <- pl_read_recipe(file.path(private, "recipe.json"), r, s)
  stopifnot(identical(m$name, secret), identical(m$warnings, secret),
            identical(x$normalization$method, "pearson"), identical(x$normalization$name, secret),
            identical(x$normalization$graph_settings, graph$settings),
            identical(x$normalization$verification_hash, m$verification_hash))
  altered <- a                                        # A changed numerical layer invalidates verification.
  altered$expr$values[g, b] <- 0
  stopifnot(identical(pl_normalization_hash(a), m$verification_hash),
            !identical(pl_normalization_hash(altered), m$verification_hash))
})
check("baseline payload cannot reuse an adopted layer or feature ranking", {
  payload <- pl_payload(s, a)
  stopifnot(is.null(payload$expr), is.null(payload$features))
})
# A graph can belong to a different fit even when every barcode agrees.
check("export rejects a graph tied to the old parent", {
  stale <- graph
  stale$fit_key <- s$key                                # Same cells, wrong normalization.
  stopifnot(inherits(try(export(a, graph_result = stale), silent = TRUE), "try-error"))
})
check("artifact-derived counts never acquire a standalone recipe", {
  child <- a                                             # Simulate the child's provenance marker only.
  child$run$settings$artifact <- list(method = "test", layer = "corrected")
  folder <- export(child, TRUE)
  stopifnot(!file.exists(file.path(folder, "recipe.json")),
            identical(read_meta(folder)$normalization$source_layer, "corrected"))
})

# Refit the median layer after the signed trial and preserve the full private lineage.
check("two-step recipe restores original log settings and requires deliberate readoption", {
  median_fit <- a
  median_fit$run$target <- stats::median(r$totals)        # Change the active log target.
  median_fit$run$settings$target_rule <- "median"
  median_fit$expr <- pl_expression(median_fit$run)        # Build a genuine new layer, fit and graph.
  median_fit$fit <- pl_fit(median_fit$expr, a$fit$genes, npc = model$npc)
  median_fit$key <- pl_hash(a$key, "target_median")
  median_fit$id <- paste0("fit-", substr(median_fit$key, 1L, 10L))
  new_graph <- pl_graph(median_fit$fit$scores, 5L, 5L, "cosine", fit_key = median_fit$key)
  previous <- a$normalization[c("method", "name", "graph_settings")]
  current <- list(method = "target_median", target = median_fit$run$target,
                  name = "Median", graph_settings = new_graph$settings)
  median_fit$normalization[names(current)] <- current
  median_fit$normalization$parent_key <- a$key
  median_fit$normalization$path <- list(previous, current)
  median_fit$normalization$info <- list(feature_rule = "frozen", solver = "log1p")
  median_fit$normalization$layer <- "log1p(count / total × target)"
  folder <- export(median_fit, TRUE, new_graph)
  recipe <- file.path(folder, "recipe.json")
  restored <- pl_read_recipe(recipe, r, s)
  steps <- restored$normalization$path
  stopifnot(identical(restored$r$settings$target_rule, "fixed"), restored$r$settings$target_fixed == 10000,
            identical(restored$trace, pl_measure(r, g, b)$work), identical(restored$model, model),
            length(steps) == 2L, steps[[1]]$method == "pearson", steps[[2]]$method == "target_median",
            restored$normalization$target == 180, isTRUE(restored$version_match))
  # Malformed or unsupported instructions cannot silently degrade to ordinary log replay.
  bad <- jsonlite::read_json(recipe)
  bad$normalization$path$step_1$method <- "unrecognized"
  jsonlite::write_json(bad, recipe, auto_unbox = TRUE, null = "null")
  stopifnot(inherits(try(pl_read_recipe(recipe, r, s), silent = TRUE), "try-error"))
})
check("equal numerical targets do not hide a change of policy from the worker", {
  run <- r
  run$target <- stats::median(r$totals)
  run$settings$target_fixed <- run$target                 # Fixed target happens to equal the median.
  first <- pl_snapshot(run, source_id, model, pl_versions())
  cached <- c(first, pl_compute(pl_payload(first)))
  run$settings$target_rule <- "median"                     # Same values, different interpretation.
  payload <- pl_payload(pl_snapshot(run, source_id, model, pl_versions()), cached)
  stopifnot(!is.null(payload$expr), identical(names(payload$run$settings), "target_rule"),
            identical(pl_compute(payload)$expr$method, "target_median"))
})

# Real scran and SCT fits use a sufficiently large capture. Check privacy before writing any packages' data.
pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
pbmc$labels <- blank_labels(pbmc$barcodes)
pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")
origin <- pl_identity(pbmc)
large <- run_pipeline(pbmc, list(top_k = 20L, target_fixed = 10000, capture = origin$capture))
parent <- pl_snapshot(large, origin, model, pl_versions())
baseline <- c(parent, pl_compute(pl_payload(parent)))
applied <- pl_graph(baseline$fit$scores, 5L, 5L, "cosine", fit_key = parent$key)
for (method in c("scran", "sct")) {
  check(paste(method, "export preserves model inputs without original barcodes"), {
    # Run the live backend. No package substitution or mocked fit is permitted.
    result <- pl_representation(large$branch, baseline$fit$scores, method, n_genes = model$n,
                                baseline_graph = applied, baseline_genes = baseline$fit$genes, keep_fit = TRUE)
    # Use the production adoption boundary, including the original feature lineage.
    chosen <- pl_adopt_preview(baseline, applied, result, secret)
    adopted <- result$trial_graph
    adopted$fit_key <- chosen$key                          # The stored graph now belongs to the adopted fit.
    first_gene <- chosen$fit$genes[1]
    first_cell <- large$retained[1]
    folder <- export(chosen, FALSE, adopted, first_gene, first_cell)
    m <- read_meta(folder)$normalization
    stopifnot(identical(m$method, method), identical(m$solver, result$info$solver),
              identical(m$feature_rule, if (method == "scran") "deviance" else "sct_residual_variance"))
    if (method == "scran") {
      pool <- read.csv(file.path(folder, m$factors))
      aliases <- paste0("bag", match(large$retained, large$candidates))
      stopifnot(identical(pool$barcode, aliases), max(abs(pool$factor - result$info$scran$factors)) < 1e-12,
                identical(m$pooling$sizes, seq.int(21L, 101L, by = 5L)), identical(m$pooling$positive, FALSE))
    } else {
      pars <- read.csv(file.path(folder, m$parameters), check.names = FALSE)
      stopifnot(identical(pars$gene, chosen$fit$genes), identical(m$model$vst.flavor, "v2"),
                m$model$min_cells == 5L, m$eligible == length(result$info$eligible_genes))
      # Compare finite coefficients separately from the infinite-dispersion Poisson limit.
      stopifnot(isTRUE(all.equal(unname(as.matrix(pars[, -1])), unname(result$info$model_pars_fit),
                                 tolerance = 1e-12)))
    }
    # These PBMC barcodes have a unique format. Check every exported file, including JSON keys.
    lines <- unlist(lapply(list.files(folder, recursive = TRUE, full.names = TRUE), readLines, warn = FALSE))
    stopifnot(!any(grepl("[ACGT]{16}-1|Private-note-canary", lines)))
  })
}

# Make every discrepancy visible to the suite's exit-code check.
if (length(failures)) stop(length(failures), " normalization export checks failed.", call. = FALSE)
