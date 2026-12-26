# Run Rscript --vanilla tests/normalization-chain.R in SingleCell Interactive's permanent R environment.
# This real PBMC check addresses numerical continuity across method switches, not cell-type accuracy.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)

# Follow the same complete post-QC capture used by the Phase 2A package checks.
pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
pbmc$labels <- blank_labels(pbmc$barcodes)
pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")     # Flag human mitochondrial genes for QC.
origin <- pl_identity(pbmc)                                        # Preserve the same capture across all stages.
qc <- run_pipeline(pbmc, list(top_k = 20L, target_fixed = 10000, capture = origin$capture))
model <- list(n = 100L, npc = 10L, scale = TRUE, seed = 42L)       # Keep the full package fit but a compact PCA.
snap <- pl_snapshot(qc, origin, model, pl_versions())
initial <- c(snap, pl_compute(pl_payload(snap)))                  # Start with an ordinary log fit.
counts <- qc$branch                                                # Use every eligible RNA gene for depth.
ids <- qc$retained
depth <- Matrix::colSums(counts)
stopifnot(length(ids) == 1064L, identical(names(depth), ids), nrow(counts) == 33538L)
before <- pl_hash(counts, initial$expr$log, initial$fit$scores)     # Check for accidental writes to parent objects.

# Reconstruct every value that enters PCA without using the application's transformation helpers.
reference <- function(a) {
  genes <- a$fit$genes
  y <- as.matrix(counts[genes, , drop = FALSE])                    # Densify only 100 genes, after computing full depths.
  info <- a$normalization$info
  method <- a$expr$method
  if (method == "target_median") return(log1p(sweep(y, 2L, median(depth) / depth, "*")))
  if (method == "freeman_tukey") {
    # Compare a larger public matrix against a direct calculation on all fitted genes.
    scaled <- sweep(y, 2L, depth, "/") * median(depth)
    return(sqrt(scaled) + sqrt(scaled + 1) - 1)
  }
  if (method == "scran") {
    sf <- info$scran$factors                                       # Match actual pooled factors to the retained IDs.
    stopifnot(identical(names(sf), ids), abs(mean(sf) - 1) < 1e-12, all(sf > 0))
    return(log1p(sweep(y, 2L, sf, "/")))
  }
  if (method == "pearson") {
    mu <- outer(rowSums(y) / sum(depth), depth)                    # Compute shares against all counts, not just PCA genes.
    variance <- mu + mu^2 / info$theta
    bounds <- c(-info$clip, info$clip)
  } else {
    stopifnot(method == "sct")                                     # Only the fitted v2 model has gene-specific coefficients.
    pars <- info$model_pars_fit[genes, , drop = FALSE]
    eta <- sweep(outer(pars[, "log_umi"], log10(depth)), 1L, pars[, "(Intercept)"], "+")
    mu <- exp(eta)                                                 # Convert log mean to expected UMI count.
    variance <- pmax(mu + sweep(mu^2, 1L, pars[, "theta"], "/"), info$set_min_var)
    bounds <- info$clip                                            # Preserve the actual direct vst clipping interval.
  }
  pmax(pmin((y - mu) / sqrt(variance), bounds[2]), bounds[1])      # Clip only after centering and scaling by the model.
}

# The full PCA trace must use the fitted matrix. The two-gene illustration uses the library-depth log.
verify_views <- function(a) {
  gene <- a$fit$genes[1]
  barcode <- ids[1]
  label <- pl_input_label(a$expr)
  testServer(function(input, output, session) {
    current <- reactive(a)
    pick <- function(...) NULL                                    # Viewing the trace must leave selections untouched.
    pl_pca_server(input, output, session, current, reactive(gene), reactive(barcode), pick)
    pl_layers_server(input, output, session, current, reactive(gene), reactive(barcode), pick)
    pl_two_server(input, output, session, current, reactive(gene), reactive(barcode), pick)
  }, {
    session$setInputs(p1_k = 3L, p1_pc = "PC1", p1_mode = "2D", nm_filter = "all")
    # Compare the displayed numerical substitution with the stored input for this precise barcode.
    stopifnot(grepl(label, output$p1_math$html, fixed = TRUE),
              grepl(pl_pca_num(a$expr$values[gene, barcode]), output$p1_math$html, fixed = TRUE),
              grepl(label, output$nm_head$html, fixed = TRUE),
              grepl(label, output$tw_status$html, fixed = TRUE),
              grepl("Library-depth log expression", output$tw_status$html, fixed = TRUE))
    if (identical(a$normalization$info$feature_rule, "sct_residual_variance"))
      stopifnot(grepl("SCTransform residual variance", output$fs_head$html, fixed = TRUE))
  })
}

# Switch the same analysis repeatedly, including an SCT-selected list inherited by later comparisons.
active <- initial
g <- pl_graph(active$fit$scores, 5L, 4L, "cosine", fit_key = active$key)
methods <- c("scran", "sct", "target_median", "freeman_tukey", "pearson", "scran")
for (i in seq_along(methods)) {
  method <- methods[i]
  prior <- active                                                 # Keep the previous fitted state available for comparison.
  result <- pl_representation(counts, prior$fit$scores, method, n_genes = model$n,
                              target = prior$expr$target, seed = model$seed, baseline_graph = g,
                              baseline_genes = prior$fit$genes, keep_fit = TRUE)
  active <- pl_adopt_preview(prior, g, result, paste("PBMC", method, i))
  # Check that adoption used exactly the trial's PCA, columns, count source, QC and feature order.
  stopifnot(identical(active$fit, result$fit), identical(active$expr$values, result$values),
            identical(active$expr$counts, counts), identical(active$expr$totals, depth),
            identical(active$run$retained, ids), identical(colnames(active$expr$values), ids),
            identical(rownames(active$fit$scores), ids), identical(active$expr$method, method),
            identical(active$normalization$parent_key, prior$key), !identical(active$key, prior$key))
  if (method == "sct") stopifnot(!identical(active$fit$genes, prior$fit$genes))
  else stopifnot(identical(active$fit$genes, prior$fit$genes))       # Freeze every non-recipe transition.
  if (method == "target_median") stopifnot(identical(active$expr$log, active$expr$values))
  else stopifnot(identical(active$expr$log, prior$expr$log))       # Preserve the complete log reference.
  expected <- reference(active)
  error <- max(abs(as.matrix(active$expr$values[active$fit$genes, ]) - expected))
  stopifnot(error < 1e-8, identical(colnames(expected), ids))
  tri <- pl_triangle(active$expr, active$fit, ids[1], 3L)           # Check the projected and leftover lengths.
  stopifnot(abs(tri$total - tri$kept - tri$residual) < 1e-8)
  verify_views(active)
  g <- result$trial_graph                                          # Reuse the displayed graph as the next reference.
  g$fit_key <- active$key                                          # Mirror the graph controller's change of owner.
  cat(sprintf("PASS adopted %s on %d cells, max input error %.3g\n", method, length(ids), error))
}
# Record the precise switch sequence and recheck the original fit after all descendants.
stopifnot(identical(vapply(active$normalization$path, function(step) step$method, ""), methods),
          identical(pl_hash(initial$expr$counts, initial$expr$log, initial$fit$scores), before))
