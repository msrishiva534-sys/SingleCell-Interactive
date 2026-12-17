# From the application root run Rscript --vanilla tests/normalization-controls.R.
# These public PBMC checks verify arithmetic and settings, not biological accuracy.
# Source the same implementation as Explore. Missing backends must fail this test.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)

# Use one capture and the original QC rules so each barcode identifies the same cell.
pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
pbmc$labels <- blank_labels(pbmc$barcodes)                         # No curated cell types.
pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")      # Human gene symbols.
qc <- run_pipeline(pbmc, list(top_k = 20, target_fixed = 10000))  # Retain post-QC cells.
counts <- qc$branch                                               # Keep all RNA genes.
ids <- colnames(counts)                                           # Freeze barcode order.
depth <- Matrix::colSums(counts)                                  # Use the full denominator.
stopifnot(nrow(counts) == 33538L, length(ids) == 1064L, all(depth > 0))
# Restrict PCA to 100 features to keep an independent exact decomposition inexpensive.
expr <- pl_expression(qc)
ranked <- pl_features(expr, 100L)                                 # Select on count deviance.
fit <- pl_fit(expr, ranked$gene[ranked$selected], npc = 10L)       # Retain ten fitted PCs.
graph <- pl_graph(fit$scores, 5L, 5L, "cosine")                    # Use five PCs for five links.
stopifnot(length(fit$genes) == 100L, identical(graph$ids, ids))

# Refit a dense reference PCA and compute every pairwise distance without app helpers.
reference_links <- function(layer) {
  # Require the actual supplied cell order before using row indices as identities.
  stopifnot(identical(colnames(layer), ids), all(is.finite(layer)))
  # Each gene is a centered, unit-SD column and each cell is a row.
  pcs <- stats::prcomp(t(layer), scale. = TRUE, rank. = 10L)$x[, 1:5, drop = FALSE]
  # Unit-vector Euclidean distances give the same order as cosine distances.
  lengths <- sqrt(rowSums(pcs^2))
  stopifnot(all(lengths > 0))                                     # Cosine needs a direction.
  d <- as.matrix(stats::dist(pcs / lengths))                      # Independent all-pairs search.
  diag(d) <- Inf                                                  # Exclude only the query cell.
  # Keep the five nearest other barcodes in rank order, breaking ties by input order.
  t(vapply(seq_along(ids), function(i) order(d[i, ], seq_along(ids))[1:5], integer(5)))
}

# Count each directed edge once per origin, regardless of its position in the list.
shared_links <- function(a, b) {
  vapply(seq_along(ids), function(i) sum(a[i, ] %in% b[i, ]), integer(1))
}

# Invoke the package directly, freezing the preclustering seed used by the preview.
sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
set.seed(42L)
groups <- scran::quickCluster(sce, min.size = 100L)                # Pool within preclusters.
sce <- scran::computeSumFactors(sce, clusters = groups, positive = FALSE)
sf <- BiocGenerics::sizeFactors(sce)                              # Inspect unmodified estimates.
stopifnot(identical(colnames(sce), ids), all(is.finite(sf)), all(sf > 0))
sf <- sf / mean(sf)                                               # Factors have mean one.
library_sf <- depth / mean(depth)                                 # Match the library scale.
# Compare the two factors for each cell before summarizing within its precluster.
ratio <- tapply(library_sf / sf, groups, stats::median)
# Ensure this fixture would detect the former ratio-of-medians calculation.
wrong <- tapply(library_sf, groups, stats::median) / tapply(sf, groups, stats::median)
stopifnot(any(abs(wrong - ratio) > 1e-6))

# Run the production preview from the committed graph, keeping the active genes.
trial <- pl_representation(counts, fit$scores, "scran", n_genes = 100L, npcs = 10L,
                           baseline_graph = graph, baseline_genes = fit$genes)
pool <- trial$info$scran                                          # Actual pooled estimates.
matched <- pool$matched                                           # Mean-depth library control.
stopifnot(identical(trial$mode, "normalization"), identical(trial$genes, fit$genes),
          identical(names(pool$factors), ids), identical(names(pool$clusters), ids),
          identical(unname(pool$clusters), as.character(groups)),
          setequal(names(pool$median_ratio), names(ratio)))
# Align named groups before checking the maximum absolute numerical discrepancy.
factor_error <- max(abs(pool$factors - sf))
ratio_error <- max(abs(pool$median_ratio[names(ratio)] - as.numeric(ratio)))
stopifnot(factor_error < 1e-10, ratio_error < 1e-10)
cat(sprintf("PASS scran %s, %d preclusters, max errors %.3g for factors and %.3g for median ratios\n",
            as.character(packageVersion("scran")), length(ratio), factor_error, ratio_error))

# Densify only the selected genes. Depth and scran factors still use the full matrix.
selected <- as.matrix(counts[fit$genes, , drop = FALSE])
# Separate the effect of changing the log target from changing the size factors.
active <- reference_links(log1p(sweep(selected, 2L, depth / 10000, "/")))
control <- reference_links(log1p(sweep(selected, 2L, library_sf, "/")))
pooled <- reference_links(log1p(sweep(selected, 2L, sf, "/")))
# Verify both denominators and the exact ordered neighbors, not just the totals.
stopifnot(!identical(active, control), identical(active, trial$base_idx),
          identical(pooled, trial$new_idx), identical(control, matched$base_idx),
          isTRUE(all.equal(matched$target, mean(depth), tolerance = 1e-12)),
          trial$links == length(active), matched$links == length(control),
          identical(as.integer(trial$shared), shared_links(active, pooled)),
          identical(as.integer(matched$shared), shared_links(control, pooled)))
cat(sprintf("PASS scran links retained vs target 10000 and mean %.4f were %d/%d and %d/%d\n",
            mean(depth), sum(trial$shared), trial$links, sum(matched$shared), matched$links))

# SCTransform v2 changes both the numerical representation and the gene ranking.
recipe <- pl_representation(counts, fit$scores, "sct", n_genes = 100L, npcs = 10L,
                            baseline_graph = graph, baseline_genes = fit$genes)
# Refit the package directly using the same training subset size and sampling seed.
set.seed(42L)
vst <- sctransform::vst(counts, vst.flavor = "v2", n_genes = 2000L, verbosity = 0)
# Read the method resolved by the package, including its native fallback if in use.
solver <- vst$arguments$method
stopifnot(length(solver) == 1L, nzchar(solver), identical(recipe$info$solver, solver),
          identical(recipe$mode, "recipe"), identical(recipe$base_idx, active))
# Follow the fitted residual variances to determine which genes enter this recipe.
variance <- vst$gene_attr$residual_variance
names(variance) <- rownames(vst$gene_attr)                        # Preserve stable feature IDs.
genes <- names(sort(variance, decreasing = TRUE))[1:100]
# Use the returned signed residuals directly, without applying another logarithm.
residual_links <- reference_links(vst$y[genes, ids, drop = FALSE])
stopifnot(identical(recipe$genes, genes), identical(recipe$new_idx, residual_links),
          identical(as.integer(recipe$shared), shared_links(active, residual_links)))
cat(sprintf("PASS sctransform %s v2 solver %s, %d selected feature IDs and %d ordered links\n",
            as.character(packageVersion("sctransform")), solver, length(genes), length(residual_links)))
