# From the project root run Rscript --vanilla tests/normalization-layers.R.
# Load the production numerical functions without starting a browser.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)

# Report each independent failure so a missing preview cannot hide a wrong PCA trace.
failures <- character()
check <- function(label, expr) {
  tryCatch({ force(expr); cat("PASS", label, "\n") }, error = function(e) {
    failures <<- c(failures, label)
    cat("FAIL", label, conditionMessage(e), "\n")
  })
}

# The shipped panel contains an observed zero for CD79A and a clipped IL7R residual.
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
cell <- "ATGCCAGAACGACT"
genes <- unique(c("CD79A", "IL7R", rev(rownames(panel)[1:60])))  # Preserve an explicit gene order.
expr <- pl_expression(list(branch = panel, target = 10000))        # Keep all 230 measured genes for depth.
fixed <- pl_fit(expr, genes, npc = 10L, seed = 73L)               # Fit more PCs than the graph uses.
graph <- pl_graph(fixed$scores, 5L, 4L, "cosine")                 # Freeze search and weighting choices.
original <- serialize(expr$counts, NULL)                          # Detect any change to the source branch.

check("initial expression exposes the fitted log layer and its method", {
  stopifnot(identical(expr$method, "target_fixed"), identical(expr$values, expr$log))
})

# Derive expectations from every retained cell and every measured gene independently.
y <- as.matrix(panel[genes, ])
mu <- outer(rowSums(y) / sum(panel), Matrix::colSums(panel))
r <- (y - mu) / sqrt(mu + mu^2 / 100)                            # Use negative binomial variance.
signed <- pmax(pmin(r, sqrt(ncol(panel))), -sqrt(ncol(panel)))    # Clip after standardizing.
residual_fit <- pl_fit_layer(signed, genes, npc = 10L, seed = 73L)
active <- expr                                                     # Keep separate log values for teaching.
active$values <- signed
active$method <- "pearson"
check("PCA operates on the active signed layer", {
  calculated <- pl_fit(active, genes, npc = 10L, seed = 73L)
  stopifnot(identical(calculated$scores, residual_fit$scores))
})
check("triangle traces the fitted deviations while the teaching layer stays logged", {
  tri <- pl_triangle(active, residual_fit, cell, 5L)
  stopifnot(identical(tri$terms$value, as.numeric(signed[genes, cell])),
            abs(tri$total - tri$kept - tri$residual) < 1e-8,
            active$log["CD79A", cell] == 0, signed["CD79A", cell] < 0)
})

# Preview an adoptable result. A display-only preview must avoid caching another dense matrix.
preview <- function(method, value = NULL, keep = TRUE) {
  pl_representation(panel, fixed$scores, method, value, n_genes = length(genes),
                    baseline_graph = graph, baseline_genes = genes, seed = 73L, keep_fit = keep)
}

# Recreate the graph from retained PCA scores and compare all distances and fuzzy weights.
verify_fit <- function(x) {
  stopifnot(identical(x$fit$genes, x$genes), identical(colnames(x$values), x$ids),
            identical(x$info$seed, 73L), is.character(x$info$warnings),
            length(x$info$feature_rule) == 1L, nzchar(x$info$feature_rule))
  z <- scale(t(as.matrix(x$values[x$genes, , drop = FALSE])))       # Independently center each gene.
  stopifnot(max(abs(z %*% x$fit$loadings - x$fit$scores)) < 1e-8)
  rebuilt <- pl_graph(x$fit$scores, 5L, 4L, "cosine")
  stopifnot(identical(rebuilt$idx, x$trial_graph$idx), identical(rebuilt$dist, x$trial_graph$dist),
            identical(rebuilt$W, x$trial_graph$W), identical(rebuilt$G, x$trial_graph$G))
}

for (method in c("target_fixed", "target_median")) {
  check(paste(method, "retains every sparse gene, its fitted PCA and graph"), {
    x <- preview(method, if (method == "target_fixed") 5000)
    target <- if (method == "target_fixed") 5000 else median(expr$totals)
    expected <- log1p(sweep(as.matrix(panel), 2L, target / expr$totals, "*"))
    stopifnot(inherits(x$values, "dgCMatrix"), identical(dimnames(x$values), dimnames(panel)),
              max(abs(as.matrix(x$values) - expected)) < 1e-12)
    verify_fit(x)
  })
}
check("Pearson preview retains the clipped matrix and effective settings", {
  x <- preview("pearson")
  stopifnot(identical(x$genes, genes), max(abs(x$values - signed)) < 1e-12,
            x$info$theta == 100, x$info$clip == sqrt(ncol(panel)))
  verify_fit(x)
  compact <- preview("pearson", keep = FALSE)                      # Request the smaller diagnostic result.
  stopifnot(is.null(compact[["fit"]]), is.null(compact[["values"]]), identical(x$new_idx, compact$new_idx))
})
check("a missing signed layer cannot silently fall back to the log reference", {
  broken <- active                                                  # Simulate an incomplete snapshot.
  broken$values <- NULL
  reason <- tryCatch(pl_triangle(broken, residual_fit, cell, 5L), error = conditionMessage)
  stopifnot(is.character(reason), grepl("input is missing", reason))
})
check("retained previews check the transfer budget before fitting", local({
  prior <- options(pencil.phase.max_mib = 0.0001)                   # Force the guard without allocating a big matrix.
  on.exit(options(prior))
  reason <- tryCatch(preview("pearson"), error = conditionMessage)
  stopifnot(is.character(reason), grepl("Retaining this preview", reason))
}))
check("SCT preview retains model coefficients and the direct vst variance floor", {
  x <- preview("sct")
  verify_fit(x)
  pars <- x$info$model_pars_fit[x$genes, , drop = FALSE]           # Align the fitted model by feature ID.
  stopifnot(identical(rownames(pars), x$genes), is.finite(x$info$set_min_var),
            x$info$solver %in% c("glmGamPoi_offset", "nb_offset"))
  fitted <- exp(pars[, "(Intercept)"] + pars[, "log_umi"] * log10(expr$totals[cell]))
  variance <- pmax(fitted + fitted^2 / pars[, "theta"], x$info$set_min_var)
  raw <- (as.numeric(panel[x$genes, cell]) - fitted) / sqrt(variance)
  clipped <- pmax(pmin(raw, x$info$clip[2]), x$info$clip[1])        # Use the recorded package settings.
  stopifnot(max(abs(x$values[x$genes, cell] - clipped)) < 1e-8)
})
check("scran preview retains all logged features and named factors on PBMC 1k", {
  # Reuse the Phase 2A QC decisions. The unreviewed matrix can yield nonpositive factors.
  pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
  pbmc$labels <- blank_labels(pbmc$barcodes)                        # No cell-type labels influence pooling.
  pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")     # Mark human mitochondrial genes.
  layer <- pl_expression(run_pipeline(pbmc, list(top_k = 20, target_fixed = 10000)))
  counts <- layer$counts                                           # Use the complete retained RNA matrix.
  stopifnot(ncol(counts) == 1064L)
  selected <- rownames(counts)[order(Matrix::rowSums(counts), decreasing = TRUE)[1:100]]
  fit <- pl_fit(layer, selected, npc = 10L, seed = 73L)
  g <- pl_graph(fit$scores, 5L, 4L, "cosine")
  x <- pl_representation(counts, fit$scores, "scran", baseline_graph = g, baseline_genes = selected,
                         seed = 73L, keep_fit = TRUE)
  sf <- x$info$scran$factors                                      # Rebuild the sparse entries by column.
  expected <- log1p(counts@x / rep.int(unname(sf), diff(counts@p)))
  stopifnot(identical(names(sf), colnames(counts)), identical(dimnames(x$values), dimnames(counts)),
            inherits(x$values, "dgCMatrix"), max(abs(x$values@x - expected)) < 1e-12)
  verify_fit(x)
})
stopifnot(identical(original, serialize(expr$counts, NULL)))         # Every preview must leave counts untouched.
if (length(failures)) stop(length(failures), " normalization layer failure(s).", call. = FALSE)
