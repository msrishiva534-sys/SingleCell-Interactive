# Run from SingleCell Interactive under the local runtime with Rscript --vanilla tests/withhold-refit.R.
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
failures <- character()
# Report independent failures even when a helper has yet to be implemented.
check <- function(name, test) {
  tryCatch({ force(test); cat("PASS", name, "\n") }, error = function(e) {
    failures <<- c(failures, name)
    cat("FAIL", name, conditionMessage(e), "\n")
  })
}
# Insist the error identifies the offending condition.
reject <- function(expr, reason) {
  why <- tryCatch({ force(expr); "" }, error = conditionMessage)
  if (!grepl(reason, why, ignore.case = TRUE)) stop("Expected ", reason, ". Saw ", why)
}
# Assemble the exact production fit, graph and partition from public panel counts.
data <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")
data$labels <- blank_labels(data$barcodes)
base <- function(rule = "fixed", n = 2000L, npc = 30L) {
  run <- run_pipeline(data, list(top_k = 20L, target_rule = rule, target_fixed = 10000))
  snap <- pl_snapshot(run, pl_identity(data), list(n = n, npc = npc, scale = TRUE, seed = 42L), pl_versions())
  c(snap, pl_compute(pl_payload(snap)))
}
a <- base()
g <- pl_graph(a$fit$scores, 30L, 15L, "euclidean", fit_key = a$key)
p <- pl_leiden(g)
pair <- c("PPBP", "PF4")
three <- c(pair, "GP9")
anchor <- "ATCATCTGACACCA"
counts <- as.matrix(a$expr$counts)                           # Densify this small public reference only.
stopifnot(identical(dim(counts), c(230L,80L)), sum(counts[, anchor]) == 168)
before <- pl_hash(a, g, p)
# Compute the reference PCA independently of all app helpers. Both signs give the same distances.
direct <- function(y, target, k = 30L) {
  layer <- log1p(sweep(y, 2, target / colSums(y), "*"))
  prcomp(t(layer), scale. = TRUE, rank. = k)$x
}
equal_geometry <- function(scores, reference) {
  error <- max(abs(dist(scores) - dist(reference)))
  stopifnot(is.finite(error), error < 1e-8)
}
check("nine-cell reference and GP9 refit agree with independent log PCA and Ward", {
  old <- pl_withhold_refit(a, g, p, pair)
  new <- pl_withhold_refit(a, g, p, three)
  # Define the reference from Ward on the 228 remaining genes before examining any GP9 counts.
  ref <- direct(counts[!rownames(counts) %in% pair, ], 10000)
  ward <- cutree(hclust(dist(ref), method = "ward.D2"), k = 5L)
  ids <- names(ward)[ward == ward[anchor]]
  members <- function(z) names(z)[z == z[anchor]]
  equal_geometry(old$scores, ref)
  equal_geometry(new$scores, direct(counts[!rownames(counts) %in% three, ], 10000))
  stopifnot(length(ids) == 9L, setequal(ids, members(old$partition$membership)),
            setequal(ids, members(new$partition$membership)), sum(old$totals[ids]) == 1438,
            sum(new$totals[ids]) == 1401, old$totals[anchor] == 118, new$totals[anchor] == 115,
            identical(new$omitted, three), !any(three %in% new$genes), identical(new$graph$ids, g$ids),
            !identical(new$graph$fit_key, g$fit_key), identical(pl_hash(a, g, p), before))
})
check("changing only the omitted row cannot leak through depths or the feature ranking", {
  # Select 25 genes so more features can enter when a high-scoring gene is withheld.
  b <- base(n = 25L, npc = 10L)
  gr <- pl_graph(b$fit$scores, 5L, 4L, "cosine", fit_key = b$key)
  part <- pl_leiden(gr, resolution = 0.7, seed = 19L, n_iterations = 3L)
  omit <- b$fit$genes[1L]
  expected <- pl_withhold_refit(b, gr, part, omit)
  b$expr$counts[omit, ] <- seq_len(ncol(counts)) * 100L      # Synthetic contamination confined to that row.
  changed <- pl_withhold_refit(b, gr, part, omit)
  stopifnot(identical(changed$scores, expected$scores), identical(changed$genes, expected$genes),
            !omit %in% changed$genes, length(setdiff(changed$genes, b$fit$genes)) >= 1L,
            identical(changed$graph$settings, gr$settings), changed$partition$resolution == 0.7,
            changed$partition$seed == 19L, changed$partition$n_iterations == 3L)
})
check("median is re-estimated from all remaining measured rows, including non-PCA genes", {
  b <- base("median", 30L, 10L)
  gr <- pl_graph(b$fit$scores, 5L, 4L, "cosine", fit_key = b$key)
  omit <- names(which.max(rowSums(counts)))
  refit <- pl_withhold_refit(b, gr, pl_leiden(gr), omit)
  y <- counts[rownames(counts) != omit, ]
  stopifnot(identical(refit$totals, colSums(y)), refit$target == median(colSums(y)),
            refit$target != b$expr$target, identical(refit$method, "target_median"))
  x <- log1p(sweep(y[refit$genes, ], 2L, refit$target / colSums(y), "*"))
  equal_geometry(refit$scores, prcomp(t(x), scale. = TRUE, rank. = 10L)$x)
})
check("adopted Pearson uses fresh gene shares without changing theta or clipping", {
  trial <- pl_representation(a$expr$counts, a$fit$scores, "pearson", theta = 37,
                            baseline_graph = g, baseline_genes = a$fit$genes, keep_fit = TRUE)
  b <- pl_adopt_preview(a, g, trial, "Signed")
  gr <- trial$trial_graph
  gr$fit_key <- b$key
  z <- pl_withhold_refit(b, gr, pl_leiden(gr), "GP9")
  y <- counts[rownames(counts) != "GP9", ]
  mu <- outer(rowSums(y) / sum(y), colSums(y))
  r <- (y - mu) / sqrt(mu + mu^2 / 37)
  limit <- sqrt(ncol(y))
  bounded <- pmin(pmax(r, -limit), limit)
  equal_geometry(z$scores, prcomp(t(bounded[z$genes, ]), scale. = TRUE, rank. = 30L)$x)
  stopifnot(z$method == "pearson", z$info$theta == 37, z$info$clip == limit, is.null(z$target))
})
check("invalid stable IDs, stale graphs and mismatched partitions stop the refit", {
  reject(pl_withhold_refit(a, g, p, "not_measured"), "feature|gene")
  reject(pl_withhold_refit(a, g, p, c("GP9","GP9")), "unique|duplicate")
  bad <- g
  bad$fit_key <- "earlier"
  reject(pl_withhold_refit(a, bad, p, pair), "graph|fit")
  missing <- p
  missing$membership <- missing$membership[-1]
  reject(pl_withhold_refit(a, g, missing, pair), "membership|partition|cell")
})
check("zero-depth barcode is identified without rerunning QC", {
  b <- a
  b$expr$counts[, anchor] <- 0                            # Artificial cell with expression only in the omitted gene.
  b$expr$counts["GP9", anchor] <- 2
  reject(pl_withhold_refit(b, g, p, "GP9"), anchor)
})
check("loss of fitted rank and oversized work require a compatible analysis", {
  # Synthesize a strictly positive feature matrix with too few rows left to fit 30 PCs.
  b <- a
  b$expr$counts["GP9", ] <- 1
  reject(pl_withhold_refit(b, g, p, setdiff(rownames(counts), c("GP9","PPBP","PF4"))), "rank|PC")
  local({
    prior <- options(pencil.phase.max_mib = 0.001)
    on.exit(options(prior))
    reject(pl_withhold_refit(a, g, p, pair), "memory|MiB")
  })
})
if (length(failures)) stop(length(failures), " withholding refit checks failed.", call. = FALSE)

# The integration gate needs live scran and sctransform. A missing backend fails the requested check.
# Run with Rscript --vanilla tests/withhold-refit.R --cross-method.
if ("--cross-method" %in% commandArgs(trailingOnly = TRUE)) local({
  # This public 10x capture has enough cells for scran pooling. It supplies no cell-type truth.
  pbmc <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")
  pbmc$labels <- blank_labels(pbmc$barcodes)
  pbmc$features$is_mt <- startsWith(pbmc$features$name, "MT-")
  origin <- pl_identity(pbmc)
  qc <- run_pipeline(pbmc, list(top_k = 20L, target_fixed = 10000, capture = origin$capture))
  model <- list(n = 100L, npc = 10L, scale = TRUE, seed = 42L)
  s <- pl_snapshot(qc, origin, model, pl_versions())
  a <- c(s, pl_compute(pl_payload(s)))                      # Start from a production fit, preserving the sparse counts.
  g <- pl_graph(a$fit$scores, 5L, 5L, "cosine", fit_key = a$key)
  gp9 <- pbmc$features$feature_id[pbmc$features$name == "GP9"]
  stopifnot(identical(gp9, "ENSG00000169704"), length(g$ids) == 1064L,
            sum(a$expr$counts[gp9, ]) == 63, !gp9 %in% a$fit$genes)
  original <- pl_hash(a, g)
  # Reproduce an actual switch at the same PCA rank and graph settings.
  adopt <- function(method, parent, graph) {
    trial <- pl_representation(parent$expr$counts, parent$fit$scores, method,
      n_genes = model$n, baseline_graph = graph, baseline_genes = parent$fit$genes, keep_fit = TRUE)
    run <- pl_adopt_preview(parent, graph, trial, method)
    trial$trial_graph$fit_key <- run$key                    # Associate the graph with the newly named fit.
    list(a = run, g = trial$trial_graph)
  }
  compare <- function(active, omit) {
    b <- active$a
    graph <- active$g
    method <- b$expr$method
    old <- pl_leiden(graph, resolution = 0.6, seed = 15L)
    result <- pl_withhold_refit(b, graph, old, omit)
    # Compute expectations separately from the source matrix, even for genes omitted outside the PCA.
    reduced <- a$expr$counts[rownames(a$expr$counts) != omit, , drop = FALSE]
    totals <- Matrix::colSums(reduced)
    stopifnot(!omit %in% result$genes, identical(result$totals, totals), identical(result$graph$ids, g$ids),
              identical(result$graph$settings, g$settings), result$partition$resolution == old$resolution,
              result$partition$seed == old$seed, length(result$genes) >= model$n, identical(result$method, method))
    y <- as.matrix(reduced[result$genes, , drop = FALSE])   # Densify just the 100 selected rows.
    if (method %in% c("target_fixed", "target_median")) {
      target <- if (method == "target_fixed") 10000 else median(totals)
      stopifnot(target == result$target)
      z <- log1p(sweep(y, 2L, target / totals, "*"))
    }
    if (method == "pearson") {
      mu <- outer(rowSums(y) / sum(totals), totals)        # Expected counts from pooled shares and each library.
      r <- (y - mu) / sqrt(mu + mu^2 / 100)                 # Hold the applied dispersion parameter fixed.
      z <- pmin(pmax(r, -sqrt(ncol(y))), sqrt(ncol(y)))
    }
    if (method == "scran") {
      # Fit fresh pools and factors through scran, independently of SingleCell Interactive's wrapper.
      sce <- SingleCellExperiment::SingleCellExperiment(list(counts = reduced))
      groups <- pl_with_seed(model$seed, scran::quickCluster(sce, min.size = 100L))
      sce <- scran::computeSumFactors(sce, clusters = groups, sizes = seq(21L, 101L, 5L), positive = FALSE)
      sf <- BiocGenerics::sizeFactors(sce)
      z <- log1p(sweep(y, 2L, sf / mean(sf), "/"))
    }
    if (identical(b$normalization$info$feature_rule, "sct_residual_variance")) {
      # Even after switching from SCT to Pearson the gene ranking still comes from SCT.
      vst <- pl_with_seed(model$seed, sctransform::vst(reduced, vst.flavor = "v2",
        min_cells = 5L, verbosity = 0, n_genes = 2000L))
      top <- head(rownames(vst$gene_attr)[order(vst$gene_attr$residual_variance, decreasing = TRUE)], model$n)
      stopifnot(identical(top, result$genes), identical(vst$arguments$method, result$info$mask_solver))
      if (method == "sct") z <- vst$y[top, colnames(reduced), drop = FALSE]
    }
    # Pairwise distances remove the arbitrary choice of sign for each component.
    independent <- stats::prcomp(t(z), scale. = TRUE, rank. = model$npc)$x
    error <- max(abs(stats::dist(independent) - stats::dist(result$scores)))
    stopifnot(is.finite(error), error < 1e-8)
    cat(sprintf("PASS %s (%s), omit %s, solver %s, max PCA distance error %.6g\n",
      method, result$info$feature_rule, omit, result$info$solver, error))
  }
  compare(list(a = a, g = g), gp9)                         # GP9 contributes to depth despite missing the PCA cutoff.
  for (method in c("target_median", "pearson", "scran"))
    compare(adopt(method, a, g), gp9)                      # Compare each alternative against the same fixed parent.
  sct <- adopt("sct", a, g)
  compare(sct, gp9)
  # Force the inherited ranking to fill a vacancy. Reusing the old list would lose one fitted gene.
  compare(adopt("pearson", sct$a, sct$g), sct$a$fit$genes[1L])
  stopifnot(identical(original, pl_hash(a, g)))
  cat("PASS PBMC1k cross-method withholding\n")
})
