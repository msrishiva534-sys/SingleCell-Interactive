# From the project root run Rscript --vanilla tests/normalization-signed.R.
# Load only the numerical functions and the readers for the two bundled panels.
for (file in c("import", "phase_math", "norm_math")) source(file.path("R", paste0(file, ".R")))

# Stress cancellation, negative values, implicit zeros and roundoff independently of biology.
edge <- cbind(negative = c(-2, -1, 0), mixed = c(-4, 0, 2), absent = rep(0, 3),
              offset = -1e10 + 1:3, tiny = c(-2, -1, 0) * 1e-12, constant = rep(-3, 3),
              roundoff = -1 + c(0, .Machine$double.eps, 0))
# Supply an independent sample SD and mark numerical noise around a constant as zero.
expected <- apply(edge, 2L, stats::sd)
expected["roundoff"] <- 0
# The same gene can be held as an R matrix, a dense Matrix object or a sparse column.
for (x in list(edge, Matrix::Matrix(edge, sparse = FALSE), Matrix::Matrix(edge, sparse = TRUE))) {
  # Include all cells, even when a zero took no storage in the compressed column.
  moments <- pl_moments(x)
  # Require the tiny signal to survive and the unvarying columns to stay excluded.
  stopifnot(isTRUE(all.equal(moments$center, colMeans(edge))),
            isTRUE(all.equal(moments$sd, expected)), moments$sd["tiny"] > 0,
            identical(names(which(moments$sd == 0)), c("absent", "constant", "roundoff")))
}
cat("PASS signed dense and sparse means, sample SD, implicit zeros and negative near-constants\n")

# Compare real clipped Pearson residuals with a separately standardized, exact PCA.
verify_pca <- function(counts, genes, solver) {
  # The model must use full cell depths, even when only a few genes enter PCA.
  values <- pl_pearson_residuals(counts, genes)
  # Ensure we exercise a signed dense input, including low observations.
  stopifnot(is.matrix(values), any(values < 0), any(values > 0), all(is.finite(values)))
  # Use an exact SVD as the independent reference for both production solvers.
  reference <- stats::prcomp(t(values), scale. = TRUE, rank. = 4L)
  # Detect accidental changes to the session's random stream by iterative PCA.
  set.seed(543)
  before <- .Random.seed
  # Changing only the storage format must preserve the fitted subspace.
  for (layer in list(values, Matrix::Matrix(values, sparse = TRUE))) {
    # Fit directly from residuals so a second log transformation cannot enter the path.
    fit <- pl_fit_layer(layer, genes, npc = 4L, seed = 174L)
    # Confirm solver choice, retained IDs and isolation of the seed.
    stopifnot(identical(fit$solver, solver), identical(fit$genes, genes),
              identical(rownames(fit$scores), colnames(counts)), identical(.Random.seed, before))
    # Compare projectors to allow arbitrary signs of corresponding principal components.
    projection_error <- max(abs(tcrossprod(fit$loadings) - tcrossprod(reference$rotation)))
    # Compare the variance along each axis and the score from the actual fitted basis.
    variance_error <- max(abs(fit$variance - reference$sdev[1:4]^2))
    score_error <- max(abs(fit$scores - scale(t(values)) %*% fit$loadings))
    # Allow the iterative solver's convergence tolerance and floating-point roundoff.
    stopifnot(projection_error < 1e-6, variance_error < 1e-7, score_error < 1e-8)
    cat(sprintf("PASS %s %s (%d genes × %d cells) max errors for projection %.3g, variance %.3g, scores %.3g\n",
                solver, class(layer)[1L], nrow(layer), ncol(layer), projection_error, variance_error, score_error))
  }
}

# The 80-cell panel fits exactly. Reverse gene order to catch implicit reordering.
panel <- read_counts_tsv("data/examples/pbmc_small.tsv.gz")$counts
verify_pca(panel, rev(rownames(panel)), "base::svd")

# A 512-gene subset of PBMC 1k crosses the 500,000-entry iterative solver threshold.
large <- read_counts_mex("data/examples/pbmc1k_v3/filtered_feature_bc_matrix")$counts
# Select expressed genes without calling the app's feature ranking or altering the denominator.
expressed <- order(Matrix::rowSums(large), decreasing = TRUE)[seq_len(512L)]
verify_pca(large, rownames(large)[expressed], "irlba::irlba")
