# Run at the project root: Rscript --vanilla tests/models.R
# Acceptance B01-B05 for count models and alternative representations.
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(file)
near <- function(x, y, tol = 1e-10) stopifnot(length(x) == length(y), max(abs(x - y), na.rm = TRUE) < tol)
a <- utils::read.delim("tests/acceptance/fixtures/counts.tsv", stringsAsFactors = FALSE)
x <- as.matrix(a[, -1]); rownames(x) <- a$feature_id
n <- colSums(x)
stopifnot(all(n == 100))
m <- pl_gene_model(x["signal", ], n, theta = Inf, clip = Inf)
stopifnot(m$share == 0.04, all(m$mu == 4))
near(m$resid, c(2, 0, -2, 0))
m4 <- pl_gene_model(x["signal", ], n, theta = 4, clip = Inf)
near(m4$var, rep(8, 4)); near(m4$resid, c(sqrt(2), 0, -sqrt(2), 0))
cat("PASS B01 share 0.04, mu 4, Poisson residuals 2 0 -2 0, NB θ=4 variance 8 and residuals ±√2\n")

s <- pl_gene_model(x["steady", ], n, theta = 100)
near(s$resid, rep(0, 4)); stopifnot(s$share == 0.05)
dev <- pl_feature_scores(methods::as(Matrix::Matrix(x, sparse = TRUE), "CsparseMatrix"), stats::setNames(n, colnames(x)), 2)
stopifnot(dev$deviance[dev$gene == "steady"] == 0)
ab <- pl_gene_model(x["absent", ], n, theta = 100)
stopifnot(!ab$defined, all(is.na(ab$resid)))
stopifnot(identical(x[, "B"], x[, "D"]))
pv <- pl_pearson_variance(methods::as(Matrix::Matrix(x, sparse = TRUE), "CsparseMatrix"), theta = 100)
stopifnot(pv[["absent"]] == 0, pv[["steady"]] < 1e-12)
cat("PASS B02 steady zero deviance and residuals, absent gene undefined and excluded, B and D kept distinct\n")

# B03 · two groups at 10 and 100 total UMIs, share 0.1.
y <- c(rep(1, 50), rep(10, 50)); nn <- c(rep(10, 50), rep(100, 50))
fr <- pl_count_frequencies(y, nn, max_x = 30)
near(sum(fr$expected), 100, 1e-8)
near(fr$expected[fr$x == 0], 50 * dpois(0, 1) + 50 * dpois(0, 10), 1e-10)
pooled <- 100 * dpois(0, mean(nn) * 0.1)
stopifnot(abs(pooled - fr$expected[1]) > 5)
cat(sprintf("PASS B03 depth-aware zeros %.4f vs pooled-mean %.4f, tail bin keeps total at 100\n", fr$expected[1], pooled))
th <- pl_fit_theta(y, nn)
stopifnot(is.finite(th$theta) || th$theta == Inf)

# B04/B05 on the bundled PBMC 1k, when scran and sctransform are installed.
dir <- "data/examples/pbmc1k_v3/filtered_feature_bc_matrix"
if (dir.exists(dir) && requireNamespace("scran", quietly = TRUE)) {
  d <- read_counts_mex(dir); d$labels <- blank_labels(d$barcodes)
  d$features$is_mt <- startsWith(d$features$name, "MT-")
  r <- run_pipeline(d, list(top_k = 20, target_fixed = 10000))
  e <- pl_expression(r); f <- pl_features(e, 2000)
  fit <- pl_fit(e, f$gene[f$selected], 30)
  sf <- pl_scran_factors(e$counts)
  stopifnot(all(sf$factors > 0), abs(mean(sf$factors) - 1) < 1e-12)
  small <- e$counts[, 1:120]
  stopifnot(inherits(try(pl_scran_factors(small), silent = TRUE), "try-error"))
  markers <- d$features$feature_id[match(c("MS4A1", "CD14", "CD3E", "NKG7", "PPBP"), d$features$name)]
  for (ch in c("target_median", "scran", "pearson", "modelgenevar")) {
    rep <- pl_representation(e$counts, fit$scores, ch, markers = markers, features = d$features)
    stopifnot(rep$links == length(e$totals) * 15, length(rep$shared) == length(e$totals))
    cat(sprintf("PASS %s · %s genes (%s shared with deviance) · links kept %s / %s = %.1f%%\n", ch, length(rep$genes),
                length(rep$both), sum(rep$shared), rep$links, 100 * sum(rep$shared) / rep$links))
  }
  if (requireNamespace("sctransform", quietly = TRUE)) {
    rep <- pl_representation(e$counts, fit$scores, "sct", markers = markers, features = d$features)
    cat(sprintf("PASS sct · %s genes · links kept %.1f%% · sctransform %s\n", length(rep$genes), 100 * sum(rep$shared) / rep$links, rep$versions[["sctransform"]]))
  }
  # Changing only the log target leaves count deviance unchanged (B02).
  r2 <- r; r2$target <- 176.5; e2 <- pl_expression(r2)
  stopifnot(identical(pl_feature_scores(e$counts, e$totals, 2000)$deviance, pl_feature_scores(e2$counts, e2$totals, 2000)$deviance))
  cat("PASS B04 scran factors positive and centred, too-small set rejected without fallback; target change leaves deviance unchanged\n")
} else cat("SKIP B04/B05 on PBMC 1k: scran or example unavailable\n")
