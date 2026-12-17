#!/usr/bin/env Rscript
# Run from the SingleCell Interactive folder. See tools/trace_to_umap.md.
# Classroom: Rscript --vanilla tools/trace_to_umap.R
# One called-cell matrix: Rscript --vanilla tools/trace_to_umap.R --called-tsv counts.tsv output-folder

args <- commandArgs(trailingOnly = TRUE)
real <- length(args) == 3L && args[1] == "--called-tsv"
if (!real && length(args) > 1L)
  stop("Use [output-folder] for the classroom or --called-tsv FILE output-folder.")
out <- if (length(args)) tail(args, 1L) else "trace-umap"
if (file.exists(out)) stop("Please choose a new output folder. Already exists: ", out)
if (!file.exists("R/import.R")) stop("Start in the folder containing SingleCell-Interactive.Rproj.")
packages <- c("Matrix", "jsonlite", "uwot", if (real) c("FNN", "irlba"))
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install these R packages first: ", paste(missing_packages, collapse = ", "))
for (file in c("import.R", "qc.R", "review.R", "normalize.R", "pipeline.R", "phase_math.R"))
  source(file.path("R", file))

# Share the same count-based score, zero handling and tie policy with Explore.
# Preserve the standalone runner's minimum size and CSV column names.
deviance_terms <- function(y, totals, share) {
  d <- pl_binomial(as.numeric(y), rep(unname(totals), each = nrow(y)),
                   rep(unname(share), times = ncol(y)))
  matrix(d, nrow = nrow(y), dimnames = dimnames(y))
}

deviance_rank <- function(counts, totals, requested) {
  features <- pl_feature_scores(counts, totals, requested)
  if (sum(features$deviance > 1e-9) < 2L) stop("Too few varying genes for a map.")
  features[, c("gene", "share", "deviance", "selected")]
}

# Column 1 is the point itself. uwot skips it when evaluating local memberships.
neighbors <- function(pc, k, real) {
  n <- nrow(pc)
  if (real) {
    ans <- FNN::get.knn(pc, k = k, algorithm = "brute")
    idx <- ans$nn.index
    distance <- ans$nn.dist
  } else {
    all_distances <- as.matrix(dist(pc))
    idx <- t(vapply(seq_len(n), function(i) {
      others <- setdiff(seq_len(n), i)
      # Break numerical ties in the classroom by original column order.
      others[order(round(all_distances[i, others], 10))][seq_len(k)]
    }, integer(k)))
    distance <- matrix(all_distances[cbind(c(row(idx)), c(idx))], nrow = n)
  }
  stopifnot(all(idx != row(idx)), all(is.finite(distance)))
  list(idx = cbind(seq_len(n), idx), dist = cbind(0, distance))
}

# Reconstruct the directed weights from uwot's own local distance parameters.
# The packaged graph can omit extremely weak edges during optimization.
audit_edges <- function(nn, fit, ids) {
  i <- c(row(nn$idx[, -1, drop = FALSE]))
  j <- c(nn$idx[, -1, drop = FALSE])
  d <- c(nn$dist[, -1, drop = FALSE])
  rho <- fit$rho[i]
  sigma <- fit$sigma[i]
  w <- rep(1, length(i))
  beyond <- d > rho
  w[beyond] <- exp(-(d[beyond] - rho[beyond]) / sigma[beyond])
  M <- Matrix::sparseMatrix(i = i, j = j, x = w, dims = rep(length(ids), 2L))
  reverse <- as.numeric(M[cbind(j, i)])
  data.frame(barcode = ids[i], neighbor = ids[j], rank = c(col(nn$idx[, -1, drop = FALSE])),
             distance = d, rho = rho, sigma = sigma, directed = w, reverse = reverse,
             union = w + reverse - w * reverse, graph = as.numeric(fit$fgraph[cbind(i, j)]))
}

save_map <- function(coords, real, dimensions, k, path) {
  heading <- if (real) "UMAP of retained barcodes" else "Bob and Joe  /  UMAP of the classroom"
  grDevices::pdf(path, width = 8, height = 6.7, family = "Helvetica", title = heading, bg = "white",
                 useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  par(mar = c(6, 4.7, 5, 2), las = 1, mgp = c(2.1, 0.6, 0), tcl = -0.25,
      fg = "#879CA6", col.axis = "#49616D", col.lab = "#193849")
  span <- max(diff(range(coords$UMAP1)), diff(range(coords$UMAP2)))
  pad <- max(span, 1e-6) * if (real) 0.04 else 0.13
  margins <- function(x) range(x) + c(-pad, pad)
  plot(coords$UMAP1, coords$UMAP2, type = "n", asp = 1, bty = "l",
       xlim = margins(coords$UMAP1), ylim = margins(coords$UMAP2),
       xlab = "UMAP 1", ylab = "UMAP 2", cex.axis = 0.85)
  abline(h = axTicks(2), v = axTicks(1), col = "#E6EDEF", lwd = 0.6)
  if (real) {
    points(coords$UMAP1, coords$UMAP2, pch = 16, col = "#155E7980", cex = 0.5)
  } else {
    points(coords$UMAP1, coords$UMAP2, pch = 21, bg = "#09746C", col = "white", cex = 1.9)
    text(coords$UMAP1, coords$UMAP2, labels = coords$barcode, pos = 3,
         offset = 0.7, cex = 0.95, font = 2, col = "#193849")
  }
  mtext(heading, side = 3, line = 2.45, adj = 0, font = 2, cex = 1.38, col = "#193849")
  mtext(sprintf("%s profiles   /   %d PCs   /   %d neighbors per profile, excluding self   /   seed 42",
                format(nrow(coords), big.mark = ","), dimensions, k),
        side = 3, line = 1, adj = 0, cex = 0.88, col = "#49616D")
  note <- if (real) "Check gene expression, QC and sample metadata before interpreting groups." else
    "Bob and Joe have identical PCA scores. The layout can still place their dots apart."
  mtext(note, side = 1, line = 4.25, adj = 0, cex = 0.85, col = "#49616D")
}

if (real) {
  input <- normalizePath(args[2], mustWork = TRUE)
  data <- read_counts_tsv(input)
  if (ncol(data$counts) > 10000L)
    stop("This exact-neighbor teaching run supports at most 10,000 input barcodes.")
  data$labels <- blank_labels(data$barcodes)
  mt <- startsWith(toupper(data$features$name), "MT-")
  if (!any(mt)) warning("No MT- genes found. Mitochondrial QC unavailable.")
  data$features$is_mt <- if (any(mt)) mt else NA
  run <- run_pipeline(data, list(top_k = 20L, target_fixed = 10000))
} else {
  input <- "data/classroom/counts.csv"
  run <- run_pipeline(classroom_data())
}

counts <- run$branch
totals <- run$totals
if (ncol(counts) < 5L) stop("Fewer than five retained barcodes. Inspect input and QC.")
stopifnot(all(totals > 0))
requested <- if (real) 2000L else 6L
genes <- deviance_rank(counts, totals, requested)
selected <- genes$selected
if (real && (sum(selected) > 4000L || sum(selected) * ncol(counts) > 2e7))
  stop("Selected block too large for this teaching run. Inspect tied feature scores and input size.")

# Compute denominators on ALL genes. Slice the numerator only.
scaled <- counts[selected, , drop = FALSE] %*% Matrix::Diagonal(x = run$target / totals)
dimnames(scaled) <- list(genes$gene[selected], run$retained)
logged <- Matrix::t(log1p(scaled))
set.seed(42)
if (real && min(dim(logged)) > 60L) {
  # prcomp_irlba stores the argument supplied to scale. in the result.
  # Supply the actual SDs so that loadings.csv can reproduce each score.
  mu <- Matrix::colMeans(logged)
  s <- vapply(seq_len(ncol(logged)), function(j) {
    sqrt(sum((logged[, j] - mu[j])^2) / (nrow(logged) - 1))
  }, numeric(1))
  pca <- irlba::prcomp_irlba(logged, n = 30L, center = mu, scale. = s)
} else {
  pca <- prcomp(as.matrix(logged), center = TRUE, scale. = TRUE)
}
available <- sum(pca$sdev > 1e-8 * max(pca$sdev))
if (available < 2L) stop("Fewer than two independent axes after filtering.")
keep <- seq_len(min(available, if (real) 30L else 3L))
pc <- pca$x[, keep, drop = FALSE]
rownames(pc) <- run$retained
colnames(pc) <- paste0("PC", keep)
check_rows <- seq_len(min(10L, nrow(logged)))
standardized <- scale(as.matrix(logged[check_rows, , drop = FALSE]), pca$center, pca$scale)
recomputed <- standardized %*% pca$rotation[, keep, drop = FALSE]
stopifnot(max(abs(recomputed - pc[check_rows, , drop = FALSE])) < 1e-5)
# Every standardized gene contributes 1 unit of sample variance.
variance <- data.frame(component = colnames(pc), variance = pca$sdev[keep]^2,
                       fraction = pca$sdev[keep]^2 / ncol(logged))
k <- min(nrow(pc) - 1L, if (real) 15L else 3L)
nn <- neighbors(pc, k, real)
set.seed(42)
fit <- uwot::umap(pc, nn_method = nn, n_neighbors = k + 1L, n_components = 2L,
                  init = "random", n_epochs = 500L, min_dist = 0.1, spread = 1,
                  seed = 42, n_threads = 1L, n_sgd_threads = 1L,
                  ret_extra = c("fgraph", "sigma", "rho"), verbose = FALSE)
coords <- data.frame(barcode = run$retained, UMAP1 = fit$embedding[, 1], UMAP2 = fit$embedding[, 2])
edges <- audit_edges(nn, fit, run$retained)
stopifnot(all(is.finite(fit$embedding)), nrow(edges) == k * nrow(pc))

if (!real) {
  stopifnot(sum(totals) == 80, sum(selected) == 6L, nrow(pc) == 7L,
            abs(sum(variance$fraction) - 0.9682254) < 1e-6)
  amy <- edges[edges$barcode == "Amy", ]
  stopifnot(identical(amy$neighbor, c("Tess", "Sam", "Lee")),
            abs(sum(amy$directed) - log2(4)) < 1e-4,
            max(abs(amy$union - amy$graph)) < 1e-5)
}

if (!dir.create(out, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create ", out)
save_csv <- function(df, name) write.csv(df, file.path(out, name), row.names = FALSE)
save_csv(cbind(run$metrics, run$review[, c("keep", "reasons")]), "qc.csv")
save_csv(run$limits, "qc_limits.csv")
save_csv(genes[order(-genes$deviance), ], "deviance.csv")
save_csv(data.frame(barcode = run$retained, total = totals, target = run$target), "totals.csv")
save_csv(data.frame(gene = genes$gene[selected], center = pca$center, sd = pca$scale,
                    pca$rotation[, keep, drop = FALSE]), "loadings.csv")
save_csv(variance, "variance.csv")
save_csv(data.frame(barcode = run$retained, pc), "scores.csv")
save_csv(edges[order(match(edges$barcode, run$retained), edges$rank), ], "neighbors.csv")
save_csv(coords, "umap.csv")
save_map(coords, real, ncol(pc), k, file.path(out, "umap.pdf"))
if (!real) {
  terms <- deviance_terms(as.matrix(counts), totals, genes$share)
  save_csv(data.frame(gene = genes$gene, terms), "deviance_terms.csv")
  save_csv(data.frame(gene = genes$gene, as.matrix(counts)), "retained_counts.csv")
  save_csv(data.frame(barcode = run$retained, as.matrix(Matrix::t(scaled))), "per60.csv")
  save_csv(data.frame(barcode = run$retained, as.matrix(logged)), "log1p.csv")
  save_csv(data.frame(barcode = run$retained, scale(as.matrix(logged))), "standardized.csv")
} else {
  saveRDS(logged, file.path(out, "selected_log1p.rds"))
}
writeLines(c(paste("Input MD5", unname(tools::md5sum(input))),
             paste("Mode", if (real) "called TSV, MT- prefix" else "unedited classroom"),
             paste("Normalization target", run$target),
             paste("Deviance rank cutoff with ties", requested),
             paste("PCs used", ncol(pc)), paste("Neighbors including self", k + 1L),
             "UMAP seed 42, random init, 500 epochs, min_dist 0.1, spread 1, single thread",
             capture.output(sessionInfo())), file.path(out, "run.txt"))
message(sprintf("Saved %d retained profiles, %d genes selected, %d PCs in %s",
                nrow(pc), sum(selected), ncol(pc), normalizePath(out)))
