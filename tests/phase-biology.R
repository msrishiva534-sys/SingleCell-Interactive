# Run in the extracted project root with Rscript --vanilla tests/phase-biology.R
# Offline. No downloads. Tiny synthetic panels plus an optional local public fixture.
for (f in c("import", "review", "qc", "normalize", "pipeline", "phase_math")) {
  source(file.path("R", paste0(f, ".R")))
}

same_values <- function(x, y, tol = 1e-11) {
  stopifnot(identical(dim(x), dim(y)), length(x) == length(y),
            all(is.finite(x)), all(is.finite(y)), max(abs(x - y)) <= tol)
}

# Exercise the actual upload readers. A deliberately reversed label order
# should not affect which IDs are retained.
from_tsv <- function(x) {
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  utils::write.table(as.matrix(x), path, sep = "\t", quote = FALSE, col.names = NA)
  d <- read_counts_tsv(path)
  d$labels <- blank_labels(rev(d$barcodes))
  stopifnot(identical(dimnames(d$counts), dimnames(x)), all(as.matrix(d$counts) == as.matrix(x)))
  d
}

# Freeze membership for a comparison. This deliberately overrides any flags
# on the specified positive-depth test barcodes. It is not a QC recommendation.
fixed_set <- function(d, rule = "fixed", keep = d$barcodes) {
  review <- data.frame(barcode = rev(d$barcodes), keep = rev(d$barcodes) %in% keep,
                       reason = "fixed membership for method comparison")
  r <- run_pipeline(d, list(top_k = 20, target_fixed = 10000, target_rule = rule,
                            overrides = review))
  stopifnot(identical(r$retained, d$barcodes[d$barcodes %in% keep]))
  e <- pl_expression(r)
  stopifnot(identical(dimnames(e$log), list(rownames(d$counts), r$retained)),
            identical(names(e$totals), r$retained), inherits(e$log, "sparseMatrix"))
  list(run = r, expression = e)
}

# Page 143. A target can change which gap is shorter for one gene.
total <- c(A = 1000, B = 1000, C = 1000, D = 80, E = 120, F = 160, G = 180)
one <- c(0, 1, 3, 0, 0, 0, 0)
d <- from_tsv(rbind(marker = one, rest = total - one))
a <- fixed_set(d)$expression
b <- fixed_set(d, "median")$expression
stopifnot(a$target == 10000, b$target == 180)
for (e in list(a, b)) {
  same_values(e$log["marker", ], log1p(e$target * one / total))
  stopifnot(all(as.matrix(e$log > 0) == as.matrix(d$counts > 0)))
}
gaps <- function(e) diff(e$log["marker", c("A", "B", "C")])
stopifnot(gaps(a)[1] > gaps(a)[2], gaps(b)[1] < gaps(b)[2])
# Removing a low-depth cell changes the median but preserves the fixed-target trace.
subset_ids <- setdiff(names(total), "D")
am <- fixed_set(d, keep = subset_ids)$expression
bm <- fixed_set(d, "median", subset_ids)$expression
stopifnot(identical(as.matrix(a$log[, subset_ids]), as.matrix(am$log)),
          bm$target == 590, bm$log["marker", "B"] > b$log["marker", "B"])
cat("PASS single-count gap reversal, zero preservation, QC median shift 180 -> 590\n")

# Synthetic mixed-modality MEX. Doubling all RNA counts is invisible to total
# normalization. Adding RNA only to another gene dilutes an unchanged count.
mixed_mex <- function() {
  path <- tempfile()
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE))
  x <- rbind(c(5, 10, 5), c(95, 190, 195), c(30, 0, 75000))
  Matrix::writeMM(Matrix::Matrix(x, sparse = TRUE), file.path(path, "matrix.mtx"))
  writeLines(c("rna1\tSAME\tGene Expression", "rna2\tSAME\tGene Expression",
               "adt\tSAME\tAntibody Capture"), file.path(path, "features.tsv"))
  writeLines(c("original", "doubled", "diluted"), file.path(path, "barcodes.tsv"))
  d <- read_counts_mex(path)
  d$format <- "mex"
  d$labels <- blank_labels(d$barcodes)
  d
}
d <- mixed_mex()
run <- fixed_set(d)
e <- run$expression
stopifnot(identical(rownames(e$counts), c("rna1", "rna2")),
          all(is.na(run$run$metrics$mt_pct)), all(e$totals == c(100, 200, 200)))
same_values(e$log["rna1", ], log1p(c(500, 500, 250)))
same_values(e$log[, "original"], e$log[, "doubled"])
cat("PASS mixed MEX, repeated symbols, unavailable MT, dilution and proportional RNA shift\n")

# Test-only distance diagnostic for pp. 137 and 141. No graph is fit by the app.
five <- function(cell_matrix) {
  ids <- rownames(cell_matrix)
  dd <- as.matrix(stats::dist(cell_matrix))
  diag(dd) <- Inf
  out <- t(vapply(ids, function(id) ids[order(dd[id, ], ids, method = "radix")[1:5]],
                  character(5)))
  stopifnot(identical(rownames(out), ids), !any(out == ids))
  out
}

public_fixture <- function() {
  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      utils::packageVersion("SeuratObject") < "5.0.0") {
    cat("SKIP public PBMC checks require local SeuratObject >= 5\n")
    return(invisible(NULL))
  }
  utils::data("pbmc_small", package = "SeuratObject", envir = environment())
  x <- SeuratObject::LayerData(pbmc_small, assay = "RNA", layer = "counts")
  stopifnot(identical(dim(x), c(230L, 80L)), sum(x) == 19633)
  d <- from_tsv(x)
  # Full public input before any overrides or marker holdouts.
  original <- run_pipeline(d, list(top_k = 20, target_fixed = 10000, target_rule = "fixed"))
  stopifnot(identical(original$retained, colnames(x)), all(is.na(original$metrics$mt_pct)))
  original_expr <- pl_expression(original)
  all_genes <- pl_features(original_expr, n = 2000L)
  p <- pl_fit(original_expr, all_genes$gene[all_genes$selected], npc = 30L, scale = TRUE)
  stopifnot(identical(rownames(p$scores), colnames(x)), setequal(p$genes, rownames(x)),
            ncol(p$scores) == 30L)
  dense <- log1p(10000 * sweep(as.matrix(x), 2L, Matrix::colSums(x), "/"))
  reference <- stats::prcomp(t(dense), center = TRUE, scale. = TRUE)
  same_values(p$variance, reference$sdev[1:30]^2, 1e-8)
  same_values(p$total_variance, sum(reference$sdev^2), 1e-8)
  cat(sprintf("PASS default QC with top 20, 80/80, 30 PCs explain %.4f%% of total variance\n",
              100 * sum(p$variance) / p$total_variance))
  f <- fixed_set(d)
  id <- "ATGCCAGAACGACT"
  tr <- run_trace(f$run, "IL7R")
  i <- match(id, tr$barcode)
  stopifnot(tr$observed[i] == 5, tr$total[i] == 70)
  same_values(f$expression$log["IL7R", id], log1p(5 * 10000 / 70))
  same_values(f$expression$log["IL7R", ], tr$logged)
  cat("PASS SeuratObject", as.character(utils::packageVersion("SeuratObject")),
      "pbmc_small 230 x 80, 19633 counts, IL7R trace", tr$logged[i], "\n")

  if (requireNamespace("Seurat", quietly = TRUE)) {
    for (e in list(f$expression, fixed_set(d, "median")$expression)) {
      y <- Seurat::NormalizeData(x, normalization.method = "LogNormalize",
                                 scale.factor = e$target, verbose = FALSE)
      stopifnot(identical(dimnames(y), dimnames(e$log)))
      same_values(as.matrix(y), as.matrix(e$log))
      cat("PASS Seurat", as.character(utils::packageVersion("Seurat")), "at", e$target,
          "max absolute difference", max(abs(y - e$log)), "\n")
    }
  } else cat("SKIP Seurat cross-check requires local Seurat\n")

  # Withhold the marker before totals. Use all 229 remaining features, without PCA.
  status <- x["MS4A1", ] > 0
  hidden <- from_tsv(x[rownames(x) != "MS4A1", , drop = FALSE])
  fixed <- fixed_set(hidden)$expression
  med <- fixed_set(hidden, "median")$expression
  stopifnot(sum(status) == 12, med$target == 180, all(sort(med$totals)[40:41] == c(173, 187)))
  inspect <- function(e) {
    nn <- five(t(as.matrix(e$log)))
    pos <- matrix(status[nn], nrow = nrow(nn))
    yes <- status[rownames(nn)]
    list(ids = nn, matched = c(sum(pos[yes, ]), sum(!pos[!yes, ])))
  }
  hi <- inspect(fixed)
  lo <- inspect(med)
  test_id <- "CTAAACCTGTGCAT"
  stopifnot(all(hi$matched == c(51, 324)), all(lo$matched == c(49, 327)),
            identical(unname(hi$ids[test_id, ]), c("GTAAGCACTCATTC", "TACGCCACTCCGAA",
                       "CATGAGACACGGGA", "TACATCACGCTAAC", "AGAGATGATCTCGC")),
            identical(unname(lo$ids[test_id, ]), c("ATACCACTCTAAGC", "AGAGATGATCTCGC",
                       "TTGAGGACTACGCA", "TACGCCACTCCGAA", "GACATTCTCCACCT")))
  cat("PASS held-out MS4A1, 51/60 vs 49/60 positive, 324/340 vs 327/340 zero links, exact IDs\n")

  # Independent extension. Keep three markers out of totals, ranking and PCA.
  # At least two observed genes is a descriptive grouping, never an identity label.
  panel <- c("MS4A1", "CD79A", "CD79B")
  group <- Matrix::colSums(x[panel, ] > 0) >= 2L
  d <- from_tsv(x[!rownames(x) %in% panel, , drop = FALSE])
  # Independent likelihood reference. Compare each gene's saturated and
  # common-share binomial log probabilities including the zero observations.
  sizes <- colSums(as.matrix(d$counts))
  dev <- apply(as.matrix(d$counts), 1L, function(row) {
    2 * sum(dbinom(row, sizes, row / sizes, log = TRUE) -
            dbinom(row, sizes, sum(row) / sum(sizes), log = TRUE))
  })
  stopifnot(sum(group) == 11L, median(sizes) == 176.5)
  links <- list()
  previous <- NULL
  for (rule in c("fixed", "median")) {
    e <- fixed_set(d, rule)$expression
    ranking <- pl_features(e, n = 50L)
    selected <- ranking$gene[ranking$selected]
    same_values(ranking$deviance, dev[ranking$gene], 1e-8)
    stopifnot(setequal(selected, names(sort(dev, decreasing = TRUE))[1:50]))
    if (!is.null(previous)) stopifnot(identical(previous, selected))
    previous <- selected
    fit <- pl_fit(e, selected, npc = 5L, scale = TRUE, seed = 42L)
    stopifnot(!any(panel %in% fit$genes), setequal(fit$genes, selected),
              identical(rownames(fit$scores), colnames(x)), ncol(fit$scores) == 5L)
    dense <- log1p(sweep(as.matrix(d$counts), 2, sizes, "/") * e$target)
    ref <- stats::prcomp(t(dense[fit$genes, , drop = FALSE]), center = TRUE, scale. = TRUE)
    same_values(as.numeric(stats::dist(fit$scores)), as.numeric(stats::dist(ref$x[, 1:5])), 1e-8)
    check <- pl_triangle(e, fit, test_id, 5L)
    same_values(check$total, check$kept + check$residual, 1e-8)
    nn <- five(fit$scores)
    links[[rule]] <- nn[group[rownames(nn)], , drop = FALSE]
    hits <- sum(group[links[[rule]]])
    stopifnot(hits == 49L, sum(!group[nn[!group[rownames(nn)], , drop = FALSE]]) == 340L)
    cat(sprintf("PASS panel held out, target %g, %d genes, 5 PCs, %d/%d links within >=2 detections\n",
                e$target, length(selected), hits, 5L * sum(group)))
  }
  retained <- vapply(names(group)[group], function(id) {
    length(intersect(links$fixed[id, ], links$median[id, ]))
  }, integer(1))
  stopifnot(sum(retained) == 34L, all(retained < 5L))
  cat("PASS despite matching group counts only 34/55 links persist, all 11 lists change\n")
}
public_fixture()
