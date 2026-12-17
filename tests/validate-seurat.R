# Optional numerical cross-check. Run from the extracted SingleCell Interactive project:
# Rscript --vanilla tests/validate-seurat.R "/path/to/your.counts.matrix.tsv"
# Input is an uncompressed, filtered gene-by-barcode UMI TSV with gene symbols
# in column 1. The barcode header may include or omit the corner field.
# No data are sent anywhere. Only aggregate diagnostics are printed.
# This checks numerical agreement, not the biological suitability of cutoffs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !file.exists(args[1L]) || grepl("[.]gz$", args[1L]))
  stop("Provide an existing, uncompressed counts TSV as the only argument.")
path <- normalizePath(args[1L])
pkgs <- c("Seurat", "SeuratObject", "Matrix", "data.table", "jsonlite")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Optional validation requires: ", paste(missing, collapse = ", "))
cat(R.version.string, "\n")
for (pkg in pkgs) cat(pkg, as.character(packageVersion(pkg)), "\n")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
roots <- c(getwd(), dirname(dirname(normalizePath(script))))
project <- roots[file.exists(file.path(roots, "R", "import.R"))][1L]
if (is.na(project)) stop("Run this check from the SingleCell Interactive project folder.")
lab <- new.env(parent = globalenv())
for (f in c("import.R", "review.R", "qc.R", "normalize.R", "pipeline.R"))
  sys.source(file.path(project, "R", f), envir = lab)

# Re-read the file independently of the app. This reference check temporarily
# holds a dense copy, so use a manageable matrix.
d <- data.table::fread(path, sep = "\t", skip = 1, header = FALSE,
                       quote = "", colClasses = list(character = 1L),
                       nThread = 2, showProgress = FALSE, na.strings = NULL)
genes <- d[[1L]]
d[[1L]] <- NULL
header <- sub("^\ufeff", "", readLines(path, n = 1L))
ids <- strsplit(header, "\t", fixed = TRUE)[[1L]]
if (length(ids) == ncol(d) + 1L) ids <- ids[-1L]
stopifnot(length(ids) == ncol(d), !anyDuplicated(ids), !anyDuplicated(genes))
is_mt <- startsWith(toupper(genes), "MT-")
if (!any(is_mt)) stop("This reference check requires MT- gene symbols.")
tot <- vapply(d, sum, numeric(1))
if (any(tot == 0)) stop("This reference check requires positive-depth barcodes.")
detected <- vapply(d, function(v) sum(v > 0), numeric(1))
mt <- vapply(d, function(v) sum(v[is_mt]), numeric(1))
top <- vapply(d, function(v) sum(head(sort(v, decreasing = TRUE), 20L)), numeric(1))
ref <- methods::as(Matrix::Matrix(as.matrix(d), sparse = TRUE), "dgCMatrix")
dimnames(ref) <- list(genes, ids)
rm(d)
invisible(gc())
app <- lab$read_counts_tsv(path)
stopifnot(identical(dimnames(app$counts), dimnames(ref)),
          Matrix::nnzero(app$counts - ref) == 0L)
cat(sprintf("Import agrees on %d genes x %d barcodes, %.0f counts, %.0f nonzeros.\n",
            nrow(ref), ncol(ref), sum(ref), Matrix::nnzero(ref)))
app$labels <- lab$blank_labels(app$barcodes)
app$features$is_mt <- startsWith(toupper(app$features$name), "MT-")
run <- lab$run_pipeline(app, list(top_k = 20, target_fixed = 10000))
stopifnot(identical(run$metrics$barcode, ids), identical(run$flags$barcode, ids))
check <- function(a, b, tag, tol = 1e-10) {
  if (!identical(dim(a), dim(b)) || length(a) != length(b) || !length(a))
    stop(tag, ": invalid dimensions")
  delta <- max(abs(a - b))
  if (!is.finite(delta) || delta > tol) stop(tag, ": maximum absolute error ", delta)
  cat(sprintf("PASS  %-48s max abs error %.4g\n", tag, delta))
}

# Compare per-barcode QC to Seurat and a separate implementation in base R.
obj <- SeuratObject::CreateSeuratObject(counts = ref, min.cells = 0, min.features = 0)
stopifnot(identical(colnames(obj), ids))
check(run$metrics$total, obj$nCount_RNA, "Seurat nCount_RNA", 0)
check(run$metrics$genes, obj$nFeature_RNA, "Seurat nFeature_RNA", 0)
check(run$metrics$mt_pct, Seurat::PercentageFeatureSet(obj, features = rownames(obj)[is_mt]),
      "Seurat mitochondrial percentage")
rm(obj)
invisible(gc())
qc <- data.frame(total = tot, genes = detected, mt = mt, other = tot - mt,
                 topk_sum = top, topk_pct = top / tot * 100, mt_pct = mt / tot * 100,
                 log1p_total = log(1 + tot), log1p_genes = log(1 + detected),
                 mt_logodds = log(mt + 1) - log(tot - mt + 1))
for (nm in names(qc)) check(run$metrics[[nm]], qc[[nm]], paste("Independent", nm))
stopifnot(all(run$metrics$scorable))
cols <- c(total = "log1p_total", genes = "log1p_genes", topk = "topk_pct", mt = "mt_logodds")
f <- qc[, cols]
center <- vapply(f, median, numeric(1))
spread <- vapply(f, function(v) median(abs(v - median(v))), numeric(1))
radius <- spread * c(5, 5, 5, 3)
stopifnot(identical(run$limits$metric, names(cols)), is.na(run$limits$lower[4]))
check(run$limits$median, center, "Independent QC centers")
check(run$limits$mad, spread, "Independent unscaled MADs")
check(run$limits$lower[1:3], (center - radius)[1:3], "QC lower limits")
check(run$limits$upper, center + radius, "QC upper limits")
flags <- lapply(seq_along(cols), function(j) {
  v <- f[[j]]
  spread[j] > 0 & ((v > center[j] + radius[j]) |
                     (j != 4 & v < center[j] - radius[j]))
})
names(flags) <- c("flag_total", "flag_genes", "flag_topk", "flag_mt_relative")
flags$flag_mt_pct <- qc$mt_pct > 8
flags$flag_mt <- flags$flag_mt_relative & flags$flag_mt_pct
flags$flagged <- flags$flag_total | flags$flag_genes | flags$flag_topk | flags$flag_mt
for (nm in names(flags)) {
  stopifnot(identical(unname(flags[[nm]]), unname(run$flags[[nm]])))
  cat(sprintf("PASS  %-24s %d barcodes\n", nm, sum(flags[[nm]])))
}
keep <- !flags$flagged
stopifnot(any(keep), identical(run$retained, ids[keep]))
retained <- ref[, keep, drop = FALSE]
stopifnot(identical(dimnames(run$branch), dimnames(retained)), Matrix::nnzero(run$branch - retained) == 0L)
cat(sprintf("Retained %d of %d barcodes. Comparing %.0f entries per target.\n",
            sum(keep), ncol(ref), prod(dim(retained))))
for (rule in c("fixed", "median")) {
  target <- if (rule == "fixed") 10000 else median(tot[keep])
  current <- if (rule == "fixed") run else
    lab$run_pipeline(app, list(top_k = 20, target_rule = "median", target_fixed = 10000))
  stopifnot(identical(current$retained, ids[keep]), current$target == target)
  cat("Target", rule, target, "\n")
  logref <- Seurat::NormalizeData(retained, normalization.method = "LogNormalize",
                                  scale.factor = target, verbose = FALSE)
  observed <- lab$normalize_counts(current$branch, current$target)
  stopifnot(identical(dimnames(logref), dimnames(observed$logged)))
  check(Matrix::colSums(observed$scaled), rep(target, sum(keep)), "Scaled column totals", 1e-7)
  check(observed$logged, logref, "Seurat LogNormalize across the retained matrix")
  # The UI computes one gene at a time. Exercise abundant, sparse and MT rows.
  pick <- unique(c(1L, nrow(ref), which.max(Matrix::rowSums(ref)), which(is_mt)[1L],
                   which.min(Matrix::rowSums(ref)), which(genes %in% c("CD3D", "HBB", "LYZ"))))
  for (j in pick) {
    tr <- lab$trace_gene(current$branch, genes[j], current$target)
    stopifnot(identical(tr$barcode, ids[keep]), all(tr$input == as.numeric(retained[j, ])))
    check(tr$logged, as.numeric(logref[j, ]), paste("UI trace for row", j))
  }
  rm(current, observed, logref)
  invisible(gc())
}
cat("PASS  All matched-setting comparisons completed.\n")
