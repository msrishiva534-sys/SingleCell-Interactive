# Automated annotation backends. These functions run in a separate R process
# started by R/jobs.R. Each returns the raw package output plus the exact
# inputs, versions and gene overlap. Failures stop with a reason. There is no
# fallback to another method.

pl_ann_versions <- function(pkgs) vapply(pkgs, pl_pkg_version, character(1))

# Read a trusted local reference from plain text, never from serialized objects.
# expression: genes in rows, samples in columns, log-expression values, first column = gene symbol.
# labels: two columns, sample and label.
pl_read_local_reference <- function(expression_path, labels_path) {
  e <- utils::read.delim(expression_path, check.names = FALSE, stringsAsFactors = FALSE)
  if (ncol(e) < 3) stop("The reference expression table needs a gene column and at least two samples.")
  genes <- e[[1]]
  if (anyDuplicated(genes) || anyNA(genes)) stop("Reference gene symbols must be unique and present.")
  x <- as.matrix(e[, -1, drop = FALSE])
  if (!is.numeric(x) || any(!is.finite(x))) stop("Reference values must be finite numbers.")
  rownames(x) <- genes
  l <- utils::read.delim(labels_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(l) < 2) stop("The label table needs sample and label columns.")
  names(l)[1:2] <- c("sample", "label")
  if (anyDuplicated(l$sample)) stop("Duplicate sample IDs in the label table.")
  if (!setequal(l$sample, colnames(x))) stop("Label samples and expression columns differ.")
  list(logcounts = x, labels = l$label[match(colnames(x), l$sample)],
       sha256 = c(expression = pl_sha256(expression_path), labels = pl_sha256(labels_path)))
}

pl_load_reference <- function(ref_id, path = NULL, local = NULL) {
  r <- pl_references()[[ref_id]]
  if (identical(r$loader, "local")) return(pl_read_local_reference(local$expression, local$labels))
  se <- readRDS(path)
  if (!inherits(se, "SummarizedExperiment")) stop("The cached reference is not a SummarizedExperiment. Rerun tools/setup_annotation.R.")
  list(logcounts = SummarizedExperiment::assay(se, "logcounts"), labels = se[[r$column]],
       sha256 = c(cache = pl_sha256(path)))
}

# SingleR on counts restricted to the frozen cells. The test layer is computed
# here from counts, independent of the PCA gene mask and of the Explore target.
pl_run_singler <- function(counts, cells, ref_id, ref_path = NULL, local = NULL, fine_tune = TRUE) {
  for (p in c("SingleR", "scuttle", "SingleCellExperiment", "SummarizedExperiment"))
    if (!requireNamespace(p, quietly = TRUE)) stop("SingleR needs the R package ", p, ". Run tools/setup_annotation.R.")
  stopifnot(identical(colnames(counts), cells))
  ref <- pl_load_reference(ref_id, ref_path, local)
  common <- intersect(rownames(counts), rownames(ref$logcounts))
  if (!length(common)) stop("No measured gene symbol matches this reference. Check species and gene IDs.")
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts))
  sce <- suppressWarnings(scuttle::logNormCounts(sce))
  started <- Sys.time()
  pred <- SingleR::SingleR(sce, ref$logcounts, labels = ref$labels, assay.type.test = "logcounts",
                           fine.tune = fine_tune, prune = TRUE)
  sc <- as.matrix(pred$scores)
  rownames(sc) <- cells
  first <- colnames(sc)[max.col(sc, ties.method = "first")]
  ord <- t(apply(sc, 1, order, decreasing = TRUE))
  top <- function(r) colnames(sc)[ord[, r]]
  topv <- function(r) sc[cbind(seq_len(nrow(sc)), ord[, r])]
  raw <- data.frame(barcode = cells, label = pred$labels, pruned = pred$pruned.labels, first = first,
                    delta_next = pred$delta.next, best = topv(1), second_label = top(2), second = topv(2),
                    third_label = top(3), third = topv(3), stringsAsFactors = FALSE)
  de <- S4Vectors::metadata(pred)$de.genes
  list(method = "singler", ref = ref_id, raw = raw, scores = sc, labels = sort(unique(ref$labels)),
       ref_genes = rownames(ref$logcounts), matched = length(common), measured = nrow(counts),
       model_genes = nrow(ref$logcounts), de_genes = length(unique(unlist(de))), sha256 = ref$sha256,
       settings = list(fine_tune = fine_tune, prune = TRUE, de.method = "classic", quantile = 0.8,
                       test_layer = "scuttle::logNormCounts (library-size factors, log2(x + 1))"),
       call = sprintf("SingleR::SingleR(test = logNormCounts(counts), ref = %s logcounts, labels = %s, fine.tune = %s, prune = TRUE)",
                      pl_references()[[ref_id]]$label, pl_or(pl_references()[[ref_id]]$column, "label"), fine_tune),
       versions = pl_ann_versions(c("SingleR", "scuttle", "celldex", "SingleCellExperiment")),
       seconds = as.numeric(difftime(Sys.time(), started, units = "secs")))
}

# CellTypist in its own Python. Counts are written unchanged; CellTypist's own
# all-gene log1p at 10,000 and model scaling run inside the Python script.
pl_run_celltypist <- function(counts, cells, ref_id, python, model_path, project, majority_voting = FALSE,
                              over_clustering = NULL) {
  r <- pl_references()[[ref_id]]
  stopifnot(identical(colnames(counts), cells))
  if (!file.exists(model_path)) stop("Model file not found: ", model_path)
  if (!identical(pl_sha256(model_path), r$sha256)) stop("The model checksum does not match the verified release. Not loading.")
  dir <- tempfile("pencil-celltypist-")
  dir.create(dir, mode = "0700")
  on.exit(unlink(dir, recursive = TRUE))
  Matrix::writeMM(Matrix::t(counts), file.path(dir, "counts.mtx"))
  writeLines(rownames(counts), file.path(dir, "genes.txt"), useBytes = TRUE)
  writeLines(cells, file.path(dir, "cells.txt"), useBytes = TRUE)
  if (majority_voting && is.null(over_clustering)) stop("Majority voting needs an explicit over-clustering. Run Leiden first.")
  jsonlite::write_json(list(model_path = normalizePath(model_path), sha256 = r$sha256, majority_voting = majority_voting,
                            over_clustering = if (majority_voting) unname(over_clustering[cells]), min_prop = 0),
                       file.path(dir, "job.json"), auto_unbox = TRUE, digits = NA)
  started <- Sys.time()
  out <- suppressWarnings(system2(python, c("-I", "-B", shQuote(file.path(project, "tools", "celltypist_run.py")), shQuote(dir)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop("CellTypist stopped: ", paste(utils::tail(out, 4), collapse = " "))
  info <- jsonlite::read_json(file.path(dir, "info.json"))
  pred <- utils::read.csv(file.path(dir, "predictions.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  dec <- as.matrix(utils::read.csv(file.path(dir, "decision.csv"), row.names = 1, check.names = FALSE))
  prob <- as.matrix(utils::read.csv(file.path(dir, "probability.csv"), row.names = 1, check.names = FALSE))
  if (!identical(pred[[1]], cells) || !identical(rownames(dec), cells)) stop("CellTypist returned cells in a different order. Results discarded.")
  ord <- t(apply(dec, 1, order, decreasing = TRUE))
  top <- function(k) colnames(dec)[ord[, k]]
  topv <- function(m, k) m[cbind(seq_len(nrow(m)), ord[, k])]
  raw <- data.frame(barcode = cells, label = pred$predicted_labels, best = topv(dec, 1), probability = topv(prob, 1),
                    second_label = top(2), second = topv(dec, 2), third_label = top(3), third = topv(dec, 3),
                    stringsAsFactors = FALSE)
  if (majority_voting) {
    raw$majority <- pred$majority_voting
    raw$over_cluster <- pred$over_clustering
  }
  model_genes <- readLines(file.path(dir, "model_genes.txt"), warn = FALSE)
  list(method = "celltypist", ref = ref_id, raw = raw, scores = dec, probability = prob, labels = unlist(info$labels),
       ref_genes = model_genes, matched = info$matched_genes, measured = info$measured_genes, model_genes = info$model_genes,
       sha256 = c(model = info$model_sha256),
       settings = list(majority_voting = majority_voting, mode = "best match", input = "log1p(counts / total × 10,000) over all measured genes",
                       over_clustering = if (majority_voting) "Leiden partition carried forward from the Clusters tab" else NULL, min_prop = 0),
       call = sprintf("celltypist.annotate(adata_log1p_10k, model = '%s', majority_voting = %s, mode = 'best match')", r$file,
                      if (majority_voting) "True, over_clustering = Leiden" else "False"),
       versions = c(celltypist = info$celltypist, scanpy = info$scanpy, numpy = info$numpy, anndata = info$anndata, python = info$python),
       seconds = as.numeric(difftime(Sys.time(), started, units = "secs")))
}

# A suggested, user-editable map from raw labels to a shared coarse vocabulary.
PL_COARSE <- c("T cell", "NK / ILC", "B cell", "Plasma cell", "Monocyte / macrophage", "Dendritic cell",
               "Platelet", "Erythroid", "Progenitor", "Granulocyte")
pl_suggest_coarse <- function(labels) {
  rules <- list(
    c("plasmacytoid|\\bpdc\\b|dendritic|\\bdc[0-9]?\\b|\\bdc_|^dc$|langerhans", "Dendritic cell"),
    c("plasma", "Plasma cell"),
    c("platelet|megakaryocyte", "Platelet"),
    c("erythro|^hb", "Erythroid"),
    c("\\bnk\\b|nk[ _]cell|natural killer|\\bilc", "NK / ILC"),
    c("\\bb[ _-]?cell|\\bb cells|^b$|pre-b|pro-b|plasmablast", "B cell"),
    c("monocyte|macrophage|kupffer|microglia", "Monocyte / macrophage"),
    c("neutrophil|basophil|eosinophil|mast|granulocyte|myelocyte", "Granulocyte"),
    c("hsc|progenitor|\\bcmp\\b|\\bgmp\\b|\\bmep\\b|stem", "Progenitor"),
    c("\\bt[ _-]?cell|t cells|mait|treg|t regulatory|\\bth[0-9]|th17|tfh|helper|cytotoxic|\\bgd\\b|gamma-delta|vd2|tcm|tem|trm|cd4|cd8|t_cell", "T cell"))
  vapply(labels, function(l) {
    for (r in rules) if (grepl(r[1], l, ignore.case = TRUE, perl = TRUE)) return(r[2])
    NA_character_
  }, character(1))
}
