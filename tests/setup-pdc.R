# From the project root, run Rscript --vanilla tests/setup-pdc.R "$PENCIL_RUNTIME".
# Require the measured, hashed GEO deposit. This test never downloads or installs a file.
for (file in list.files("R", "[.]R$", full.names = TRUE)) source(file)
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
root <- if (length(args)) args[1] else pl_setup_root()
archive <- pl_demo_status("pdc101", root)
stopifnot(archive$ok, pl_memory_limit() == 512)
stopifnot(digest::digest(file = archive$path, algo = "sha256") ==
  "7262a00ed4ef8fe06b2bf8f52fc15d4a6cd163877e15e787929c23ca6eee9aaa")

# Independent Python/NumPy reference: read every TSV line, preserve accession and gene separately,
# split columns by the barcode suffix, then stable-sort nonzero triplets by source column.
# Hash each sequence in order. Text has LF separators and no final LF. Integers are little-endian.
text_hash <- function(x) digest::digest(paste(x, collapse = "\n"), algo = "sha256", serialize = FALSE)
int_hash <- function(x) digest::digest(writeBin(as.integer(x), raw(), size = 4L, endian = "little"),
                                       algo = "sha256", serialize = FALSE)
expected <- list(
  "0" = list(fields = 3:3929, nnz = 5026896L, total = 18920704L, retained = 3534L,
    kept_sum = 16568356L, cd4_field = 4L, cd4 = 1L,
    i = "cd171e06015fc7ed17fe0f037b7f734a3d0255e87fd3b3b93ced61fd181ce622",
    p = "6fd00c141d8d4e9b654eded0deb1155085453279d1a075840503158eb6829fea",
    x = "edc5a770647fbec4efbf82c2942bfcb88a102db3bee87ed264a54c873b3fefef"),
  "1" = list(fields = 3930:10489, nnz = 6816837L, total = 23338433L, retained = 6045L,
    kept_sum = 20339691L, cd4_field = 3954L, cd4 = 2L,
    i = "135da675804f8b329ca6ef622bbbf8e870f4b19f79cfea7b38b70e69761d42fe",
    p = "cb45e5a369f15684f60006a1f9c55c8873ef4b18a3e1d7207dae9f7eec68cb22",
    x = "cf399f2b6fc8de110793dc1d81b569a8567cddde8b03cbed390c579bb3d1788d"))
# Check the original header directly. Six barcode sequences recur and require their batch suffix.
con <- gzfile(archive$path, "rt")
header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]]
close(con)
stopifnot(identical(header[1:2], c("accession", "gene")), length(header) == 10489L,
          sum(duplicated(substr(header[-(1:2)], 1L, 16L))) == 6L)
cat("PASS pinned GSE229791 file, two metadata fields and six repeated sequences\n")

# Fail each batch independently so that a broken first selection cannot hide a broken second one.
failures <- character()
check <- function(name, expr) {
  tryCatch({ force(expr); cat("PASS", name, "\n") }, error = function(e) {
    failures <<- c(failures, name)
    cat("FAIL", name, conditionMessage(e), "\n")
  })
}
check("one installed archive offers two separate choices and no pooled option", {
  choices <- unname(pl_demo_choices(root))
  stopifnot(all(c("pdc101_0", "pdc101_1") %in% choices), !"pdc101" %in% choices)
  for (id in c("pdc101", "pdc101_2", "pdc101_")) {
    stopifnot(inherits(try(pl_demo_data(id, root), silent = TRUE), "try-error"))
  }
})

# Scope all large matrices to one batch at a time. Labels from the sort must never enter the model.
check_batch <- function(batch) {
  ref <- expected[[batch]]
  id <- paste0("pdc101_", batch)
  d <- pl_demo_data(id, root)
  x <- d$counts
  barcodes <- sub("[.].*$", "", header[ref$fields])
  stopifnot(identical(d$batch, batch), identical(d$format, "pdc101"), identical(d$example_id, id),
            is.null(d$labels), is.null(d$truth), !anyDuplicated(barcodes), all(endsWith(barcodes, paste0("-", batch))),
            identical(d$barcodes, barcodes), identical(colnames(x), barcodes),
            identical(d$pdc_columns, setNames(ref$fields, barcodes)), identical(pl_identity(d), d$identity))
  f <- d$features
  # Repeated display symbols must not merge distinct versioned accessions.
  stopifnot(identical(f$feature_id, rownames(x)), !anyDuplicated(f$feature_id),
            text_hash(f$feature_id) == "8b8b874f51f19b873e01af96649a34e3bd474536a14638d6ef62626e7a9ada9f",
            text_hash(f$name) == "dd8ce0bd68b6aec5230aedcf362aa13b1703f284773f09427d1d4fb202d2a6be",
            all(f$type == "Gene Expression"), length(unique(f$name)) == 58828L,
            identical(f$mtx_row, seq_len(60725L)), identical(f$is_mt, startsWith(f$name, "MT-")), sum(f$is_mt) == 37L)
  # Compare every sparse index, column boundary and count, including the placement of implicit zeros.
  stopifnot(inherits(x, "dgCMatrix"), methods::validObject(x), identical(dim(x), c(60725L, length(barcodes))),
            length(x@x) == ref$nnz, all(x@x > 0), all(x@x == floor(x@x)), sum(x) == ref$total,
            int_hash(x@i) == ref$i, int_hash(x@p) == ref$p, int_hash(x@x) == ref$x)
  # Trace one CD4 count in each batch to the original file, including both leading metadata columns.
  j <- match(ref$cd4_field, d$pdc_columns)
  stopifnot(f$name[30321L] == "CD4", x[30321L, j] == ref$cd4, x[30321L, 1L] == 0)
  cat(id, ncol(x), "barcodes,", sum(x), "UMIs. CD4 line 30322, field", ref$cd4_field, "=", ref$cd4, "\n")

  # Reproduce the public validation cohort using ordinary Explore defaults, with no memory override.
  d$labels <- blank_labels(barcodes)
  qc <- run_pipeline(d, list(top_k = 20L, target_fixed = 10000))
  stopifnot(length(qc$retained) == ref$retained, sum(qc$branch) == ref$kept_sum,
            all(qc$limits$n_ref == length(barcodes)), all(qc$review$keep == !qc$flags$flagged))
  # Exercise actual screen text for the selected batch, including an implicit zero and a measured count.
  context <- as.character(pl_pdc_context(d, qc))
  stopifnot(grepl(paste("PDC101 batch", batch), context, fixed = TRUE),
            grepl(paste(fmt(ref$retained), "of", fmt(ncol(x)), "supplied cells retained"), context, fixed = TRUE),
            grepl(if (batch == "0") "2453.49" else "1938.57", context, fixed = TRUE))
  for (column in c(1L, j)) {
    trace <- as.character(backtrace_html(qc, f$feature_id[30321L], barcodes[column]))
    expected_field <- sprintf("TSV line 30322, field %d contains %d", ref$fields[column], x[30321L, column])
    stopifnot(grepl(expected_field, trace, fixed = TRUE), !grepl("matrix.mtx", trace, fixed = TRUE))
  }
  settings <- list(n = 2000L, npc = 30L, scale = TRUE, seed = 42L)
  state <- pl_snapshot(qc, d$identity, settings, pl_versions())
  fit <- pl_compute(pl_payload(state))
  if (is.null(fit$fit)) stop(fit$fit_error)
  plan <- pl_pca_plan(fit$expr, fit$fit$genes, settings$npc)
  stopifnot(pl_memory_limit() == 512, plan$allowed, plan$peak_mib <= 512,
            identical(rownames(fit$fit$scores), qc$retained), ncol(fit$fit$scores) == 30L,
            all(is.finite(fit$fit$scores)))
  cat(id, ref$retained, "retained. Estimated PCA workspace", round(plan$peak_mib, 1), "MiB. Limit 512 MiB.\n")
}
for (batch in names(expected)) {
  check(paste("RNA counts, QC and PCA for PDC101 batch", batch), check_batch(batch))
  invisible(gc())
}
if (length(failures)) stop(length(failures), " PDC101 checks failed.")
