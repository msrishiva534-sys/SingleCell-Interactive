# From the app folder run Rscript --vanilla tests/normalization-large-mex.R.
# Synthetic MEX input exercises the production large-file boundary. No downloads.
source("R/import.R")
source("R/qc.R")
source("R/normalize.R")
stopifnot(requireNamespace("Matrix", quietly = TRUE))
verify_large_mex <- function() {
  root <- tempfile("mex-check-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  path <- file.path(root, "matrix.mtx.gz")
  heading <- "%%MatrixMarket matrix coordinate integer general"
  # A thousand full columns, plus three empty columns. Each batch ends halfway
  # through a column in the explicit compact-reader test below.
  ids <- paste0("g", seq_len(1000))
  bc <- paste0("bc", seq_len(1003))
  writeLines(paste(ids, ids, c(rep("Gene Expression", 999), "Antibody Capture"), sep = "\t"),
             file.path(root, "features.tsv"))
  writeLines(bc, file.path(root, "barcodes.tsv"))
  write_fixture <- function(reorder = FALSE) {
    f <- gzfile(path, "wt", compression = 1L)
    on.exit(close(f))
    writeLines(c(heading, "% three empty barcodes and one antibody feature", "1000 1003 1000000"), f)
    row <- seq_len(1000)
    for (j in seq_len(1000)) {
      col <- j + 1L + as.integer(j > 500L)
      values <- (row + col) %% 11L  # Explicit zeros are stored, not detected genes.
      which_row <- if (reorder && j == 2L) rev(row) else row
      writeLines(paste(which_row, col, values[which_row]), f)
    }
  }
  write_fixture()
  measured <- read_counts_mex(root, gene_expression_only = FALSE)
  m <- measured$counts
  active <- setdiff(seq_len(ncol(m)), c(1L, 502L, 1003L))
  stopifnot(methods::validObject(m), inherits(m, "dgCMatrix"), identical(dimnames(m), list(ids, bc)),
            length(m@x) == 1e6, identical(m@i, rep(0:999, 1000)),
            identical(m@p, c(0L, cumsum(as.integer(bc %in% bc[active]) * 1000L))))
  for (j in active) stopifnot(all(m@x[m@p[j] + seq_len(1000)] == (seq_len(1000) + j) %% 11))
  packed <- read_mtx_triplets(path, packed = TRUE, chunk = 100500L)
  stopifnot(is.null(packed$j), identical(packed$i, m@i), identical(packed$x, m@x),
            identical(packed$columns, active), identical(packed$lengths, rep(1000L, 1000L)))
  filtered <- read_counts_mex(root)
  stopifnot(identical(filtered$features$mtx_row, 1:999),
            identical(filtered$counts, m[1:999, , drop = FALSE]))
  qc <- qc_metrics(m, rep(NA, nrow(m)))
  stopifnot(identical(qc$barcode, bc), all(qc$genes == Matrix::colSums(m > 0)),
            all(qc$scorable == (bc %in% bc[active])))
  pos <- Matrix::drop0(m)
  stopifnot(identical(qc, qc_metrics(pos, rep(NA, nrow(pos)))),
            identical(make_branch(pos, bc), pos),
            identical(make_branch(pos, rev(bc)), pos[, rev(bc), drop = FALSE]))
  # Unsorted MEX is legal. Re-read the complete file without discarding earlier rows.
  write_fixture(TRUE)
  fallback <- read_counts_mex(root, gene_expression_only = FALSE)$counts
  stopifnot(identical(fallback, m))

  # The first failing entry follows a batch boundary. Report its original row number.
  batch_for <- function(last) {
    a <- list(list(i = c(1, 2), j = c(2, 2), x = c(3, 1)), last, list(x = numeric()))
    k <- 0L
    function(n) { k <<- k + 1L; a[[k]] }
  }
  rejected <- function(expr, field, fragment) {
    err <- tryCatch({force(expr); NULL}, pencil_import_error = identity)
    stopifnot(inherits(err, "pencil_import_error"), identical(err$field, field),
              grepl(fragment, conditionMessage(err), fixed = TRUE))
  }
  shape <- c(3, 4, 3)
  rejected(read_mtx_ordered(batch_for(list(i = 2, j = 2, x = 4)), shape, 2L),
           "matrix coordinates", "entry 3")
  rejected(read_mtx_ordered(batch_for(list(i = 3.5, j = 2, x = 4)), shape, 2L),
           "matrix coordinates", "entry 3")
  for (bad in c(-1, .25, NaN, Inf, NA_real_))
    rejected(read_mtx_ordered(batch_for(list(i = 3, j = 2, x = bad)), shape, 2L),
             "matrix values", "entry 3")
  rejected(read_mtx_ordered(batch_for(list(x = numeric())), shape, 2L),
           "matrix entries", "declares 3")
  rejected(read_mtx_ordered(batch_for(list(i = 3, j = 2, x = 4)), c(3, 4, 2), 2L),
           "matrix entries", "declares 2")
  for (header in c("3 4 1000000", "3 4 2147483648", "3 4 1000000.5")) {
    file <- gzfile(path, "wt")
    writeLines(c(heading, header, "3 4 1"), file)
    close(file)
    if (header == "3 4 1000000")
      rejected(read_counts_mex(root), "matrix entries", "declares")
    else rejected(read_counts_mex(root), "matrix dimensions", "expected")
  }
  # A symmetric file may store one triangle. Reading it as general silently
  # changes total counts. A real-valued header with integer data remains legal.
  writeLines(c("g1\tg1\tGene Expression", "g2\tg2\tGene Expression"), file.path(root, "features.tsv"))
  writeLines(c("bc1", "bc2"), file.path(root, "barcodes.tsv"))
  header_file <- function(mode) {
    file <- gzfile(path, "wt")
    on.exit(close(file))
    writeLines(c(paste("%%MatrixMarket matrix coordinate", mode),
                 "2 2 3", "1 1 1", "2 1 3", "2 2 4"), file)
  }
  header_file("real general")
  stopifnot(all(Matrix::colSums(read_counts_mex(root)$counts) == c(4, 4)))
  for (mode in c("integer symmetric", "real skew-symmetric", "complex general",
                 "pattern general", "integer general extra")) {
    header_file(mode)
    rejected(read_counts_mex(root), "matrix header", "general")
  }
  rejected(read_mtx_ordered(batch_for(list(i = 3, j = 2, x = 4)), c(3, 4, 2), 2L),
           "matrix entries", "at least 3")
  message("PASS large compressed MEX, empty barcodes, chunk boundaries, reordered rows, RNA subset and QC")
}
verify_large_mex()
