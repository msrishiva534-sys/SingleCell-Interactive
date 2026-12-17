# Shared setup for the SingleCell Interactive test suite.
#
# testthat sources every helper-*.R file before the test files, so everything
# defined here (the project's R/ functions, `root`, `tol`, `fixture()`,
# `expected()`, `classroom()` and the small classroom shortcuts below) is
# visible inside every test.

suppressPackageStartupMessages(library(Matrix))

# ---------------------------------------------------------------------------
# Locate the project root and load the implementation
# ---------------------------------------------------------------------------

# Walk upward from the test directory until we reach a folder that contains
# app.R, or a folder (without a DESCRIPTION, since this is not a package)
# that contains both R/ and data/. Set PENCIL_LAB_ROOT to override.
find_project_root <- function(start = tryCatch(testthat::test_path("."),
                                               error = function(e) getwd())) {
  from_env <- Sys.getenv("PENCIL_LAB_ROOT", unset = "")
  if (nzchar(from_env)) {
    return(normalizePath(from_env, winslash = "/", mustWork = TRUE))
  }
  dir <- normalizePath(start, winslash = "/", mustWork = FALSE)
  repeat {
    has_app <- file.exists(file.path(dir, "app.R"))
    has_layout <- dir.exists(file.path(dir, "R")) &&
      dir.exists(file.path(dir, "data")) &&
      !file.exists(file.path(dir, "DESCRIPTION"))
    if (has_app || has_layout) {
      return(dir)
    }
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Could not find the SingleCell Interactive project root above '", start,
           "'. Run from the project root or set PENCIL_LAB_ROOT.",
           call. = FALSE)
    }
    dir <- parent
  }
}

root <- find_project_root()

# Source every R/ file in sorted order into this helper environment, so the
# tests see exactly the functions that app.R and check.R see.
helper_env <- environment()
for (r_file in sort(list.files(file.path(root, "R"), pattern = "\\.[Rr]$",
                               full.names = TRUE))) {
  source(r_file, local = helper_env)
}
rm(r_file)

# ---------------------------------------------------------------------------
# Paths, expected tables and the page 34 tolerance
# ---------------------------------------------------------------------------

# Page 34: "allow an absolute error of 0.00000001". Counts and IDs are
# compared exactly (expect_identical / exact integers).
tol <- 1e-8

fixture <- function(name) file.path(root, "tests", "fixtures", name)

expected_path <- function(name) file.path(root, "tests", "expected", name)

expected <- function(name) {
  utils::read.csv(expected_path(name), stringsAsFactors = FALSE)
}

# The classroom is loaded once, lazily, the first time a test asks for it.
.pencil_cache <- new.env(parent = emptyenv())
classroom <- function() {
  if (is.null(.pencil_cache$cls)) {
    .pencil_cache$cls <- classroom_data(file.path(root, "data", "classroom"))
  }
  .pencil_cache$cls
}

# ---------------------------------------------------------------------------
# Classroom vocabulary used throughout the lessons
# ---------------------------------------------------------------------------

# API.md: barcode order (matrix order).
matrix_order <- c("Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Nora", "Tess",
                  "BagX", "Empty")

# Page 6: the known empty bag is set aside, leaving nine candidates.
candidates9 <- setdiff(matrix_order, "Empty")

# Page 20: after review, seven bags remain.
retained7 <- c("Bob", "Joe", "Amy", "Mia", "Lee", "Sam", "Tess")

classroom_gene_ids <- c(sprintf("G%02d", 1:22), sprintf("MT%02d", 1:3))

# Page 33: five MADs for totals, genes and top-k; three MADs for MT.
default_nmads <- c(total = 5, genes = 5, topk = 5, mt = 3)

# Change one cutoff while keeping the others at their defaults, e.g.
# with_nmads(total = 3) for the page 13 "stricter total rule".
with_nmads <- function(...) {
  n <- default_nmads
  v <- c(...)
  n[names(v)] <- v
  n
}

# Mitochondrial flags aligned to the rows of `counts` by feature ID.
mt_flags <- function(counts, features = classroom()$features) {
  as.logical(features$is_mt[match(rownames(counts), features$feature_id)])
}

# The nine candidate columns: every column not labelled known_empty.
candidate_counts <- function(cls = classroom()) {
  labels <- cls$labels
  empty <- labels$barcode[as.logical(labels$known_empty) %in% TRUE]
  cls$counts[, setdiff(colnames(cls$counts), empty), drop = FALSE]
}

# Run QC on the nine candidates with the given settings.
classroom_qc <- function(nmads = default_nmads, mt_pct_min = 8, top_k = 5) {
  counts <- candidate_counts()
  metrics <- qc_metrics(counts, mt_flags(counts), top_k = top_k)
  limits <- qc_limits(metrics, nmads = nmads)
  flags <- qc_flags(metrics, limits, mt_pct_min = mt_pct_min)
  list(counts = counts, metrics = metrics, limits = limits, flags = flags)
}

# The two retained branches from page 20.
obs_branch <- function() make_branch(classroom()$counts, retained7)
amy_branch <- function() make_branch(classroom()$counts, retained7,
                                     amy_example = TRUE)

# A named vector (names = barcodes) from a per-barcode data.frame column.
by_barcode <- function(df, column) stats::setNames(df[[column]], df$barcode)

# The single row of a per-barcode data.frame.
row_of <- function(df, id) {
  r <- df[df$barcode == id, , drop = FALSE]
  if (nrow(r) != 1L) stop("expected exactly one row for barcode ", id)
  r
}

# The single row of qc_limits() output for one metric
# ("total", "genes", "topk" or "mt").
limit_row <- function(limits, metric) {
  r <- limits[limits$metric == metric, , drop = FALSE]
  if (nrow(r) != 1L) stop("expected exactly one limits row for ", metric)
  r
}

# One value of a per-column vector, by barcode, whether or not the
# implementation names the vector.
at <- function(v, id, ids) {
  if (!is.null(names(v))) v[[id]] else v[[match(id, ids)]]
}

# One matrix entry (works for dense and sparse matrices).
entry <- function(x, gene, barcode) as.matrix(x)[gene, barcode]

# One gene across all bags, as a named numeric vector.
gene_row <- function(x, gene) as.matrix(x)[gene, ]

# "Bob,Joe" -> c("Bob", "Joe"); "" or NA -> character(0).
split_members <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  lapply(strsplit(x, ",", fixed = TRUE), trimws)
}

# IDs from a compare_runs() component, whether it is a character vector,
# a named vector, or a data.frame with a barcode column.
ids_of <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.data.frame(x)) {
    if (nrow(x) == 0L || ncol(x) == 0L) return(character(0))
    return(as.character(if ("barcode" %in% names(x)) x$barcode else x[[1]]))
  }
  if (length(x) == 0L) return(character(0))
  if (is.factor(x)) return(as.character(x))
  if (is.character(x)) return(unname(x))
  # A named logical mask, e.g. selected = c(A = FALSE, C = TRUE, ...).
  if (is.logical(x) && !is.null(names(x))) return(names(x)[x %in% TRUE])
  if (!is.null(names(x))) return(names(x))
  as.character(x)
}

# A general dgCMatrix from a plain numeric matrix (dimnames kept). Built from
# triplets so that small square inputs are never turned into triangular or
# symmetric classes.
as_counts <- function(x) {
  x <- as.matrix(x)
  nz <- which(x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(i = nz[, 1], j = nz[, 2], x = as.numeric(x[nz]),
                       dims = dim(x), dimnames = dimnames(x))
}

# A tiny genes-by-barcodes count matrix from named columns, e.g.
# tiny_counts(A = c(2, 1, 0), B = c(0, 3, 1)). Rows are G01, G02, ...
tiny_counts <- function(..., genes = NULL) {
  cols <- list(...)
  m <- do.call(cbind, cols)
  if (is.null(genes)) genes <- sprintf("G%02d", seq_len(nrow(m)))
  dimnames(m) <- list(genes, names(cols))
  as_counts(m)
}

# Background inputs from classroom_data(), accepting either a data.frame as
# stored in data/classroom/*.csv or an already-converted vector / matrix.
as_totals <- function(x) {
  if (is.data.frame(x)) {
    id_col <- intersect(c("droplet", "barcode", "cell"), names(x))[1]
    return(stats::setNames(as.numeric(x$total), as.character(x[[id_col]])))
  }
  x
}
as_gene_matrix <- function(x) {
  if (is.data.frame(x)) {
    m <- as.matrix(x[setdiff(names(x), "feature_id")])
    rownames(m) <- x$feature_id
    storage.mode(m) <- "double"
    return(m)
  }
  as.matrix(x)
}
