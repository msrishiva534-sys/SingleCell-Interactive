# Import: turn files into a validated genes x barcodes sparse matrix.
#
# Biological question: "Which molecules did each droplet capture?"
# A UMI matrix already summarizes the reads (PDF p.3). We never deduplicate
# it again; we only check that the file is internally consistent and that the
# values look like raw counts. Raw values are never modified after import.

import_error <- function(field, problem, example = NULL) {
  msg <- sprintf("[%s] %s", field, problem)
  if (!is.null(example)) msg <- paste0(msg, " Example: ", example)
  stop(structure(class = c("pencil_import_error", "error", "condition"),
                 list(message = msg, call = NULL, field = field)))
}

# Read a possibly gzipped text file as lines, rejecting corrupt compression.
read_lines_checked <- function(path, field) {
  con <- open_checked(path, field)
  on.exit(close(con))
  lines <- tryCatch(
    withCallingHandlers(readLines(con, warn = FALSE),
                        warning = function(w) stop(conditionMessage(w))),
    error = function(e) import_error(field, sprintf("could not read '%s': %s",
                                                    basename(path), conditionMessage(e))))
  lines
}

open_checked <- function(path, field) {
  if (grepl("\\.gz$", path)) {
    magic <- readBin(path, "raw", n = 2)
    if (length(magic) < 2 || magic[1] != as.raw(0x1f) || magic[2] != as.raw(0x8b)) {
      import_error(field, sprintf("'%s' is not valid gzip data.", basename(path)),
                   "re-download or re-export the file; it may be truncated.")
    }
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }
}

# Use the compact path for large files in column-major order, as in 10x MEX.
read_mtx_triplets <- function(path, packed = FALSE, chunk = 250000L) {
  con <- open_checked(path, "matrix")
  on.exit(close(con))
  fail <- function(e) import_error("matrix", sprintf("could not read '%s': %s", basename(path), conditionMessage(e)))
  as_error <- function(w) stop(conditionMessage(w))
  header <- tryCatch(withCallingHandlers(readLines(con, n = 1, warn = FALSE), warning = as_error), error = fail)
  if (!length(header) || !grepl("^%%MatrixMarket\\s+matrix\\s+coordinate\\s+(integer|real)\\s+general\\s*$", header, ignore.case = TRUE)) {
    import_error("matrix header", "export a general MatrixMarket coordinate file with whole counts (integer or real header). A symmetric file may store only half the entries.",
                 "%%MatrixMarket matrix coordinate integer general")
  }
  repeat {
    line <- tryCatch(withCallingHandlers(readLines(con, n = 1, warn = FALSE), warning = as_error), error = fail)
    if (!length(line)) import_error("matrix dimensions", "file ends before the 'rows cols entries' line.")
    if (!grepl("^%", line) && nzchar(trimws(line))) break
  }
  dims <- suppressWarnings(as.numeric(strsplit(trimws(line), "\\s+")[[1]]))
  if (length(dims) != 3L || any(!is.finite(dims)) || any(dims != floor(dims)) ||
      any(dims[1:2] < 1) || dims[3] < 0 || any(dims > .Machine$integer.max) ||
      dims[2] == .Machine$integer.max)
    import_error("matrix dimensions", "expected positive whole dimensions and a nonnegative entry count within the sparse matrix limit.", line)
  batch <- function(n) tryCatch(
    withCallingHandlers(
      scan(con, what = list(i = 0, j = 0, x = 0), nmax = n, quiet = TRUE, multi.line = FALSE,
           na.strings = c("NA", "")),
      warning = as_error),
    error = function(e) import_error("matrix entries",
                                     sprintf("could not parse 'row col value' entries: %s", conditionMessage(e))))
  if (packed && dims[3] >= 1e6) {
    result <- read_mtx_ordered(batch, dims, chunk)
    if (!is.null(result)) return(result)
    # A legal but unordered file takes the general path, from the original header.
    return(read_mtx_triplets(path))
  }
  c(list(dims = dims), batch(0L))
}

check_mtx_size <- function(seen, dims, lower_bound = FALSE) {
  if (seen != dims[3]) {
    import_error("matrix entries", sprintf("header declares %s entries but the file has %s%s.",
                                           format(dims[3], big.mark = ","), if (lower_bound) "at least " else "",
                                           format(seen, big.mark = ",")))
  }
}

check_mtx_block <- function(mtx, dims, previous = 0) {
  i <- mtx$i
  j <- mtx$j
  x <- mtx$x
  entry <- function(k) sprintf("entry %d is '%s %s %s'.", previous + k, format(i[k]), format(j[k]), format(x[k]))
  if (anyNA(i) || anyNA(j)) import_error("matrix coordinates", "non-numeric coordinate.", entry(which(is.na(i) | is.na(j))[1]))
  oob <- which(i < 1 | i > dims[1] | j < 1 | j > dims[2] | i != round(i) | j != round(j))
  if (length(oob)) {
    import_error("matrix coordinates", sprintf("coordinate outside the declared %d x %d matrix.", dims[1], dims[2]),
                 entry(oob[1]))
  }
  check_raw_values(x, previous = previous)
  invisible(NULL)
}

# Store each barcode's first position, even if a column spans multiple batches.
# Strict lexicographic order proves uniqueness without a matrix-wide hash table.
# Build slots from verified entries, never allocating from an unchecked header.
read_mtx_ordered <- function(batch, dims, chunk) {
  indices <- values <- columns <- starts <- list()
  seen <- last_i <- last_j <- 0
  repeat {
    part <- batch(chunk)
    n <- length(part$x)
    if (!n) break
    if (seen + n > dims[3]) check_mtx_size(seen + n, dims, lower_bound = TRUE)
    check_mtx_block(part, dims, seen)
    i <- as.integer(part$i)
    j <- as.integer(part$j)
    if (j[1] < last_j || is.unsorted(j)) return(NULL)
    change <- c(j[1] != last_j, diff(j) != 0L)
    rows <- c(i[1] - last_i, diff(i))
    repeated <- which(!change & rows == 0L)
    if (length(repeated)) {
      pos <- repeated[1]
      import_error("matrix coordinates", "repeated (row, col) coordinate; each square may appear only once.",
                   sprintf("entry %d is '%d %d %s'.", seen + pos, i[pos], j[pos], format(part$x[pos])))
    }
    if (any(!change & rows < 0L)) return(NULL)
    last_i <- i[n]
    last_j <- j[n]
    k <- length(indices) + 1L
    indices[[k]] <- i - 1L
    values[[k]] <- part$x
    columns[[k]] <- j[change]
    starts[[k]] <- seen + which(change)
    seen <- seen + n
  }
  check_mtx_size(seen, dims)
  x <- unlist(values, use.names = FALSE)
  rm(values)
  list(dims = dims, x = x, i = unlist(indices, use.names = FALSE),
       columns = unlist(columns, use.names = FALSE),
       lengths = as.integer(diff(c(unlist(starts, use.names = FALSE), seen + 1))))
}

find_file <- function(dir, candidates) {
  for (f in candidates) {
    p <- file.path(dir, f)
    if (file.exists(p)) return(p)
  }
  NULL
}

check_unique <- function(ids, field) {
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) import_error(field,"Every ID must be present and nonempty.")
  d <- ids[duplicated(ids)]
  if (length(d)) {
    import_error(field, sprintf("%d repeated ID(s); every %s must be unique.",
                                length(unique(d)), field),
                 sprintf("'%s' appears more than once.", d[1]))
  }
}

check_raw_values <- function(x, field = "matrix values", previous = 0) {
  bad <- which(!is.finite(x))
  if (length(bad)) import_error(field, "non-finite value (NaN/Inf/NA) found; raw UMI counts must be finite.",
                                sprintf("entry %d is %s.", previous + bad[1], format(x[bad[1]])))
  bad <- which(x < 0)
  if (length(bad)) import_error(field, "negative value found; raw UMI counts cannot be negative.",
                                sprintf("entry %d is %s.", previous + bad[1], format(x[bad[1]])))
  bad <- which(x != round(x))
  if (length(bad)) import_error(field, "fractional value found; raw UMI counts are whole numbers. Was this matrix already normalized or corrected?",
                                sprintf("entry %d is %s.", previous + bad[1], format(x[bad[1]])))
}

# 10x Matrix Market folder (v3: features.tsv.gz; v2: genes.tsv).
read_counts_mex <- function(dir, mt_ids = NULL, gene_expression_only = TRUE) {
  mtx_path <- find_file(dir, c("matrix.mtx.gz", "matrix.mtx"))
  if (is.null(mtx_path)) import_error("matrix", "no matrix.mtx(.gz) found in folder.", dir)
  feat_path <- find_file(dir, c("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
  bc_path <- find_file(dir, c("barcodes.tsv.gz", "barcodes.tsv"))
  if (is.null(feat_path) || is.null(bc_path)) {
    missing <- c(if (is.null(feat_path)) "features.tsv.gz", if (is.null(bc_path)) "barcodes.tsv.gz")
    import_error("features/barcodes",
                 sprintf("missing %s. Without row and column labels the matrix cannot be interpreted biologically (generated-ID preview is not part of this release).",
                         paste(missing, collapse = " and ")),
                 "a 10x folder holds matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz.")
  }

  mtx <- read_mtx_triplets(mtx_path, packed = TRUE)
  dims <- mtx$dims
  if (is.null(mtx$columns)) {
    check_mtx_size(length(mtx$x), dims)
    check_mtx_block(mtx, dims)
    dup <- anyDuplicated(mtx$i + (mtx$j - 1) * dims[1])
    if (dup) {
      import_error("matrix coordinates", "repeated (row, col) coordinate; each square may appear only once.",
                   sprintf("entry %d is '%s %s %s'.", dup, format(mtx$i[dup]), format(mtx$j[dup]), format(mtx$x[dup])))
    }
  }

  flines <- read_lines_checked(feat_path, "features")
  flines <- flines[nzchar(flines)]
  ftab <- do.call(rbind, lapply(strsplit(flines, "\t"), function(r) r[1:3]))
  if (length(flines) != dims[1]) {
    import_error("features", sprintf("matrix header declares %d rows but the features file has %d lines.",
                                     dims[1], length(flines)))
  }
  features <- data.frame(feature_id = ftab[, 1],
                         name = ifelse(is.na(ftab[, 2]), ftab[, 1], ftab[, 2]),
                         type = ifelse(is.na(ftab[, 3]), "Gene Expression", ftab[, 3]),
                         stringsAsFactors = FALSE)
  check_unique(features$feature_id, "feature ID")
  features$mtx_row <- seq_len(nrow(features))  # row number in the original file, for backtracking

  barcodes <- read_lines_checked(bc_path, "barcodes")
  barcodes <- barcodes[nzchar(barcodes)]
  if (length(barcodes) != dims[2]) {
    import_error("barcodes", sprintf("matrix header declares %d columns but the barcodes file has %d lines.",
                                     dims[2], length(barcodes)))
  }
  check_unique(barcodes, "barcode")

  labels <- list(features$feature_id, barcodes)
  if (!is.null(mtx$columns)) {
    # Allocate column pointers only after checking both ID files against the header.
    if (!requireNamespace("Matrix", quietly = TRUE)) stop("Install the Matrix package to read sparse counts.")
    p <- integer(dims[2] + 1)
    p[mtx$columns + 1L] <- mtx$lengths
    counts <- methods::new("dgCMatrix", Dim = as.integer(dims[1:2]), Dimnames = labels,
                           i = mtx$i, p = cumsum(p), x = mtx$x)
    methods::validObject(counts)
  } else {
    counts <- Matrix::sparseMatrix(i = mtx$i, j = mtx$j, x = mtx$x,
                                   dims = dims[1:2], dimnames = labels)
    counts <- methods::as(counts, "CsparseMatrix")
  }
  rm(mtx)
  if (gene_expression_only && any(features$type != "Gene Expression")) {
    keep <- features$type == "Gene Expression"
    counts <- counts[keep, , drop = FALSE]
    features <- features[keep, , drop = FALSE]
  }
  # An absent mapping means "unavailable", never "0% MT" (PDF p.28).
  features$is_mt <- if (is.null(mt_ids)) NA else features$feature_id %in% mt_ids
  rownames(features) <- NULL
  list(counts = counts, features = features, barcodes = barcodes)
}

read_counts_csv <- function(path, features_path = NULL) {
  df <- tryCatch(utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
                 error = function(e) import_error("csv", conditionMessage(e)))
  ids <- as.character(df[[1]])
  check_unique(ids, "feature ID")
  check_unique(names(df)[-1], "barcode")
  m <- as.matrix(df[, -1, drop = FALSE])
  storage.mode(m) <- "double"
  check_raw_values(as.vector(m))
  dimnames(m) <- list(ids, names(df)[-1])
  counts <- methods::as(Matrix::Matrix(m, sparse = TRUE), "CsparseMatrix")
  features <- if (!is.null(features_path)) {
    f <- utils::read.csv(features_path, stringsAsFactors = FALSE)
    f <- f[match(ids, f$feature_id), , drop = FALSE]
    f$is_mt <- as.logical(f$is_mt)
    f
  } else {
    data.frame(feature_id = ids, name = ids, type = "Gene Expression", is_mt = NA,
               stringsAsFactors = FALSE)
  }
  features$mtx_row <- seq_along(ids)
  rownames(features) <- NULL
  list(counts = counts, features = features, barcodes = colnames(counts))
}

classroom_data <- function(dir = "data/classroom") {
  rd <- function(f) utils::read.csv(file.path(dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  x <- read_counts_csv(file.path(dir, "counts.csv"), file.path(dir, "features.csv"))
  labels <- rd("labels.csv")
  for (k in c("known_empty", "known_doublet", "known_simulated_loss")) labels[[k]] <- as.logical(labels[[k]])
  bg_tot <- rd("background_practice.csv")
  c(x, list(labels = labels,
            bg_practice_totals = stats::setNames(bg_tot$total, bg_tot$droplet),
            bg_practice_genes = rd("background_practice_genes.csv"),
            bg_classroom = rd("background_classroom.csv"),
            class_a = rd("class_a.csv")))
}

# Dense, tab-separated gene-by-barcode counts. Keep only one chunk of dense
# rows at a time. CancerSCEM omits the corner field above the gene column.
read_counts_tsv <- function(path, chunk_size = 128L) {
  con <- open_checked(path, "TSV")
  on.exit(close(con))
  get_lines <- function(n) tryCatch(
    withCallingHandlers(readLines(con, n = n, warn = FALSE),
                        warning = function(w) stop(conditionMessage(w))),
    error = function(e) import_error("TSV", conditionMessage(e)))
  fields <- function(lines) {
    # A sentinel preserves trailing empty fields for validation.
    strsplit(paste0(lines, "\t#"), "\t", fixed = TRUE)
  }
  header <- get_lines(1L)
  if (!length(header)) import_error("TSV", "The file is empty.")
  h <- fields(sub("^\ufeff", "", header))[[1]]
  h <- h[-length(h)]
  lines <- get_lines(chunk_size)
  if (!length(lines)) import_error("TSV", "A header and at least one gene are required.")
  nc <- length(fields(lines[1])[[1]]) - 2L
  if (nc < 1L || !length(h) || !(length(h) %in% c(nc, nc + 1L)))
    import_error("TSV header", "Expected barcode names on the first line and a gene ID before each row of counts.")
  bc <- if (length(h) == nc + 1L) h[-1] else h
  if (any(!nzchar(trimws(bc))) || any(grepl(",", bc, fixed = TRUE)))
    import_error("barcode", "Use nonempty barcode names without commas.")
  check_unique(bc, "barcode")
  offset <- 0L
  parts <- list()
  while (length(lines)) {
    split <- fields(lines)
    bad <- which(lengths(split) != nc + 2L)
    if (length(bad)) import_error("TSV", sprintf("Line %d needs a gene ID and %d counts.", offset + bad[1] + 1L, nc))
    block <- matrix(unlist(split, use.names = FALSE), nrow = nc + 2L)
    ids <- block[1, ]
    if (any(!nzchar(trimws(ids)))) import_error("feature ID", "A gene name is empty.")
    vals <- suppressWarnings(as.numeric(block[seq_len(nc) + 1L, , drop = FALSE]))
    check_raw_values(vals, sprintf("TSV values, lines %d to %d", offset + 2L, offset + length(lines) + 1L))
    nz <- which(vals != 0)
    parts[[length(parts) + 1L]] <- list(ids = ids, i = offset + (nz - 1L) %/% nc + 1L,
                                       j = (nz - 1L) %% nc + 1L, x = vals[nz])
    offset <- offset + length(lines)
    lines <- get_lines(chunk_size)
  }
  collect <- function(k) unlist(lapply(parts, `[[`, k), use.names = FALSE)
  ids <- collect("ids")
  check_unique(ids, "feature ID")
  counts <- Matrix::sparseMatrix(i = collect("i"), j = collect("j"), x = collect("x"),
                                 dims = c(length(ids), nc), dimnames = list(ids, bc))
  features <- data.frame(feature_id = ids, name = ids, type = "Gene Expression",
                         mtx_row = seq_along(ids), is_mt = NA, stringsAsFactors = FALSE)
  list(counts = counts, features = features, barcodes = bc, format = "tsv")
}
