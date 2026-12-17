# Read only the byte-for-byte verified PDC101 deposit from pl_demo_data().
# Its 60,725 x 10,487 panel is a dense ASCII TSV, mostly zeros. Keep just one
# batch's positive entries in memory and preserve the original order on both axes.
pl_demo_pdc <- function(path, batch) {
  if (!is.character(batch) || length(batch) != 1L || !batch %in% c("0", "1"))
    stop("Choose PDC101 batch 0 or batch 1.")
  con <- gzfile(path, "rb")                              # Binary mode preserves exact byte positions.
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
  stopifnot(length(header) == 10489L, identical(header[1:2], c("accession", "gene")))
  # Discard sorting labels and hash tags. Six barcode sequences recur across batches.
  keys <- sub("[.]HTO.*", "", header[-(1:2)])
  check_unique(keys, "barcode")
  wanted <- which(endsWith(keys, paste0("-", batch)))
  ids <- keys[wanted]
  stopifnot(length(ids) == if (batch == "0") 3927L else 6560L)
  lookup <- integer(length(keys))                       # Zero means that the cell belongs to the other batch.
  lookup[wanted] <- seq_along(ids)                      # Map an original cell number to its local column.

  # Capacities come from the independent conversion in tests/acceptance/validation/pdc101.py.
  ng <- 60725L
  nnz <- if (batch == "0") 5026896L else 6816837L
  gene <- name <- character(ng)
  pointer <- integer(ng + 1L)                           # Cumulative number of entries through each gene.
  cells <- integer(nnz)                                 # Zero-based cell index for each stored count.
  values <- numeric(nnz)
  carry <- as.raw(10L)                                  # Treat the end of the header as the first LF.
  offset <- 0L
  repeat {
    block <- readBin(con, "raw", n = 1024L * 1024L)      # Decompress one MiB at a time.
    if (!length(block)) break
    bytes <- c(carry, block)
    text <- rawToChar(bytes)
    lf <- gregexpr("\n", text, fixed = TRUE, useBytes = TRUE)[[1L]]
    n <- length(lf) - 1L                                 # Count only complete records between two LFs.
    carry <- bytes[lf[n + 1L]:length(bytes)]             # Finish the last partial row on the next pass.
    if (!n) next

    # The two leading fields must stay separate. Gene symbols can repeat.
    meta <- gregexpr("\n([^\t\n]+)\t([^\t\n]+)\t", text, perl = TRUE, useBytes = TRUE)[[1L]]
    rows <- seq_len(n)
    start <- attr(meta, "capture.start")[rows, , drop = FALSE]
    end <- start + attr(meta, "capture.length")[rows, , drop = FALSE] - 1L
    idx <- offset + rows                                 # One-based gene positions in the source matrix.
    gene[idx] <- substring(text, start[, 1L], end[, 1L])
    name[idx] <- substring(text, start[, 2L], end[, 2L])
    first <- end[, 2L] + 2L                              # First count follows the gene symbol and one tab.

    # Find positive integers directly, skipping the hundreds of millions of zero fields.
    hits <- gregexpr("[1-9][0-9]*", text, perl = TRUE, useBytes = TRUE)[[1L]]
    row <- findInterval(hits, lf)
    use <- row <= n & hits >= first[row]                 # Ignore digits in the metadata and unfinished row.
    width <- attr(hits, "match.length")[use]
    pos <- hits[use]
    row <- row[use]

    # A single digit and its tab (or final LF) occupy two bytes. Subtract extra
    # digits in preceding counts on THIS row before converting byte offsets to cells.
    extra <- c(0L, cumsum(width - 1L))                   # Extra bytes before each match and at the end.
    boundary <- 1L + c(0L, cumsum(tabulate(row, nbins = n)))
    stopifnot(all(lf[-1L] - first + 1L == 2L * length(keys) + diff(extra[boundary])))
    prior <- extra[seq_along(pos)] - extra[boundary[row]]
    cell <- lookup[1L + (pos - first[row] - prior) %/% 2L]
    keep <- cell > 0L                                    # Store values for this batch only.
    dest <- pointer[offset + 1L] + seq_len(sum(keep))
    cells[dest] <- cell[keep] - 1L
    pointer[idx + 1L] <- pointer[offset + 1L] + cumsum(tabulate(row[keep], nbins = n))

    # Decode the first digit from ASCII, then append remaining digits by place value.
    pos <- pos[keep]
    width <- width[keep]
    x <- as.integer(bytes[pos]) - 48L
    for (d in seq_len(max(c(1L, width)) - 1L)) {
      more <- which(width > d)
      x[more] <- 10L * x[more] + as.integer(bytes[pos[more] + d]) - 48L
    }
    values[dest] <- x
    offset <- offset + n
  }
  stopifnot(offset == ng, identical(carry, as.raw(10L)), pointer[ng + 1L] == nnz,
            sum(values) == if (batch == "0") 18920704 else 23338433)
  check_unique(gene, "feature")
  # Rows arrive in gene order. Convert once to Explore's column-compressed layout.
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Install the core Matrix package with run.R.")
  sparse <- methods::new("dgRMatrix", Dim = c(ng, length(ids)), Dimnames = list(gene, ids),
                         p = pointer, j = cells, x = values)
  features <- data.frame(feature_id = gene, name = name, type = "Gene Expression",
                         mtx_row = seq_len(ng), is_mt = startsWith(name, "MT-"))
  list(counts = methods::as(sparse, "CsparseMatrix"), features = features, barcodes = ids,
       format = "pdc101", batch = batch, label = paste("PDC101 batch", batch),
       pdc_columns = stats::setNames(wanted + 2L, ids))   # Include both metadata fields in TSV coordinates.
}
