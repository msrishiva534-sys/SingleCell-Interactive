# From SingleCell Interactive root: Rscript --vanilla tests/acceptance/baron.R /path/to/GSE84133_RAW.tar
# Baron et al. 2016. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133
# The deposited cell-by-feature CSVs contain author labels and multiple libraries.
# This adapter checks the computational layer, not the browser or upload interface.
# Load only the production functions needed to validate counts, run QC and build children.
for (f in c("import","review","qc","normalize","pipeline","phase_run","artifact_math"))
  # Build each module's path relative to the app root and evaluate it once, in order.
  source(file.path("R", paste0(f, ".R")))
# Read the arguments after the script name. The only required input is the local archive.
args <- commandArgs(TRUE)
# Fail early if there is no unambiguous file to read.
stopifnot(length(args) == 1L, file.exists(args[1]))
# Resolve the archive's path before extracting files in temporary storage.
archive <- normalizePath(args[1])
# Compute a fingerprint of the complete downloaded archive, including unused members.
sha <- digest::digest(file = archive, algo = "sha256")
# Require the same bytes as this exercise. A repackaged archive needs a fresh check.
stopifnot(sha == "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc")
# Print the accession, fingerprint and software versions next to the results.
cat("GSE84133", sha, R.version.string, "Matrix", as.character(packageVersion("Matrix")), "\n")
# Report the QC exercise settings, including the MT rule used only if MT is available.
cat("Exercise per library, top 20, MADs 5/5/5/3 (total, genes, top share, MT), MT >8%, target 10000.\n")
# Separate real expression and author labels from the artificial edits tested below.
cat("Author labels are descriptive. Exclusions and one-count corrections are simulated.\n")

# Read one Baron CSV as a sparse gene-by-cell object with its matching metadata.
read_baron <- function(path) {
  # Check that the compressed input has a gzip header before reading text.
  con <- open_checked(path, "Baron CSV")
  # Close the file on success or on an early validation failure.
  on.exit(close(con))
  # Read up to n cells per call. Simple comma splitting is specific to these verified files.
  fields <- function(n) strsplit(readLines(con, n = n, warn = FALSE), ",", fixed = TRUE)
  # Get the first line as a vector of column names.
  h <- fields(1L)[[1]]
  # Confirm that the author ID, barcode and cluster precede every gene measurement.
  stopifnot(identical(h[1:3], c("", "barcode", "assigned_cluster")))
  # Exclude the three metadata columns when building the feature list.
  genes <- h[-(1:3)]
  # Ensure each supplied feature name maps to a single row in this sample.
  check_unique(genes, "feature")
  # Keep sparse blocks and cell metadata rather than a complete dense count matrix.
  blocks <- list()
  # Repeat until the file contains no more cell records.
  repeat {
    # Limit each block of text to 32 cells regardless of the sample size.
    rows <- fields(32L)
    # An empty block marks the end of this sample.
    if (!length(rows)) break
    # Reject short or long records before a value can shift into the next cell.
    stopifnot(all(lengths(rows) == length(h)))
    # R fills columns first. Each CSV row now forms one column in the block.
    fields_mat <- matrix(unlist(rows, use.names = FALSE), nrow = length(h))
    # Remove all metadata before converting gene counts to a numeric vector.
    x <- as.numeric(fields_mat[-(1:3), , drop = FALSE])
    # Validate each value as finite, whole and nonnegative using the app's import checks.
    check_raw_values(x)
    # Store only nonzero positions because every omitted entry is already known to be zero.
    nz <- which(x != 0)
    # Append one block. Transpose its first three fields back to one row per cell.
    blocks[[length(blocks) + 1L]] <- list(info = t(fields_mat[1:3, , drop = FALSE]),
      # Subtract one for zero-based indexing. The remainder gives the gene row of each value.
      i = (nz - 1L) %% length(genes), x = x[nz],
      # Integer division finds the cell. Count entries per cell, including empty columns.
      nnz = tabulate((nz - 1L) %/% length(genes) + 1L, nbins = length(rows)))
  }
  # Stack the metadata rows in file order so they stay aligned with the counts.
  info <- do.call(rbind, lapply(blocks, "[[", "info"))
  # Recover the library name from the part of each original ID before '.final_cell_'.
  lib <- sub("[.]final_cell_.*$", "", info[, 1])
  # A barcode can recur in another library. Pair it with its own library before joining.
  key <- paste(lib, info[, 2], sep = ":")
  # Verify that the original author cell identifiers are unique.
  check_unique(info[, 1], "author cell ID")
  # Check that the proposed composite keys also identify exactly one cell each.
  check_unique(key, "library + barcode")
  # Join one named block component at a time while preserving file order.
  take <- function(k) unlist(lapply(blocks, "[[", k), use.names = FALSE)
  # Build sparse column pointers by cumulatively summing the stored entries per cell.
  counts <- Matrix::sparseMatrix(i = take("i"), p = c(0L, cumsum(take("nnz"))),
    # Use zero-based gene indices. Explicit dimensions preserve any all-zero genes.
    x = take("x"), index1 = FALSE, dims = c(length(genes), nrow(info)), dimnames = list(genes, key))
  # Require a numeric sparse matrix and a usable normalization denominator in every cell.
  stopifnot(inherits(counts, "dgCMatrix"), all(Matrix::colSums(counts) > 0))
  # Keep author labels for the final summary, separate from the inputs to QC.
  list(counts = counts, lib = lib, bc = info[, 2], label = info[, 3])
}

# Check one sample against known dimensions and exercise both kinds of artifact child.
check_sample <- function(member, n, g, repeated, total, excluded) {
  # Extract only the named compressed CSV into the temporary R session directory.
  utils::untar(archive, files = member, exdir = tempdir())
  # Resolve its local path, leaving the input archive intact.
  path <- file.path(tempdir(), member)
  # Validate and convert this sample's counts and metadata.
  z <- read_baron(path)
  # Take a local reference to the complete sparse matrix.
  counts <- z$counts
  # Check the number of cells, features and repeated barcode entries beyond the first.
  stopifnot(ncol(counts) == n, nrow(counts) == g, sum(duplicated(z$bc)) == repeated,
      # Both source samples contain three separately identified libraries.
            length(unique(z$lib)) == 3L)
  # Use the matrix rows as the reference order for annotation.
  # Verify total deposited UMIs independently of downstream filtering.
  stopifnot(sum(counts@x) == total)
  genes <- rownames(counts)
  # Verify that neither human MT- nor mouse mt- names match here. This says nothing
  # about whether mitochondrial transcripts existed in the original specimens.
  stopifnot(!any(startsWith(toupper(genes), "MT-")))
  # Pair each column header from the source CSV with its gene-expression row.
  features <- data.frame(feature_id = genes, name = genes, type = "Gene Expression",
      # Record the row index and mark mitochondrial status unavailable instead of assigning zero.
                         mtx_row = seq_along(genes), is_mt = NA)
  # Sum all stored counts before QC. Implicit zeros contribute nothing.
  cat(member, "features", g, "cells", n, "UMIs", sum(counts@x), "repeat barcode entries",
      # Show how often a barcode is reused and why the mitochondrial filter is unavailable.
      repeated, "MT prefix unavailable\n")
  # Save a fingerprint of the original sparse matrix, including its ordered names.
  source_digest <- pl_hash(counts)
  # Use one logical entry per original cell to accumulate the decisions across libraries.
  retained <- logical(n)
  # Mark every occurrence of a reused barcode, including its first appearance.
  duplicate <- duplicated(z$bc) | duplicated(z$bc, fromLast = TRUE)
  # Run one library at a time so the QC reference belongs to a single capture.
  for (lib in unique(z$lib)) {
    # Find this library's positions in the original sample.
    ix <- which(z$lib == lib)
    # Keep every feature and preserve the order of the selected cell columns.
    m <- counts[, ix, drop = FALSE]
    # Use bare barcodes inside this library only. The capture field disambiguates them.
    colnames(m) <- ids <- z$bc[ix]
    # Provide no known empty or doublet flags. Author annotations never decide membership.
    labels <- blank_labels(ids)
    # Construct the data fields that the same production QC pipeline expects.
    data <- list(counts = m, labels = labels, features = features, format = "Baron CSV")
    # Record the library and compressed member fingerprint. Measure the top 20 gene share.
    settings <- list(capture = lib, source_md5 = unname(tools::md5sum(path)), top_k = 20L,
      # Choose a fixed scale of 10,000 and leave any prior correction history unknown.
                     target_fixed = 10000, units = "UMI", correction = "unknown")
    # Compute QC metrics, thresholds, exclusions and retained counts with the app functions.
    p <- run_pipeline(data, settings)
    # Require exact equality for all imported counts and for the retained sparse submatrix.
    stopifnot(identical(p$raw, m), identical(p$branch, m[, p$retained, drop = FALSE]),
      # Confirm barcode order and ensure missing MT evidence yields no automatic MT flags.
              identical(p$metrics$barcode, ids), all(is.na(p$metrics$mt_pct)), !any(p$flags$flag_mt))
    # Place each decision in the corresponding original sample position.
    retained[ix] <- ids %in% p$retained
    # Check that membership and order agree with the pipeline's own retained list.
    stopifnot(identical(ids[retained[ix]], p$retained))
    # Fingerprint the full parent, including its QC decisions, before either simulation.
    before <- pl_hash(p)
    # Choose the first retained barcode also found in a different library for a repeatable test.
    target <- ids[which(duplicate[ix] & retained[ix])[1L]]
    # Require such a cell rather than silently skipping the test.
    stopifnot(!is.na(target))
    # Build an exclusion child with a deliberately simulated detector output.
    drop <- pl_artifact_run(p, pl_child_run(p$id, "Mock exclusion", "simulated exclusion",
      # Exclude only the chosen barcode within this library.
                                           remove = target), labels)
    # Derive the expected ordered set directly from the parent.
    keep <- p$retained[p$retained != target]
    # Compare exact retained identities and counts with the independently selected columns.
    stopifnot(identical(drop$retained, keep), identical(drop$branch, m[, keep, drop = FALSE]),
      # Confirm the original matrix is intact, the parent link is valid and the child ID is new.
              identical(drop$raw, m), identical(drop$parent, p$id), drop$id != p$id,
      # The provenance must indicate that membership changed.
              drop$settings$artifact$layer == "exclusion")
    # Start a second, independent simulation from the parent's retained layer.
    x <- p$branch
    # Subtract one from the first stored nonzero count to create a deterministic difference.
    x@x[1L] <- x@x[1L] - 1
    # Submit these estimates to the same child builder used by artifact adoption.
    corrected <- pl_artifact_run(p, pl_child_run(p$id, "Mock correction", "simulated correction",
      # Provide a replacement matrix while keeping the same ordered cells.
                                               counts = x), labels)
    # Verify exact original counts and corrected values after removing any stored zero.
    stopifnot(identical(corrected$raw, m), identical(corrected$branch, Matrix::drop0(x)),
      # Ensure the correction preserves membership and names the correct parent.
              identical(corrected$retained, p$retained), identical(corrected$parent, p$id),
      # Check that the new run identifies the corrected layer and gets its own ID.
              corrected$settings$artifact$layer == "corrected", corrected$id != p$id,
      # Exactly one count must disappear. Every field of the parent must retain its fingerprint.
              sum(corrected$totals) == sum(p$totals) - 1, identical(before, pl_hash(p)))
    # Report the number of cells retained by QC and then by the simulated exclusion.
    cat(" PASS", lib, length(p$retained), "/", length(ix), "retained, exclusion", length(keep),
      # Report the independent correction test only after both sets of assertions pass.
        "corrected total delta -1, parent unchanged\n")
  }
  # Check that processing individual libraries never changed the complete source matrix.
  stopifnot(identical(source_digest, pl_hash(counts)))
  # Count QC decisions before either artificial intervention.
  # Pin the baseline under these specific settings. Author labels are descriptive.
  stopifnot(sum(!retained) == excluded, all(z$label[!retained] == "acinar"))
  cat("QC retained", sum(retained), "/", n, "without manual overrides\n")
  # Cross-tabulate by author label to expose any loss of small groups. These are not
  # independent viability labels, so retention alone cannot establish QC accuracy.
  print(table(author_label = z$label, retained = retained))
}
# Human islet sample 1 has 1,937 cells, 20,125 genes and 32 repeated barcode entries.
check_sample("GSM2230757_human1_umifm_counts.csv.gz", 1937L, 20125L, 32L, 11244731, 2L)
# Mouse islet sample 1 has 822 cells, 14,878 genes and four repeated barcode entries.
check_sample("GSM2230761_mouse1_umifm_counts.csv.gz", 822L, 14878L, 4L, 3075159, 0L)
# Reach the final report only after every library passes both simulated transitions.
cat("PASS empirical QC and simulated child runs on all six libraries. No backend inference or UI test.\n")
