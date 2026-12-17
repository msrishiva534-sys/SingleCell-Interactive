# Only an explicit install may contact these publishers. Opening an example stays offline.
# SHA-256 fingerprints identify the exact bytes already tested by tests/acceptance/validation.
pl_demo_catalog <- function() {
  # Each URL ends in the original filename, also used by the offline validation scripts.
  entry <- function(id, label, url, sha256, bytes, description, source)
    list(id = id, label = label, url = url, sha256 = sha256, file = basename(url),
         bytes = bytes, description = description, source = source)
  list(
    protein = entry("protein", "10x PBMC · 713 cells",
      "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_protein_v3/pbmc_1k_protein_v3_filtered_feature_bc_matrix.tar.gz",
      "4e37acda6a67f905d9eb8fd66b70e6197bb5efe5e4020e1e88633f5419f0d0d5", 5537246,
      "One healthy donor. Explore uses RNA only. The validation script compares held-out TotalSeq-B antibody counts.",
      "https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0"),
    baron = entry("baron", "Baron pancreas · 600 cells",
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar",
      "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc", 29122560,
      "Explore opens human2_lib2 only, without author labels. Inspect RNA concentration. MT mapping is unavailable.",
      "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133"),
    pdc101 = entry("pdc101", "PDC101 sorted blood · 10,487 cells",
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229791/suppl/GSE229791_PDC101.gex.matrix.txt.gz",
      "7262a00ed4ef8fe06b2bf8f52fc15d4a6cd163877e15e787929c23ca6eee9aaa", 18560546,
      "One donor, two groups of cells marked during processing. Choose batch 0 or batch 1 in Explore. Each has its own quality checks.",
      "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229791"))
}

# Keep optional public archives in the persistent runtime. Tests can isolate the directory.
pl_demo_dir <- function(root) {
  override <- Sys.getenv("PENCIL_DEMO_DIR")
  if (nzchar(override)) path.expand(override) else file.path(root, "data")
}

pl_demo_check <- function(entry, path) {
  # Check length before hashing to catch partial transfers without reading a large file.
  reason <- if (!file.exists(path)) "Not installed."
    else if (dir.exists(path) || file.access(path, 4) != 0L) "Expected a readable archive."
    else if (!isTRUE(file.size(path) == entry$bytes)) "Archive size mismatch."
    else if (!identical(tryCatch(digest::digest(file = path, algo = "sha256"), error = function(e) NULL), entry$sha256)) "Archive SHA-256 mismatch."
    else "Verified."
  list(ok = identical(reason, "Verified."), reason = reason, path = path)
}

pl_demo_status <- function(id, root) {
  # Resolve only literal catalog keys. Never interpret input from Shiny as a filename or URL.
  catalog <- pl_demo_catalog()
  if (!is.character(id) || length(id) != 1L || !id %in% names(catalog)) stop("Unknown example.")
  entry <- catalog[[id]]
  pl_demo_check(entry, file.path(pl_demo_dir(root), entry$file))
}

# Stream to disk in binary mode so gzip and tar bytes are identical on all platforms.
pl_demo_download <- function(url, destfile) {
  previous <- options(timeout = max(300, getOption("timeout")))
  on.exit(options(previous))
  utils::download.file(url, destfile, method = "libcurl", mode = "wb", quiet = TRUE)
}

pl_demo_install <- function(id, root, download = pl_demo_download) {
  current <- pl_demo_status(id, root)
  if (current$ok) return(current)                           # Reuse a valid copy without any network request.
  path <- current$path
  if (file.exists(path)) stop(current$reason, " Existing file left unchanged at ", path)
  folder <- dirname(path)
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Cannot create ", folder)
  # Use a private name on the destination filesystem. Clean it on failure, interrupt or success.
  stage <- tempfile(".demo-", tmpdir = folder)
  on.exit(unlink(stage, expand = FALSE))
  entry <- pl_demo_catalog()[[id]]
  result <- download(entry$url, stage)
  if (identical(result, FALSE) || (is.numeric(result) && !isTRUE(result == 0L))) stop("Download failed for ", entry$label)
  verified <- pl_demo_check(entry, stage)
  if (!verified$ok) stop(verified$reason, " Download discarded.")
  # Publish the verified bytes atomically. A hard link cannot overwrite a concurrent install.
  item <- paste0("demo:", id)
  before <- if (exists("pl_storage_before", mode = "function")) pl_storage_before(root, item, path)
  if (!is.null(before)) sealed <- pl_storage_seal(stage, item)
  if (!file.link(stage, path)) stop("Could not install without overwriting a file at ", path)
  # Release the staging link before checking that the archive has only one owner.
  file.remove(stage)
  if (!is.null(before)) pl_storage_record(root, item, before, sealed)
  pl_demo_status(id, root)
}

pl_demo_choices <- function(root) {
  # One verified PDC101 archive supplies two independent analysis choices. Never offer a pooled matrix.
  ids <- c("protein", "baron")
  available <- ids[vapply(ids, function(id) pl_demo_status(id, root)$ok, logical(1))]
  labels <- vapply(pl_demo_catalog()[available], function(entry) entry$label, character(1))
  choices <- stats::setNames(available, labels)
  if (pl_demo_status("pdc101", root)$ok)
    choices <- c(choices, "PDC101 batch 0 · 3,927 cells" = "pdc101_0", "PDC101 batch 1 · 6,560 cells" = "pdc101_1")
  choices
}

# The reviewed Baron CSV has one cell per line and no quoting. Keep just one capture's barcodes.
pl_demo_baron <- function(path) {
  con <- open_checked(path, "Baron CSV")
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L), ",", fixed = TRUE)[[1]]
  stopifnot(identical(header[1:3], c("", "barcode", "assigned_cluster")))
  genes <- header[-(1:3)]                                  # Strip the record ID, barcode and author label.
  check_unique(genes, "feature")
  offset <- 1L                                             # The header occupies the first physical line.
  blocks <- list()
  repeat {
    # Read bounded chunks, discarding every other library before converting any counts.
    lines <- readLines(con, n = 32L, warn = FALSE)
    if (!length(lines)) break
    take <- which(startsWith(lines, "human2_lib2.final_cell_"))
    rows <- offset + take
    offset <- offset + length(lines)
    if (!length(take)) next
    fields <- strsplit(lines[take], ",", fixed = TRUE)
    stopifnot(all(lengths(fields) == length(header)))
    block <- matrix(unlist(fields, use.names = FALSE), nrow = length(header))
    counts <- as.numeric(block[-(1:3), , drop = FALSE])    # Each input line becomes one matrix column.
    check_raw_values(counts, "Baron RNA")
    nz <- which(counts > 0)
    # Preserve sparse gene indices, column lengths and source lines for a click-through audit.
    blocks[[length(blocks) + 1L]] <- list(i = (nz - 1L) %% length(genes), x = counts[nz],
      n = tabulate((nz - 1L) %/% length(genes) + 1L, nbins = length(take)),
      barcode = paste0("human2_lib2:", block[2L, ]), line = rows)
  }
  collect <- function(key) unlist(lapply(blocks, "[[", key), use.names = FALSE)
  ids <- collect("barcode")
  check_unique(ids, "library and barcode")
  # Column pointers start at zero. Explicit dimensions keep undetected genes in the matrix.
  counts <- Matrix::sparseMatrix(i = collect("i"), p = c(0L, cumsum(collect("n"))),
    x = collect("x"), index1 = FALSE, dims = c(length(genes), length(ids)), dimnames = list(genes, ids))
  stopifnot(identical(dim(counts), c(20125L, 600L)), sum(counts) == 2839276)
  # Original field 4 is the first gene. Unmapped MT is unavailable rather than zero percent.
  features <- data.frame(feature_id = genes, name = genes, type = "Gene Expression",
                         mtx_row = seq_along(genes) + 3L, is_mt = NA)
  list(counts = counts, features = features, barcodes = ids, format = "baron",
       baron_rows = stats::setNames(collect("line"), ids))
}

pl_demo_data <- function(choice, root) {
  # Recheck on every explicit load. A previous installation does not guarantee an intact file today.
  if (!is.character(choice) || length(choice) != 1L || is.na(choice)) stop("Choose one installed example.")
  if (choice == "pdc101") stop("Choose PDC101 batch 0 or batch 1 in Explore.")
  # Only the two named choices may refer to the shared archive. No free-form path is accepted.
  is_pdc <- choice %in% c("pdc101_0", "pdc101_1")
  current <- pl_demo_status(if (is_pdc) "pdc101" else choice, root)
  if (!current$ok) stop(current$reason, " Check this example in Setup.")
  folder <- tempfile("pencil-example-")
  if (!dir.create(folder, mode = "0700")) stop("Cannot create a temporary extraction directory.")
  on.exit(unlink(folder, recursive = TRUE))
  if (is_pdc) {
    data <- pl_demo_pdc(current$path, sub("^pdc101_", "", choice))
  } else if (choice == "protein") {
    # Extract only the known matrix, feature and barcode files, then validate through the usual 10x importer.
    members <- file.path("filtered_feature_bc_matrix", c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
    utils::untar(current$path, files = members, exdir = folder)
    mex <- file.path(folder, "filtered_feature_bc_matrix")
    data <- read_counts_mex(mex)
    # Retain dropped-assay counts for the import report. No antibodies enter the analysis.
    types <- read_lines_checked(file.path(mex, "features.tsv.gz"), "features")
    types <- sub("^.*\t", "", types)
    data$dropped_types <- table(types[types != "Gene Expression"])
    data$features$is_mt <- startsWith(data$features$name, "MT-")
    data$label <- "10x Genomics TotalSeq-B PBMC · filtered RNA, Cell Ranger 3.0.0"
    data$format <- "mex"
  } else {
    # The public archive contains four human donors and mouse files. Never pool them here.
    member <- "GSM2230758_human2_umifm_counts.csv.gz"
    utils::untar(current$path, files = member, exdir = folder)
    data <- pl_demo_baron(file.path(folder, member))
    data$label <- paste("Baron human pancreas · human2_lib2 ·", member)
  }
  # Use the archive checksum and ordered axes to identify this exact capture, independent of temporary paths.
  data$source_md5 <- unname(tools::md5sum(current$path))
  data$example_id <- choice
  data$demo <- data$pbmc <- data$pbmc1k <- FALSE
  data$identity <- pl_identity(data)
  data
}
