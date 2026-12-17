# Rebuild data/examples/pbmc1k_v3 from the public 10x Genomics files.
# Usage: Rscript --vanilla tools/make_pbmc1k.R <folder containing filtered_feature_bc_matrix/ and raw_feature_bc_matrix/>
# Source: https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/ (Cell Ranger 3.0.0, CC BY 4.0).
# The called-cell matrix is copied byte for byte. The background folder keeps only raw droplets
# whose RNA total lies strictly between 0 and 100, the range SoupX uses by default.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, file.exists("R/import.R"))
src <- normalizePath(args[1], mustWork = TRUE)
out <- file.path("data", "examples", "pbmc1k_v3")
cells <- file.path(out, "filtered_feature_bc_matrix")
empty <- file.path(out, "background_droplets_1_99")
dir.create(cells, recursive = TRUE, showWarnings = FALSE)
dir.create(empty, recursive = TRUE, showWarnings = FALSE)
files <- c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
stopifnot(all(file.copy(file.path(src, "filtered_feature_bc_matrix", files), file.path(cells, files), overwrite = TRUE)))
raw <- Matrix::readMM(gzfile(file.path(src, "raw_feature_bc_matrix", "matrix.mtx.gz")))
raw <- methods::as(raw, "CsparseMatrix")
bc <- readLines(gzfile(file.path(src, "raw_feature_bc_matrix", "barcodes.tsv.gz")))
called <- readLines(gzfile(file.path(cells, "barcodes.tsv.gz")))
stopifnot(all(called %in% bc))
tot <- Matrix::colSums(raw)
keep <- which(tot > 0 & tot < 100 & !bc %in% called)
sub <- raw[, keep, drop = FALSE]
# Write integer MatrixMarket explicitly, one "row col value" line per nonzero entry.
tr <- methods::as(sub, "TsparseMatrix")
con <- gzfile(file.path(empty, "matrix.mtx.gz"), "w")
writeLines(c("%%MatrixMarket matrix coordinate integer general",
             "%SingleCell Interactive: raw droplets with RNA total 1-99 from pbmc_1k_v3 raw_feature_bc_matrix",
             sprintf("%d %d %d", nrow(tr), ncol(tr), length(tr@x)),
             sprintf("%d %d %d", tr@i + 1L, tr@j + 1L, as.integer(tr@x))), con)
close(con)
file.copy(file.path(src, "raw_feature_bc_matrix", "features.tsv.gz"), file.path(empty, "features.tsv.gz"), overwrite = TRUE)
con <- gzfile(file.path(empty, "barcodes.tsv.gz"), "w"); writeLines(bc[keep], con); close(con)
md5 <- tools::md5sum(c(file.path(src, c("filtered_feature_bc_matrix", "raw_feature_bc_matrix"), "matrix.mtx.gz")))
writeLines(c(sprintf("Called cells: %d. Background droplets kept: %d of %d raw columns (RNA total 1-99).",
                     length(called), length(keep), length(bc)),
             paste("Source MD5", basename(dirname(names(md5))), unname(md5))),
           file.path(out, "BUILD.txt"))
message("Wrote ", normalizePath(out))
