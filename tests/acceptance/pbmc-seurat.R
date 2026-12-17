# Rscript --vanilla tests/acceptance/pbmc-seurat.R
# Use the bundled public data only. The independent reference script reads a
# dense TSV, so this test requires more RAM than the app’s sparse workflow.
d <- "data/examples/pbmc1k_v3/filtered_feature_bc_matrix"
# readMM opens and closes the compressed connection itself.
x <- Matrix::readMM(gzfile(file.path(d, "matrix.mtx.gz")))
# Read the barcode and feature lists in exactly the stored order.
ids <- readLines(gzfile(file.path(d, "barcodes.tsv.gz")))
features <- read.delim(file.path(d,"features.tsv.gz"),header=FALSE)
stopifnot(nrow(x)==nrow(features),ncol(x)==length(ids),!anyDuplicated(features[[1]]))
# Preserve the feature ID alongside each symbol, without combining duplicate names.
genes <- paste(features[[2]],features[[1]],sep=".")
stopifnot(!anyDuplicated(genes),sum(startsWith(genes,"MT-"))==13)
cat("Duplicate symbol entries:",sum(duplicated(features[[2]])), "UMIs:",sum(x@x), "\n")
# Write only to the R session's temporary folder.
file <- tempfile("pbmc-validate-", fileext = ".tsv")
writeLines(paste(c("gene",ids),collapse="\t"),file)
# Densify only one small block at a time for serialization to plain tabular text.
m <- methods::as(x, "CsparseMatrix")
for (i in seq(1,nrow(x),by=256)) {
 rows <- i:min(i+255,nrow(x))
 data.table::fwrite(data.frame(gene=genes[rows],as.matrix(m[rows,,drop=FALSE])),file,sep="\t",append=TRUE,col.names=FALSE,nThread=2)
}
# Validate both scaling targets using the pre-existing independent Seurat checks.
code <- system2(file.path(R.home("bin"), "Rscript"),
                c("--vanilla", "tests/validate-seurat.R", shQuote(file)))
# Surface a child process failure to the parent test runner.
if (code != 0L) stop("PBMC validation failed with exit code ", code)
