# Optional validation with the already verified public Baron et al. archive, GSE84133.
# Usage: Rscript --vanilla tests/research-de-baron.R /path/to/GSE84133_RAW.tar
# Group assignments below are artificial. No treatment contrast is present or inferred.
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
arg <- commandArgs(TRUE)
archive <- if (length(arg)) arg[1] else file.path(pl_setup_root(),"data","GSE84133_RAW.tar")
if (!file.exists(archive)) stop("SKIP missing GSE84133_RAW.tar, supply the local file to run this check.")
stopifnot(identical(digest::digest(file=archive,algo="sha256"),
                    "aed2d208d47a36658aa0e63629afe5d4144ef465a8e3d9a0f377422b1f1073dc"))
# DESeq2 runs this check in its own environment. Give the reader that same archive path.
source("tests/helpers/baron-files.R",local=TRUE)
# A small, reproducible subset keeps memory bounded. Files are deleted with R's scratch directory.
subset_donor <- function(member) {
  utils::untar(archive,files=member,exdir=tempdir())
  x <- read_baron(file.path(tempdir(),member))
  ids <- head(which(x$label=="beta"),25L)
  stopifnot(length(ids)==25L)
  x$counts[,ids,drop=FALSE]
}
donors <- lapply(members,subset_donor)
genes <- Reduce(intersect,lapply(donors,rownames))
raw <- do.call(cbind,lapply(donors,function(m) m[genes,,drop=FALSE]))
ids <- colnames(raw)
r <- list(raw=raw,candidates=ids,retained=ids,settings=list(capture="GSE84133-human",units="umi",correction="no"))
meta <- data.frame(capture=r$settings$capture,barcode=ids, donor=rep(paste0("human",1:4),each=25),
                   condition=rep(c("mockA","mockB"),each=50),cell_type="beta")
meta$sample <- meta$donor
x <- pl_de_plan(r,meta,"beta","mockA","mockB")
stopifnot(is.null(x$problem))
# Independently add each donor's raw counts and construct group membership by file order.
manual <- sapply(donors,function(m) Matrix::rowSums(m[genes,,drop=FALSE]))
stopifnot(all(manual==as.matrix(x$counts)))
design <- cbind(1,c(0,0,1,1))
edge <- edgeR::DGEList(manual)
keep <- edgeR::filterByExpr(edge,design=design)
edge <- edge[keep,,keep.lib.sizes=FALSE]
edge <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) edgeR::normLibSizes(edge) else edgeR::calcNormFactors(edge)
fit <- edgeR::glmQLFit(edge,design=design,robust=TRUE)
tab <- edgeR::glmQLFTest(fit,coef=2)$table
z <- pl_de_fit(x$counts,x$design)$table
stopifnot(setequal(rownames(tab),z$gene))
z <- z[match(rownames(tab),z$gene),]
stopifnot(max(abs(z$logFC-tab$logFC))<1e-6,max(abs(z$PValue-tab$PValue))<1e-6,
          max(abs(z$FDR-p.adjust(tab$PValue,"BH")))<1e-6)
cat("PASS Baron 4 donors x 25 beta cells,",length(genes),"shared genes,",nrow(z),
    "tested. Donor sums, tested IDs, effects, p-values and FDR agree. Mock contrast only.\n")
