# Create a temporary synthetic input for the optional tests/validate-seurat.R.
# Includes a known mitochondrial row, unlike the restricted pbmc_small panel.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L,!file.exists(args[1]))
set.seed(42)
x <- matrix(rpois(60*80,lambda=3),60,80,dimnames=list(c("MT-CO1",paste0("GENE",2:60)),paste0("Cell",1:80)))
x[1,1] <- 150; x[2:8,2] <- 50
write.table(data.frame(gene=rownames(x),x),args[1],sep="\t",quote=FALSE,row.names=FALSE)
