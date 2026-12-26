# Published IFN-beta response. This independent reference has paired samples from eight donors.
# Rscript --vanilla tests/public-kang.R /path/to/kang_counts_25k.RDS
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
path <- commandArgs(TRUE)[1]
if (!file.exists(path)) stop("Supply kang_counts_25k.RDS from Zenodo 10069528.")
# Verify the exact public artifact before reading an R object. This test never accepts uploaded RDS.
stopifnot(digest::digest(file=path,algo="sha256")=="eb8a88259d84f757fcdb9a011085f62c73d36a59487249066c550001b29ea6a6")
suppressPackageStartupMessages(library(SingleCellExperiment))
study <- readRDS(path)
raw <- assay(study,"counts")
ids <- colnames(raw)
stopifnot(length(ids)==24673,anyDuplicated(ids)==0,all(raw@x>=0),all(raw@x==floor(raw@x)))
# Use the published donor and sample assignments. Ignore the supplied normalized matrices and map.
m <- data.frame(capture="Kang-IFNB",barcode=ids,sample=as.character(study$sample),
  donor=as.character(study$patient),condition=sub("&.*","",study$sample),
  cell_type=as.character(study$cell_abbr))
stopifnot(length(unique(m$donor))==8L,setequal(unique(m$condition),c("ctrl","stim")))
r <- list(id="kang",raw=raw,candidates=ids,retained=ids,
          settings=list(capture="Kang-IFNB",units="umi",correction="no"))
selected <- pl_cell_group(r,rev(ids[m$cell_type=="CD14"]),"CD14 monocytes","study")
p <- pl_de_plan(r,m[nrow(m):1,],"CD14","ctrl","stim",paired=TRUE,selection=selected)
stopifnot(is.null(p$problem),all(p$donors==8L),ncol(p$counts)==16L,length(selected$ids)==5697L)
for(i in seq_len(nrow(p$units))) {
  cids <- ids[m$sample==p$units$sample[i] & m$cell_type=="CD14"]
  stopifnot(all(Matrix::rowSums(raw[,cids,drop=FALSE])==p$counts[,i]),
            identical(sort(cids),sort(p$ledger$barcode[p$ledger$unit==p$units$unit[i] & p$ledger$status=="Included"])))
}
cat("PASS All eight paired donors and every selected CD14 count agree with direct sums\n")
# These genes are specified before testing. Compare the direction in raw per-donor shares with both fits.
genes <- c("ISG15","IFIT1","MX1")
cpm <- sweep(as.matrix(p$counts[genes,]),2,Matrix::colSums(p$counts),"/")*1e6
donors <- unique(p$units$donor)
paired <- vapply(donors,function(id){
  u <- p$units$donor==id
  cpm[,u & p$units$condition=="stim"] - cpm[,u & p$units$condition=="ctrl"]
},numeric(length(genes)))
print(rowSums(paired>0))
stopifnot(all(rowSums(paired>0)>=7))
for (method in c("edgeR","DESeq2")) {
  result <- pl_de_fit(p$counts,p$design,method)
  check <- result$table[match(genes,result$table$gene),c("gene","logFC","FDR")]
  print(check)
  stopifnot(all(check$logFC>0),all(check$FDR<.05))
  cat("PASS",method,result$version,"recovers the expected IFN response direction in CD14 monocytes\n")
}
# Synthetic negative control on real observations. Reverse the labels in exactly four pairs.
swapped <- m$donor %in% sort(donors)[1:4]
mock <- m
mock$condition[swapped] <- ifelse(m$condition[swapped]=="ctrl","stim","ctrl")
null <- pl_de_plan(r,mock,"CD14","ctrl","stim",paired=TRUE,selection=selected)
f <- pl_de_fit(null$counts,null$design,"edgeR")
control <- f$table[match(genes,f$table$gene),]
stopifnot(!anyNA(control$FDR),all(control$FDR>.05))
cat("PASS Swapping the treatment labels in four donors breaks the consistent signal for these three preselected genes\n")
