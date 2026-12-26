# Does a common mitochondrial limit remove a group of interest?
# Goodyer et al., GSE132658, Zone I. Galow et al. (PMID 34427691) motivates
# the question. Our marker groups are not the authors' annotated cell types.
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
folder <- commandArgs(TRUE)[1]
files <- paste0("GSM3885058_SAN",c("barcodes.tsv.gz","genes.tsv.gz","matrix.mtx.gz"))
sha <- c("d01b8ef83a8cba43c08378a68afdee30254cbe552da633bd35a06e2f7670d89f",
         "27c514815544efe9709c219589848bfe970d0e604439d96d690ca4c3d7048603",
         "b78b0eacb66ba584aa0a9cad2786e559a3f58bd4bb0f9f403e6855849a36aa40")
paths <- file.path(folder,files)
if (!all(file.exists(paths))) stop("Supply the three original GSM3885058 files in one folder.")
for (i in seq_along(paths)) stopifnot(identical(digest::digest(file=paths[i],algo="sha256"),sha[i]))
ids <- readLines(paths[1])
tab <- read.delim(paths[2],header=FALSE,col.names=c("feature_id","name"))
# Keep all supplied barcodes, including those that a conventional filter might discard.
read_sparse <- function(path) {
  con <- gzfile(path,"rt")
  on.exit(close(con))
  methods::as(Matrix::readMM(con),"CsparseMatrix")
}
x <- read_sparse(paths[3])
stopifnot(nrow(x)==nrow(tab),ncol(x)==length(ids),length(ids)==6342L,
          !anyDuplicated(ids),!anyDuplicated(tab$feature_id))
dimnames(x) <- list(tab$feature_id,ids)
# Identify the 13 protein-coding genes independently of the app's prefix choice.
mt <- c("mt-Nd1","mt-Nd2","mt-Co1","mt-Co2","mt-Atp8","mt-Atp6","mt-Co3",
        "mt-Nd3","mt-Nd4l","mt-Nd4","mt-Nd5","mt-Nd6","mt-Cytb")
rows <- which(tolower(tab$name) %in% tolower(mt))
stopifnot(length(rows)==13L)
# Accumulate the original entries in each compressed column using integer row indices.
sums <- vapply(seq_along(ids),function(i) {
  pos <- x@p[i]+seq_len(x@p[i+1L]-x@p[i])
  c(all=sum(x@x[pos]),mt=sum(x@x[pos][(x@i[pos]+1L) %in% rows]))
},numeric(2))
stopifnot(all(sums["all",]>0))
r <- list(id=sha[3],candidates=ids,retained=ids,raw=x,features=tab,
          settings=list(units="umi",correction="no",capture="GSM3885058"))
v <- pl_screen_values(r,"mt")
r$metrics <- qc_metrics(x,startsWith(tab$name,"mt-"))
stopifnot(all(v$total==sums["all",]),all(v$count==sums["mt",]),
          identical(v$percent,r$metrics$mt_pct),identical(v,pl_screen_values(r,"mt")))
cat("PASS Heart mitochondrial sums, percentages and QC agree at every barcode\n")
# Tnnt2 is associated with cardiac muscle and Hcn4 with pacemaker activity.
# Check the exact evidence for each gene before asking which cells we lose.
positive <- function(name) {
  gene <- tab$feature_id[tab$name==name]
  stopifnot(length(gene)==1L)
  detected <- as.numeric(x[gene,])>0
  groups <- pl_detection_groups(r,gene,1)
  stopifnot(identical(groups$a,ids[detected]),identical(groups$b,ids[!detected]))
  detected
}
tnt <- positive("Tnnt2")
hcn <- positive("Hcn4")
group <- setNames(ifelse(tnt,ifelse(hcn,"Both","Tnnt2 only"),
                         ifelse(hcn,"Hcn4 only","Neither")),ids)
stopifnot(length(unique(group))==4L)
cat("PASS Both original UMI detection groups and their zero-count groups match the matrix\n")
for (limit in c(5,10)) {
  # Use 'at most' to keep ties. Everything strictly above the limit would be lost.
  keep <- pl_screen_plan(r,v,rev(group),unique(group),direction="atmost",cutoff=limit)
  lost <- 100*sums["mt",]>limit*sums["all",]
  stopifnot(identical(keep$ids,ids[!lost]),identical(keep$rest,ids[lost]))
  by_group <- keep$by_type
  by_group$lost <- by_group$retained-by_group$matched
  by_group$percent_lost <- round(100*by_group$lost/by_group$retained,2)
  stopifnot(all(by_group$lost==as.numeric(table(factor(group[lost],levels=by_group$label)))))
  print(cbind(limit,by_group[,c("label","retained","lost","percent_lost")]))
  if (limit==5) stopifnot(mean(lost[tnt & hcn])>mean(lost[!tnt & !hcn]))
}
cat("PASS Both limits keep the exact expected cells. At 5% a larger fraction with both markers is lost\n")
