# Empirical positive control for a processing-associated response. No new downloads at test time.
# Use the two original Drop-seq DGE files from Adam et al., GSE94333. Never upload them.
for (file in list.files("R","[.]R$",full.names=TRUE)) source(file)
folder <- commandArgs(TRUE)[1]
files <- c("GSM2473317_run1855_out_gene_exon_tagged.dge.txt.gz",
           "GSM2473319_run1863_out_gene_exon_tagged.dge.txt.gz")
digests <- c("5615ca122ad4d11781bfc7eed9af8c9ea78655d346e524fd210adc5865906691",
             "ec7347cd83f7fb3ec661c46a1dd754690275f69b47f2fad5c3c77c78377f79d4")
if (!all(file.exists(file.path(folder,files)))) stop("Missing public GSE94333 inputs. Supply the folder with both original files.")
read_kidney <- function(path,sha) {
  stopifnot(identical(digest::digest(file=path,algo="sha256"),sha))
  # Read gene rows sequentially. Store panel counts plus an exact remainder, never a dense atlas.
  con <- gzfile(path,"rt")
  on.exit(close(con))
  ids <- strsplit(readLines(con,1),"\t",fixed=TRUE)[[1]][-1]
  total <- numeric(length(ids))
  genes <- list()
  repeat {
    lines <- readLines(con,32,warn=FALSE)
    if (!length(lines)) break
    for (line in lines) {
      end <- regexpr("\t",line,fixed=TRUE)[1]
      gene <- substr(line,1,end-1L)
      x <- scan(text=substring(line,end+1L),what=integer(),quiet=TRUE)
      stopifnot(length(x)==length(ids),all(x>=0))
      total <- total+x
      if (toupper(gene) %in% c("FOS","FOSB","JUN","JUNB","HSPA1A","HSPA1B","ATF3","EGR1",
             "MALAT1","NEAT1","MKI67","TOP2A","CCNB1","UBE2C","CDC20","NUSAP1","CENPF","BIRC5",
             "MCM2","MCM4","MCM5","PCNA","TYMS","RRM2","CDC45","GINS2") ||
          grepl("^(MT-|RPL|RPS|HB)",toupper(gene))) {
        stopifnot(is.null(genes[[gene]]))
        genes[[gene]] <- x
      }
    }
  }
  mat <- do.call(rbind,genes)
  # Restoring other counts must give the full raw library size at each barcode.
  mat <- rbind(mat,other=total-colSums(mat))
  colnames(mat) <- ids
  stopifnot(all(mat>=0),any(total>0),anyDuplicated(ids)==0)
  r <- list(id=sha,candidates=ids,retained=ids[total>0],raw=Matrix::Matrix(mat,sparse=TRUE),
            features=data.frame(feature_id=rownames(mat),name=rownames(mat)))
  v <- pl_screen_values(r,"stress")
  direct <- colSums(mat[toupper(rownames(mat)) %in% c("FOS","FOSB","JUN","JUNB","HSPA1A","HSPA1B","ATF3","EGR1"),,drop=FALSE])
  stopifnot(all(v$total==total),all(v$count==direct))
  # One percent is a deliberately chosen stress-test boundary, never a quality recommendation.
  flagged <- pl_screen_plan(r,v,direction="atleast",cutoff=1)
  stopifnot(identical(flagged$ids,ids[total>0 & 100*direct>=total]))
  for (key in c("nucleus","s","g2m","ribo","hb","mt")) {
    if (nrow(pl_screen_features(r,key))==0) next
    score <- pl_screen_values(r,key)
    stopifnot(all(score$total==total),all(score$count<=total),all(score$percent[total>0]>=0))
  }
  c(cells=length(ids),fos=mean(mat["Fos",]>0),jun=mean(mat["Jun",]>0),
    pct=median(v$percent,na.rm=TRUE),above_one=length(flagged$ids))
}
out <- t(vapply(seq_along(files),function(i) read_kidney(file.path(folder,files[i]),digests[i]),numeric(5)))
rownames(out) <- c("Cold","Warm 30 min")
print(out)
stopifnot(all(out[,"cells"]==c(9856,11913)))
cat("PASS Both public matrices match the independent raw sums and flagged barcode lists\n")
# The paper reports activation of immediate-early genes with warm processing. These are two
# different captures, not an independent test of viability, effect size or a universal cutoff.
stopifnot(out[2,"fos"]>out[1,"fos"],out[2,"pct"]>out[1,"pct"])
cat("PASS The warm preparation has greater Fos detection and a higher median stress share\n")
